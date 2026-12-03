"""Train the published Multi-resBind residual CNN on one source cell's frozen E1 folds."""

import argparse
import json
import math
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from torch import nn
from torch.nn import functional as F

from e1_frozen_baselines import require_cuda


class ResidualBind(nn.Module):
    def __init__(self, outputs):
        super().__init__()
        self.convs = nn.ModuleList(
            [nn.Conv1d(8, 96, 11, padding=5, bias=False)]
            + [nn.Conv1d(96, 96, 3, dilation=d, padding=d, bias=False) for d in (1, 2, 4, 8)]
        )
        self.norms = nn.ModuleList(nn.BatchNorm1d(96, eps=0.001, momentum=0.01) for _ in self.convs)
        self.hidden = nn.Linear(15 * 96, 256, bias=False)
        self.hidden_norm = nn.BatchNorm1d(256, eps=0.001, momentum=0.01)
        self.output = nn.Linear(256, outputs)
        for layer in [*self.convs, self.hidden, self.output]:
            nn.init.xavier_uniform_(layer.weight)
        nn.init.zeros_(self.output.bias)

    def forward(self, x, backbone_outputs=None):
        first = F.dropout(F.relu(self.norms[0](self.convs[0](x))), 0.1, self.training)
        h = self.norms[1](self.convs[1](first))
        for i in (2, 3, 4):
            h = self.norms[i](self.convs[i](F.dropout(F.relu(h), 0.1, self.training)))
        h = F.avg_pool1d(F.relu(h + first), 10)
        h = F.dropout(h, 0.2, self.training).transpose(1, 2).flatten(1)
        h = F.dropout(F.relu(self.hidden_norm(self.hidden(h))), 0.5, self.training)
        logits = self.output(h)
        if backbone_outputs is None:
            return logits
        # Auxiliary readouts still learn from every label, but receive detached features.
        return torch.where(backbone_outputs, logits, self.output(h.detach()))


def expand(raw, code):
    return torch.cat([code[raw[:, :, k].long()] for k in (0, 1)], dim=2).transpose(1, 2).contiguous()


def independent_forward(model, raw):
    """Channels-last NumPy calculation using the saved convolution kernels and BN state."""
    state = {k: v.detach().cpu().numpy().astype(np.float64) for k, v in model.state_dict().items()}
    code = np.vstack([np.eye(4), np.full(4, 0.25)])

    def bn(values, name):
        return (values - state[name + ".running_mean"]) / np.sqrt(
            state[name + ".running_var"] + 0.001
        ) * state[name + ".weight"] + state[name + ".bias"]

    def conv(values, i, dilation):
        w = state[f"convs.{i}.weight"]
        radius = (w.shape[2] - 1) * dilation // 2
        z = np.pad(values, ((0, 0), (radius, radius), (0, 0)))
        windows = np.lib.stride_tricks.sliding_window_view(z, 2 * radius + 1, axis=1)[
            :, :, :, ::dilation
        ]
        return bn(np.einsum("blck,ock->blo", windows, w, optimize=True), f"norms.{i}")

    x = np.concatenate([code[raw[:, :, k]] for k in (0, 1)], axis=2)
    first = np.maximum(0, conv(x, 0, 1))
    h = conv(first, 1, 1)
    for i, d in enumerate((2, 4, 8), 2):
        h = conv(np.maximum(h, 0), i, d)
    h = np.maximum(0, h + first).reshape(len(raw), 15, 10, 96).mean(2).reshape(len(raw), -1)
    h = np.maximum(0, bn(h @ state["hidden.weight"].T, "hidden_norm"))
    return h @ state["output.weight"].T + state["output.bias"]


@torch.no_grad()
def validate(model, data, labels, indices, codes):
    model.eval()
    total = torch.zeros((), dtype=torch.float64, device=data.device)
    for idx in indices.split(256):
        z = model(expand(data[idx], codes))
        total += F.binary_cross_entropy_with_logits(z, labels[idx].float(), reduction="sum").double()
    return (total / (len(indices) * labels.shape[1])).item()


def save(path, obj):
    tmp = path.with_suffix(".partial")
    torch.save(obj, tmp)
    tmp.replace(path)


def load_inputs(out, order, device):
    raw = np.load(out / "inputs.npy")
    if order == "reference":
        strands = pd.read_csv(out / "tiles.tsv.gz", sep="\t", usecols=["strand"]).strand.to_numpy()
        minus = strands == "-"
        raw[minus, :, 1] = raw[minus, ::-1, 1]
    return torch.as_tensor(raw, device=device)


def fit(out, results, cell, fold, seed, order, device, cuda, *, backbone_targets=None, capture_epoch=None):
    dest = results / "models" / f"{cell}.f{fold}.s{seed}"
    dest.mkdir(parents=True, exist_ok=True)
    if (dest / "verified.json").exists():
        return
    effective = 20261204 + 100 * (cell == "K562") + 10 * fold + seed
    torch.manual_seed(effective)
    data = load_inputs(out, order, device)
    y = torch.as_tensor(np.load(out / f"{cell}.labels.npy"), device=device)
    with np.load(out / f"{cell}.f{fold}.splits.npz") as splits:
        train, val = [torch.as_tensor(splits[k], device=device) for k in ("train", "val")]
    codes = torch.cat([torch.eye(4, device=device), torch.full((1, 4), 0.25, device=device)])
    names = (out / "rbps.txt").read_text().split()
    backbone_outputs = None
    if backbone_targets is not None:
        backbone_outputs = torch.tensor([name in backbone_targets for name in names], device=device)
    model = ResidualBind(y.shape[1]).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=0.001, betas=(0.9, 0.999), eps=1e-8)
    count = torch.bincount(torch.where(y[train])[1], minlength=y.shape[1])
    if not torch.all(count > 0):
        raise ValueError("Source training has an empty output label")
    class_weight = (0.5 * len(train) / count).log().clamp_min(1)
    # TF 1.13 standardize_weights uses argmax over 2-D labels before the class lookup.
    weights = class_weight[y.argmax(1)]
    history, best, step = [], float("inf"), 0
    best_epoch, best_state = 0, None
    last = dest / "last.pt"
    if last.exists():
        snap = torch.load(last, map_location="cpu", weights_only=True)
        model.load_state_dict(snap["model"])
        opt.load_state_dict(snap["opt"])
        history, best, best_epoch, step, best_state = (
            snap[k] for k in ("history", "best", "best_epoch", "step", "best_state")
        )
        torch.cuda.set_rng_state(snap["rng"], device=device)
        del snap
    config = dict(
        source_cell=cell,
        fold=fold,
        seed=seed,
        effective_seed=effective,
        train_tiles=len(train),
        val_tiles=len(val),
        batch=128,
        patience=15,
        device=cuda,
        label_order=names,
        sample_weight_rule="TF1.13 class_weight at first positive label, fixed alphabetic columns",
        input_channels="ACUG,intron,CDS,3UTR,5UTR",
        region_order=order,
        train_label_counts=count.cpu().tolist(),
        class_weights=class_weight.cpu().tolist(),
    )
    if backbone_targets is not None:
        config["backbone_targets"] = sorted(backbone_targets)
    (dest / "config.json").write_text(json.dumps(config, indent=2) + "\n")
    print("TRAIN", cell, fold, seed, len(train), len(val), "resume_epoch", len(history), flush=True)
    while len(history) - best_epoch < 15:
        epoch = len(history) + 1
        start = time.monotonic()
        model.train()
        gen = torch.Generator(device=device).manual_seed(effective + 10000 * epoch)
        shuffled = train[torch.randperm(len(train), generator=gen, device=device)]
        sum_loss = torch.zeros((), device=device, dtype=torch.float64)
        for number, idx in enumerate(shuffled.split(128)):
            opt.param_groups[0]["lr"] = 0.001 / (1 + 1e-6 * step)
            opt.zero_grad(set_to_none=True)
            z = model(expand(data[idx], codes), backbone_outputs)
            loss = (
                F.binary_cross_entropy_with_logits(z, y[idx].float(), reduction="none").mean(1)
                * weights[idx]
            ).mean()
            loss.backward()
            opt.step()
            step += 1
            sum_loss += loss.detach().double() * len(idx)
            if epoch == 1 and number == 99:
                torch.cuda.synchronize()
                print("FIRST_100_BATCHES", cell, time.monotonic() - start, "seconds", flush=True)
        train_loss = sum_loss.item() / len(train)
        vloss = validate(model, data, y, val, codes)
        if not math.isfinite(train_loss + vloss):
            raise ValueError(f"Non-finite loss in {dest} at {epoch}")
        if epoch == capture_epoch:
            save(dest / f"epoch_{epoch}.pt", model.state_dict())
        if vloss < best:
            best, best_epoch = vloss, epoch
            best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
        entry = dict(
            epoch=epoch,
            training_bce_weighted=train_loss,
            validation_bce=vloss,
            elapsed_seconds=time.monotonic() - start,
        )
        history.append(entry)
        save(
            last,
            dict(
                history=history,
                best=best,
                best_epoch=best_epoch,
                best_state=best_state,
                step=step,
                opt=opt.state_dict(),
                model=model.state_dict(),
                rng=torch.cuda.get_rng_state(device),
            ),
        )
        pd.DataFrame(history).to_csv(dest / "history.tsv", sep="\t", index=False)
        print(
            "EPOCH",
            cell,
            fold,
            seed,
            epoch,
            train_loss,
            vloss,
            best_epoch,
            entry["elapsed_seconds"],
            flush=True,
        )
    if best_state is None:
        raise RuntimeError("No converged source checkpoint")
    save(dest / "best.pt", best_state)
    model.load_state_dict(torch.load(dest / "best.pt", map_location=device, weights_only=True))
    model.eval()
    replay = validate(model, data, y, val, codes)
    np.testing.assert_allclose(replay, best, atol=1e-7, rtol=0)
    with torch.no_grad():
        probe = val[torch.linspace(0, len(val) - 1, 8, device=device).long()]
        actual = model(expand(data[probe], codes)).cpu().numpy()
    expected = independent_forward(model, data[probe].cpu().numpy())
    np.testing.assert_allclose(
        1 / (1 + np.exp(-expected)), 1 / (1 + np.exp(-actual, dtype=np.float64)), atol=3e-4, rtol=0
    )
    (dest / "verified.json").write_text(
        json.dumps(
            dict(
                status="passed",
                best_epoch=best_epoch,
                stopped_epoch=len(history),
                full_source_val_bce=replay,
                independent_probs=int(actual.size),
            ),
            indent=2,
        )
        + "\n"
    )
    last.unlink()
    print("ACCEPTED_SOURCE_MODEL", cell, fold, seed, best_epoch, len(history), flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--cell", choices=["HepG2", "K562"], required=True)
    p.add_argument("--phase", choices=["pilot", "full"], required=True)
    p.add_argument("--region-order", choices=["rna", "reference"], default="rna")
    a = p.parse_args()
    results = a.out if a.region_order == "rna" else a.out / "reference_order"
    if json.loads((a.out / "input_verification.json").read_text())["status"] != "passed":
        raise ValueError("Source data did not pass independent verification")
    if a.phase == "full" and json.loads((results / "pilot.json").read_text())["source_models"] != 2:
        raise ValueError("Both pilot models and paired scores are required")
    device, cuda = require_cuda()
    for f in range(1 if a.phase == "pilot" else 5):
        for seed in range(1 if a.phase == "pilot" else 3):
            fit(a.out, results, a.cell, f, seed, a.region_order, device, cuda)


if __name__ == "__main__":
    main()
