"""CUDA reimplementation of the Pysster sequence comparator on frozen eCLIP splits."""

import argparse
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from torch import nn
from torch.nn import functional as F

from e1_cross_cell import CrossCellLoader
from e1_cross_cell_checkpoints import sequences
from e1_frozen_baselines import require_cuda, stable_seed


class Pysster(nn.Module):
    """Published sequence CNN, with dropout and constraints from Pysster 1.2.2."""

    def __init__(self, length=101):
        super().__init__()
        kernel = {101: 14, 400: 18}[length]
        self.input_dropout = nn.Dropout(0.1)
        self.convs = nn.ModuleList([nn.Conv1d(channels, 150, kernel) for channels in (4, 150, 150)])
        width = length
        for _ in self.convs:
            width = (width - kernel + 1) // 2
        self.conv_dropout = nn.Dropout(0.3)
        self.hidden = nn.Linear(150 * width, 100)
        self.dense_dropout = nn.Dropout(0.6)
        self.output = nn.Linear(100, 2)
        for layer in [*self.convs, self.hidden, self.output]:
            nn.init.uniform_(layer.weight, -0.05, 0.05)
            nn.init.zeros_(layer.bias)

    def forward(self, x):
        x = self.input_dropout(x)
        for conv in self.convs:
            x = self.conv_dropout(F.max_pool1d(F.relu(conv(x)), 2))
        return self.output(self.dense_dropout(F.relu(self.hidden(x.transpose(1, 2).flatten(1)))))

    @torch.no_grad()
    def constrain(self):
        # Keras max_norm(axis=0) acts on length for Conv1D [length,in,out],
        # and on the input dimension for Dense [in,out]. Output has no constraint.
        for layer, axis in [*((conv, 2) for conv in self.convs), (self.hidden, 1)]:
            norms = torch.linalg.vector_norm(layer.weight, dim=axis, keepdim=True)
            layer.weight.mul_(norms.clamp(max=3) / (norms + 1e-7))


def one_hot(seqs, device, length=101):
    bases = np.full(256, 4, dtype=np.uint8)
    for n, b in enumerate(b"ACGT"):
        bases[b] = n
    bases[ord("U")] = 3
    if any(len(s) != length for s in seqs):
        raise ValueError(f"Expected {length}-nt windows")
    index = bases[np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8)].reshape(-1, length)
    if index.max() > 3:
        raise ValueError("Non-canonical base in eCLIP sequences")
    return (
        torch.eye(4, device=device)[torch.from_numpy(index).to(device, torch.long)]
        .transpose(1, 2)
        .contiguous()
    )


@torch.no_grad()
def logits(model, x):
    model.eval()
    return torch.cat([model(block) for block in x.split(512)])


def fit(x, y, vx, vy, seed, folder):
    torch.manual_seed(seed)
    rng = torch.Generator(device=x.device).manual_seed(seed)
    model = Pysster(x.shape[-1]).to(x.device)
    opt = torch.optim.Adam(model.parameters(), lr=0.0005, eps=1e-7)
    count = torch.bincount(y, minlength=2)
    class_weights = count.max().float() / count
    if count[0] == count[1]:
        class_weights[0] = 1.5  # Published FASTA order is positive, negative.
    best_loss, lr_best = float("inf"), float("inf")
    best_epoch, lr_wait, epoch = 0, 0, 0
    checkpoint = folder / "best.pt"
    with (folder / "history.tsv").open("w", buffering=1) as log:
        log.write("epoch\tlr\ttrain_loss\tval_loss\n")
        while epoch - best_epoch < 15:
            epoch += 1
            model.train()
            total = torch.zeros((), device=x.device)
            lr = opt.param_groups[0]["lr"]
            for idx in torch.randperm(len(y), generator=rng, device=x.device).split(128):
                opt.zero_grad(set_to_none=True)
                # Keras sample weights are averaged by batch size, not by weight sum.
                loss = (
                    F.cross_entropy(model(x[idx]), y[idx], reduction="none") * class_weights[y[idx]]
                ).mean()
                loss.backward()
                opt.step()
                model.constrain()
                total += loss.detach() * len(idx)
            train_loss = (total / len(y)).item()
            val_loss = F.cross_entropy(logits(model, vx), vy).item()
            if not np.isfinite([train_loss, val_loss]).all():
                raise ValueError(f"{folder}: nonfinite loss at epoch {epoch}")
            log.write(f"{epoch}\t{lr:.10g}\t{train_loss:.10g}\t{val_loss:.10g}\n")
            if val_loss < best_loss:
                best_loss, best_epoch = val_loss, epoch
                torch.save(model.state_dict(), checkpoint)
            if val_loss < lr_best - 1e-4:
                lr_best, lr_wait = val_loss, 0
            else:
                lr_wait += 1
                if lr_wait >= 5:
                    opt.param_groups[0]["lr"] *= 0.5
                    lr_wait = 0
    model.load_state_dict(torch.load(checkpoint, map_location=x.device, weights_only=True))
    return model, {
        "best_epoch": best_epoch,
        "stopped_epoch": epoch,
        "best_validation_loss": best_loss,
        "train_pos_weight": class_weights[0].item(),
        "train_neg_weight": class_weights[1].item(),
    }


def save_split(out, prefix, model, x, ids, labels):
    out[prefix + "_id"] = np.asarray(ids, dtype=str)
    out[prefix + "_y"] = np.asarray(labels, dtype=np.int8)
    out[prefix + "_p"] = logits(model, x).softmax(1)[:, 0].cpu().numpy()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("windows-dir", "neg-dir", "positives-audit", "exps-file"):
        p.add_argument("--" + name, required=True)
    p.add_argument("--external", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--folds", default="0")
    p.add_argument("--tracks", default="neg1c,neg2")
    p.add_argument("--seeds", default="0")
    args = p.parse_args()
    device, info = require_cuda()
    loader = CrossCellLoader(args)
    for src, dst in loader.cell_pairs():
        name, target = src["experiment"], dst["experiment"]
        fold, track = src["fold"], src["track"]
        source_seq = sequences(args.windows_dir, args.neg_dir, name)
        train, val, test = src["splits"]
        opposite = dst["splits"][2]
        for seed in map(int, args.seeds.split(",")):
            folder = args.out / f"f{fold}_s{seed}" / f"{name}.{track}"
            folder.mkdir(parents=True, exist_ok=True)
            final = folder / "predictions.npz"
            if final.exists():
                continue
            start = time.monotonic()
            print("TRAIN", name, track, fold, seed, len(train[0]), flush=True)

            def tensor(ids, lookup):
                return one_hot([lookup[i] for i in ids], device)

            x, vx = tensor(train[0], source_seq), tensor(val[0], source_seq)
            y, vy = (
                torch.as_tensor(1 - part[1], dtype=torch.long, device=device) for part in (train, val)
            )
            effective_seed = stable_seed(seed, src)
            model, record = fit(x, y, vx, vy, effective_seed, folder)
            del x, y, vy
            scores = {"train_ids": np.asarray(train[0], dtype=str)}
            save_split(scores, "val", model, vx, *val)
            save_split(scores, "test", model, tensor(test[0], source_seq), *test)
            target_seq = sequences(args.windows_dir, args.neg_dir, target)
            save_split(scores, "cross", model, tensor(opposite[0], target_seq), *opposite)
            if src["rbp"] == "SSB" and track == "neg2":
                atlas = [
                    pd.read_csv(args.external / f"SSB_HEK293T_ecCLIP.{suffix}.tsv", sep="\t")
                    for suffix in ("windows", "negatives")
                ]
                ext = pd.concat(atlas, ignore_index=True)
                labels = np.repeat([1, 0], [len(a) for a in atlas])
                save_split(
                    scores, "hek", model, one_hot(ext.seq.tolist(), device), ext.window_id, labels
                )
            record.update(
                source=name,
                target=target,
                track=track,
                seed=seed,
                fold=fold,
                effective_seed=effective_seed,
                protocol="Pysster-101-source-validation-loss",
                cuda=info,
                torch=str(torch.__version__),
                batch=128,
                elapsed_seconds=time.monotonic() - start,
            )
            (folder / "metadata.json").write_text(json.dumps(record, indent=2) + "\n")
            tmp = folder / "predictions.partial.npz"
            np.savez_compressed(tmp, **scores)
            tmp.replace(final)
            print(
                "ACCEPTED_FIT",
                name,
                track,
                fold,
                seed,
                record["best_epoch"],
                record["stopped_epoch"],
                flush=True,
            )


if __name__ == "__main__":
    main()
