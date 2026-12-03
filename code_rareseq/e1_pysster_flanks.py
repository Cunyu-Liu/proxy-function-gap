"""Assess the value of 298 flanking bases within the unchanged 400-nt Pysster network."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
import torch

from e1_cross_cell_donors import rank_metrics
from e1_frozen_baselines import require_cuda, stable_seed
from e1_long_context_overlap import read_windows
from e1_pysster101 import Pysster, fit, logits, one_hot, save_split
from e1_pysster_context import METRICS
from e1_pysster_verify import channels_last_forward, interval, training_metadata

LEFT, RIGHT = 149, 251


def inputs(frame, ids, device):
    batch = frame.loc[ids]
    x = one_hot(batch.seq400.tolist(), device, length=400)
    core = one_hot(batch.seq.tolist(), device, length=101)
    for strand, offset in (("+", 149), ("-", 150)):
        take = np.flatnonzero(batch.strand.to_numpy() == strand)
        torch.testing.assert_close(x[take, :, offset : offset + 101], core[take], atol=0, rtol=0)
    center = x[:, :, LEFT:RIGHT].clone()
    x[:, :, :LEFT] = 0.25
    x[:, :, RIGHT:] = 0.25
    torch.testing.assert_close(x[:, :, LEFT:RIGHT], center, atol=0, rtol=0)
    return x


def verify_split(folder, x, batch, scores, device):
    state = torch.load(folder / "best.pt", map_location="cpu", weights_only=True)
    with torch.random.fork_rng(devices=[]):
        model = Pysster(400)
    model.to(device).load_state_dict(state)
    native = logits(model, x).softmax(1)[:, 0].cpu().numpy()
    np.testing.assert_array_equal(native, scores)
    take = np.linspace(0, len(scores) - 1, 12, dtype=int)
    # Build the independent channels-last input from the deposited sequence letters.
    raw = np.full((len(take), 400, 4), 0.25, dtype=np.float64)
    keep = np.array([["ACGT".index(b) for b in seq[LEFT:RIGHT]] for seq in batch.seq400.iloc[take]])
    raw[:, LEFT:RIGHT] = np.eye(4)[keep]
    np.testing.assert_array_equal(x[take].transpose(1, 2).cpu().numpy(), raw)
    independent = channels_last_forward(state, raw)
    conv, dense = torch.backends.cudnn.allow_tf32, torch.backends.cuda.matmul.allow_tf32
    try:
        torch.backends.cudnn.allow_tf32 = False
        torch.backends.cuda.matmul.allow_tf32 = False
        fp32 = logits(model, x[take]).softmax(1)[:, 0].cpu().numpy()
    finally:
        torch.backends.cudnn.allow_tf32 = conv
        torch.backends.cuda.matmul.allow_tf32 = dense
    np.testing.assert_allclose(fp32, independent, rtol=0, atol=3e-6)


def compare(root, e0, genome_file, phase):
    long = root / "e1_tail_pysster_context_20261204"
    out = long / "flank_mask"
    if json.loads((long / "full.json").read_text())["pairs"] != 270:
        raise ValueError("Full-sequence comparisons incomplete")
    if phase == "full" and json.loads((out / "pilot.json").read_text())["pairs"] != 18:
        raise ValueError("The 18 paired pilot fits must pass")
    refs = pd.read_csv(long / "full_tasks.tsv", sep="\t")
    if phase == "pilot":
        refs = refs.query("fold==0 and seed==0")
    device, hw = require_cuda()
    out.mkdir(exist_ok=True)
    records = []
    with pysam.FastaFile(str(genome_file)) as genome:
        for (source, fold), group in refs.groupby(["source", "fold"]):
            fold = int(fold)
            rbp, cell = source.rsplit("_", 1)
            target = rbp + ("_K562" if cell == "HepG2" else "_HepG2")
            key = f"{source}.f{fold}"

            def path(seed):
                return long / key / f"s{seed}/nt400"

            with np.load(path(0) / "predictions.npz") as data:
                rows = {
                    split + "_" + field: data[split + "_" + field]
                    for split in ("train", "val", "test")
                    for field in ("id", "y")
                }
            source_data = read_windows(e0, source, set(np.r_[rows["train_id"], rows["val_id"]]), genome)
            target_data = read_windows(e0, target, set(rows["test_id"]), genome)
            frames = {s: (target_data if s == "test" else source_data) for s in ("train", "val", "test")}
            x = {s: inputs(frames[s], rows[s + "_id"], device) for s in frames}
            labels = {
                s: torch.as_tensor(1 - rows[s + "_y"], device=device, dtype=torch.long)
                for s in ("train", "val")
            }
            task = dict(experiment=source, fold=fold, track="neg2")
            for ref in group.itertuples():
                seed = int(ref.seed)
                original = json.loads((path(seed) / "metadata.json").read_text())
                effective = stable_seed(seed, task)
                if effective != original["effective_seed"]:
                    raise ValueError("Different paired initializations")
                folder = out / key / f"s{seed}"
                folder.mkdir(parents=True, exist_ok=True)
                dest = folder / "predictions.npz"
                if not dest.exists():
                    model, meta = fit(x["train"], labels["train"], x["val"], labels["val"], effective, folder)
                    meta.update(
                        source=source,
                        target=target,
                        fold=fold,
                        seed=seed,
                        effective_seed=effective,
                        cuda=hw,
                        input_length=400,
                        retained_positions_zero_based=[LEFT, RIGHT],
                        batch=128,
                    )
                    (folder / "metadata.json").write_text(json.dumps(meta, indent=2) + "\n")
                    pred = dict(rows)
                    for split in ("val", "test"):
                        save_split(pred, split, model, x[split], rows[split + "_id"], rows[split + "_y"])
                    partial = folder / "predictions.partial.npz"
                    np.savez_compressed(partial, **pred)
                    partial.replace(dest)
                meta = training_metadata(folder)
                with np.load(dest) as blocked, np.load(path(seed) / "predictions.npz") as full:
                    for k, v in rows.items():
                        np.testing.assert_array_equal(blocked[k], v)
                        np.testing.assert_array_equal(full[k], v)
                    for split in ("val", "test"):
                        verify_split(
                            folder,
                            x[split],
                            frames[split].loc[rows[split + "_id"]],
                            blocked[split + "_p"],
                            device,
                        )
                    y = rows["test_y"]
                    old = rank_metrics(y, full["test_p"], device)
                    new = rank_metrics(y, blocked["test_p"], device)
                np.testing.assert_allclose(
                    old, [ref.long_ap, ref.long_ap50, ref.long_auroc], atol=1e-12, rtol=0
                )
                row = dict(
                    rbp=rbp,
                    source=source,
                    fold=fold,
                    seed=seed,
                    n_test=len(y),
                    full_epochs=original["stopped_epoch"],
                    masked_epochs=meta["stopped_epoch"],
                )
                for tag, vals in [("full", old), ("masked", new), ("delta", old - new)]:
                    row.update({tag + "_" + m: value for m, value in zip(METRICS, vals)})
                records.append(row)
                print("VERIFIED_MASK", source, fold, seed, meta["stopped_epoch"], flush=True)
    df = pd.DataFrame(records)
    if len(df) != (18 if phase == "pilot" else 270):
        raise ValueError("Incomplete paired flank panels")
    df.to_csv(out / f"{phase}_tasks.tsv", sep="\t", index=False)
    cols = [a + "_" + m for a in ("masked", "full", "delta") for m in METRICS]
    by = df.groupby("rbp")[cols].mean()
    by.to_csv(out / f"{phase}_per_rbp.tsv", sep="\t")
    row = by.mean().to_dict()
    for m in METRICS:
        k = "delta_" + m
        row[k + "_lo"], row[k + "_hi"] = interval(by[k].to_numpy())
        row[k + "_positive"] = int((by[k] > 0).sum())
    pd.DataFrame([row]).to_csv(out / f"{phase}_summary.tsv", sep="\t", index=False)
    (out / f"{phase}.json").write_text(
        json.dumps(dict(status="passed", pairs=len(df), cuda=hw), indent=2) + "\n"
    )
    print(row, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("root", "e0", "genome"):
        p.add_argument("--" + arg, required=True, type=Path)
    p.add_argument("--phase", choices=["pilot", "full"], required=True)
    args = p.parse_args()
    compare(args.root, args.e0, args.genome, args.phase)
