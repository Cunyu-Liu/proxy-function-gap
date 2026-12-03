"""Compare Pysster-101 and both frozen heads on identical cell-restricted donors."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch

from e1_cross_cell_checkpoints import sequences
from e1_cross_cell_donors import rank_metrics
from e1_frozen_baselines import require_cuda, stable_seed
from e1_pysster101 import fit, one_hot, save_split
from e1_pysster_verify import check_training, interval


METRICS = ("ap", "ap50", "auroc")
ENCODERS = ("rnafm", "rinalmo")


def paired_rows(strict, source, fold):
    paths = [strict / enc / f"{source}.f{fold}/retrieval.npz" for enc in ENCODERS]
    with np.load(paths[0]) as first, np.load(paths[1]) as second:
        rows = {}
        for split in ("train", "val", "test"):
            for field in ("id", "y"):
                key = f"{split}_{field}"
                rows[key] = first[key]
                np.testing.assert_array_equal(rows[key], second[key])
    return rows


def fit_paired(folder, strict, task, target, seed, rows, lookups, heads, device, cuda):
    folder.mkdir(parents=True, exist_ok=True)
    final = folder / "predictions.npz"
    source, fold = task["experiment"], task["fold"]
    if not final.exists():
        x, vx, tx = [
            one_hot([lookup[key] for key in rows[split + "_id"]], device)
            for split, lookup in zip(("train", "val", "test"), lookups)
        ]
        y, vy = [
            torch.as_tensor(1 - rows[s + "_y"], device=device, dtype=torch.long)
            for s in ("train", "val")
        ]
        initial_seed = stable_seed(seed, task)
        model, record = fit(x, y, vx, vy, initial_seed, folder)
        record.update(
            source=source,
            target=target,
            fold=fold,
            seed=seed,
            effective_seed=initial_seed,
            protocol="Pysster-101-cell-restricted-donors",
            batch=128,
            cuda=cuda,
        )
        scores = {"train_id": rows["train_id"], "train_y": rows["train_y"]}
        for split, features in (("val", vx), ("test", tx)):
            save_split(scores, split, model, features, rows[split + "_id"], rows[split + "_y"])
        (folder / "metadata.json").write_text(json.dumps(record, indent=2) + "\n")
        partial = folder / "predictions.partial.npz"
        np.savez_compressed(partial, **scores)
        partial.replace(final)
    with np.load(final) as result:
        for key, values in rows.items():
            np.testing.assert_array_equal(values, result[key])
        meta = check_training(folder, result, lookups[1])
        if (meta["source"], meta["target"], meta["fold"], meta["seed"]) != (source, target, fold, seed):
            raise ValueError(f"Checkpoint identity differs in {folder}")
        for split in ("val", "test"):
            prob = result[split + "_p"]
            if not np.isfinite(prob).all() or np.any((prob < 0) | (prob > 1)):
                raise ValueError(f"Invalid {split} probability in {folder}")
        cnn = rank_metrics(rows["test_y"], result["test_p"], device)
    records = []
    for enc in ENCODERS:
        with np.load(strict / enc / f"{source}.f{fold}/s{seed}.npz") as fitted:
            head = rank_metrics(rows["test_y"], fitted["test"], device)
        original = heads.loc[(enc, source, fold, seed)]
        np.testing.assert_allclose(head, [original["head_" + m] for m in METRICS], rtol=0, atol=1e-12)
        row = dict(
            encoder=enc,
            source=source,
            rbp=source.rsplit("_", 1)[0],
            fold=fold,
            seed=seed,
            best_epoch=meta["best_epoch"],
            stopped_epoch=meta["stopped_epoch"],
        )
        for name, values in (("cnn", cnn), ("head", head), ("delta", head - cnn)):
            row.update({name + "_" + m: value for m, value in zip(METRICS, values)})
        records.append(row)
    print("VERIFIED", source, fold, seed, meta["stopped_epoch"], flush=True)
    return records


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--e0", type=Path, required=True)
    p.add_argument("--phase", choices=["pilot", "full"], required=True)
    args = p.parse_args()
    strict = args.root / "e1_tail_cross_cell_strict_20261204"
    if json.loads((strict / "full.json").read_text())["fits"] != 540:
        raise ValueError("Expected the complete donor-restricted head matrix")
    out = args.root / "e1_tail_pysster_strict_20261204"
    pilot = args.phase == "pilot"
    if not pilot and json.loads((out / "pilot.json").read_text())["paired_rows"] != 2:
        raise ValueError("Pilot pair incomplete")
    heads = pd.read_csv(strict / "tasks.tsv", sep="\t").set_index(["encoder", "source", "fold", "seed"])
    device, cuda = require_cuda()
    records = []
    sources = ["SSB_K562"] if pilot else sorted(heads.index.unique("source"))
    for source in sources:
        rbp, cell = source.rsplit("_", 1)
        target = rbp + ("_HepG2" if cell == "K562" else "_K562")
        local, other = [sequences(args.e0 / "windows", args.e0 / "neg", s) for s in (source, target)]
        for fold in range(1) if pilot else range(5):
            rows = paired_rows(strict, source, fold)
            task = dict(experiment=source, fold=fold, track="neg2")
            for seed in range(1) if pilot else range(3):
                folder = out / f"{source}.f{fold}" / f"s{seed}"
                records.extend(
                    fit_paired(
                        folder,
                        strict,
                        task,
                        target,
                        seed,
                        rows,
                        (local, local, other),
                        heads,
                        device,
                        cuda,
                    )
                )
    n = 1 if pilot else 270
    if len(records) != 2 * n:
        raise ValueError("Incomplete paired matrix")
    if not pilot:
        data = pd.DataFrame(records)
        data.to_csv(out / "tasks.tsv", sep="\t", index=False)
        cols = [c for c in data if c.startswith(("head_", "cnn_", "delta_"))]
        unit = data.groupby(["encoder", "rbp"])[cols].mean().reset_index()
        unit.to_csv(out / "per_rbp.tsv", sep="\t", index=False)
        summary = []
        for enc, group in unit.groupby("encoder"):
            row = dict(encoder=enc, n_rbp=len(group), **group[cols].mean().to_dict())
            for m in METRICS:
                key = "delta_" + m
                row[key + "_lo"], row[key + "_hi"] = interval(group[key])
                row[key + "_positive"] = int((group[key] > 0).sum())
            summary.append(row)
        pd.DataFrame(summary).to_csv(out / "summary.tsv", sep="\t", index=False)
    (out / (args.phase + ".json")).write_text(
        json.dumps(
            dict(
                status="passed",
                fits=n,
                paired_rows=len(records),
                channels_last_validation_values=12 * n,
                cuda=cuda,
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
