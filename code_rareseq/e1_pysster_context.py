"""Paired 400- and 101-nt Pysster under the same cell-restricted donor splits."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
import torch

from e1_cross_cell_donors import rank_metrics
from e1_frozen_baselines import require_cuda, stable_seed
from e1_long_context_overlap import nearest_training_center, read_windows
from e1_pysster101 import fit, one_hot, save_split
from e1_pysster_strict import METRICS, paired_rows
from e1_pysster_verify import check_training, interval, keras_layout_forward


def prepare(e0, genome, panels, source, target):
    ids = {name: set() for name in (source, target)}
    for panel in panels.values():
        for split, name in (("train", source), ("val", source), ("test", target)):
            ids[name].update(panel[split + "_id"])
    return {name: read_windows(e0, name, keys, genome) for name, keys in ids.items()}


def restrict(rows, tables, source, target):
    train = tables[source].loc[rows["train_id"]]
    val = tables[source].loc[rows["val_id"]]
    test = tables[target].loc[rows["test_id"]]
    # Keep the fixed input-audit definition: overlap excludes all originally
    # allocated source rows, even if an ambiguous flank later removes that row.
    masks = {
        "train": train.canonical400.to_numpy(),
        "val": val.canonical400.to_numpy() & (nearest_training_center(val, train) >= 400),
        "test": test.canonical400.to_numpy()
        & (nearest_training_center(test, pd.concat([train, val])) >= 400),
    }
    return {
        split + "_" + field: rows[split + "_" + field][mask]
        for split, mask in masks.items()
        for field in ("id", "y")
    }, masks


def estimate(
    folder, strict_short, length, task, target, seed, rows, masks, source_seq, target_seq, device, cuda
):
    folder.mkdir(parents=True, exist_ok=True)
    final = folder / "predictions.npz"
    if not final.exists():
        reuse = length == 101 and masks["train"].all() and masks["val"].all()
        if reuse:
            with np.load(strict_short / "predictions.npz") as original:
                for split in ("train", "val"):
                    for field in ("id", "y"):
                        key = split + "_" + field
                        np.testing.assert_array_equal(original[key], rows[key])
                for field in ("id", "y"):
                    key = "test_" + field
                    np.testing.assert_array_equal(original[key][masks["test"]], rows[key])
                scores = dict(**rows, val_p=original["val_p"], test_p=original["test_p"][masks["test"]])
            record = json.loads((strict_short / "metadata.json").read_text())
            record["reused_from"] = str(strict_short)
        else:
            splits = [
                one_hot([lookup[i] for i in rows[s + "_id"]], device, length=length)
                for s, lookup in (("train", source_seq), ("val", source_seq), ("test", target_seq))
            ]
            y, vy = [
                torch.as_tensor(1 - rows[s + "_y"], dtype=torch.long, device=device)
                for s in ("train", "val")
            ]
            initial_seed = stable_seed(seed, task)
            model, record = fit(splits[0], y, splits[1], vy, initial_seed, folder)
            record.update(
                source=task["experiment"],
                target=target,
                fold=task["fold"],
                seed=seed,
                effective_seed=initial_seed,
                batch=128,
                cuda=cuda,
            )
            scores = dict(rows)
            for split, x in (("val", splits[1]), ("test", splits[2])):
                save_split(scores, split, model, x, rows[split + "_id"], rows[split + "_y"])
        record.update(input_length=length, protocol="paired-pysster-clean-donor-context")
        (folder / "metadata.json").write_text(json.dumps(record, indent=2) + "\n")
        partial = folder / "predictions.partial.npz"
        np.savez_compressed(partial, **scores)
        partial.replace(final)
    meta = json.loads((folder / "metadata.json").read_text())
    checkpoint_dir = Path(meta.get("reused_from", folder))
    with np.load(final) as result:
        for key, values in rows.items():
            np.testing.assert_array_equal(result[key], values)
        checked = check_training(checkpoint_dir, result, source_seq)
        if (checked["source"], checked["target"], checked["fold"], checked["seed"]) != (
            task["experiment"],
            target,
            task["fold"],
            seed,
        ):
            raise ValueError(f"Checkpoint mismatch: {checkpoint_dir}")
        for split in ("val", "test"):
            scores = result[split + "_p"]
            if not np.isfinite(scores).all() or np.any((scores < 0) | (scores > 1)):
                raise ValueError(f"Invalid {split} probability in {folder}")
        state = torch.load(checkpoint_dir / "best.pt", map_location="cpu", weights_only=True)
        selected = np.linspace(0, len(rows["test_id"]) - 1, 12, dtype=int)
        replay = keras_layout_forward(state, [target_seq[i] for i in rows["test_id"][selected]])
        np.testing.assert_allclose(replay, result["test_p"][selected], rtol=0, atol=3e-4)
        return rank_metrics(rows["test_y"], result["test_p"], device), checked["stopped_epoch"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("root", "e0", "genome"):
        p.add_argument("--" + k, type=Path, required=True)
    p.add_argument("--phase", choices=["pilot", "first-fold", "full"], required=True)
    args = p.parse_args()
    root = args.root
    strict = root / "e1_tail_cross_cell_strict_20261204"
    original = root / "e1_tail_pysster_strict_20261204"
    audit = root / "e1_tail_pysster400_inputs_20261204"
    out = root / "e1_tail_pysster_context_20261204"
    if json.loads((original / "full.json").read_text())["paired_rows"] != 540:
        raise ValueError("Complete donor-restricted 101-nt panel required")
    if json.loads((audit / "input_audit.json").read_text())["status"] != "passed":
        raise ValueError("Long-context input audit incomplete")
    previous = {"first-fold": ("pilot", 1), "full": ("first-fold", 18)}
    if args.phase in previous:
        stage, n = previous[args.phase]
        if json.loads((out / (stage + ".json")).read_text())["pairs"] != n:
            raise ValueError("Previous stage is incomplete")
    device, cuda = require_cuda()
    pilot, full = args.phase == "pilot", args.phase == "full"
    sources = (
        ["SSB_K562"] if pilot else sorted(pd.read_csv(strict / "tasks.tsv", sep="\t").source.unique())
    )
    expected = pd.read_csv(audit / "tasks.tsv", sep="\t").set_index(["source", "fold", "split", "label"])
    records = []
    with pysam.FastaFile(str(args.genome)) as genome:
        for source in sources:
            rbp, cell = source.rsplit("_", 1)
            target = rbp + ("_HepG2" if cell == "K562" else "_K562")
            panels = {f: paired_rows(strict, source, f) for f in range(5 if full else 1)}
            tables = prepare(args.e0, genome, panels, source, target)
            seqs = {
                name: {n: frame[key].to_dict() for n, key in [(101, "seq"), (400, "seq400")]}
                for name, frame in tables.items()
            }
            for fold, panel in panels.items():
                rows, masks = restrict(panel, tables, source, target)
                task = dict(experiment=source, fold=fold, track="neg2")
                for split in ("val", "test"):
                    for label in (0, 1):
                        if (
                            np.count_nonzero(rows[split + "_y"] == label)
                            != expected.loc[(source, fold, split, label), "clean400"]
                        ):
                            raise ValueError(
                                f"Clean holdout differs from the input audit in {source}, fold {fold}"
                            )
                for seed in range(3 if full else 1):
                    loc = Path(f"{source}.f{fold}") / f"s{seed}"
                    results = [
                        estimate(
                            out / loc / f"nt{n}",
                            original / loc,
                            n,
                            task,
                            target,
                            seed,
                            rows,
                            masks,
                            seqs[source][n],
                            seqs[target][n],
                            device,
                            cuda,
                        )
                        for n in (101, 400)
                    ]
                    (short, short_epoch), (long, long_epoch) = results
                    record = dict(
                        source=source,
                        rbp=rbp,
                        fold=fold,
                        seed=seed,
                        short_stop=short_epoch,
                        long_stop=long_epoch,
                    )
                    for split in ("train", "val", "test"):
                        record["n_" + split] = len(rows[split + "_id"])
                    for tag, values in (("short", short), ("long", long), ("delta", long - short)):
                        record.update({tag + "_" + name: v for name, v in zip(METRICS, values)})
                    records.append(record)
                    print("VERIFIED_PAIR", source, fold, seed, short_epoch, long_epoch, flush=True)
    count = {"pilot": 1, "first-fold": 18, "full": 270}[args.phase]
    if len(records) != count:
        raise ValueError("Incomplete paired context evaluation")
    frame = pd.DataFrame(records)
    frame.to_csv(out / f"{args.phase}_tasks.tsv", sep="\t", index=False)
    if not pilot:
        cols = [f"{t}_{m}" for t in ("short", "long", "delta") for m in METRICS]
        unit = frame.groupby("rbp")[cols].mean()
        unit.to_csv(out / f"{args.phase}_per_rbp.tsv", sep="\t")
        summary = dict(n_rbp=len(unit), **unit.mean().to_dict())
        for m in METRICS:
            key = "delta_" + m
            summary[key + "_lo"], summary[key + "_hi"] = interval(unit[key].to_numpy())
            summary[key + "_positive"] = int((unit[key] > 0).sum())
        pd.DataFrame([summary]).to_csv(out / f"{args.phase}_summary.tsv", sep="\t", index=False)
    (out / (args.phase + ".json")).write_text(
        json.dumps(
            dict(
                status="passed",
                pairs=count,
                independent_validation_and_test_values=count * 2 * 24,
                cuda=cuda,
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
