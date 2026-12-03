"""Compare both frozen 101-nt heads with the two CNN lengths on the exact clean training and test rows."""

import argparse
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

from e1_cross_cell_checkpoints import score_checkpoint
from e1_cross_cell_donors import rank_metrics
from e1_cross_cell_strict import ENCODERS, fit_and_verify_head
from e1_frozen_baselines import TaskLoader, require_cuda
from e1_pysster_verify import interval


METRICS = ("ap", "ap50", "auroc")


def panel(long_run, short_run, strict):
    with np.load(long_run / "predictions.npz") as a, np.load(
        short_run / "predictions.npz"
    ) as b, np.load(strict / "retrieval.npz") as orig:
        cleaned = {}
        masks = {}
        for s in ("train", "val", "test"):
            mask = np.isin(orig[s + "_id"], a[s + "_id"])
            masks[s] = mask
            for suffix in ("id", "y"):
                key = s + "_" + suffix
                cleaned[key] = a[key]
                np.testing.assert_array_equal(a[key], b[key])
                np.testing.assert_array_equal(orig[key][mask], a[key])
        return cleaned, masks, orig["test_id"], b["test_p"], a["test_p"]


def run_task(out, source, fold, seeds, enc, cfg, loader, device, info, strict, cnn):
    key = f"{source}.f{fold}"
    target = source.rsplit("_", 1)[0] + ("_K562" if source.endswith("_HepG2") else "_HepG2")
    rbp = source.rsplit("_", 1)[0]
    folder = out / enc / key
    folder.mkdir(parents=True, exist_ok=True)
    original = strict / enc / key
    task = dict(
        experiment=source,
        fold=fold,
        val_fold=(fold + 1) % 5,
        train_folds=sorted(set(range(5)) - {fold, (fold + 1) % 5}),
        track="neg2",
    )
    arrays = None
    rows = []
    for seed in seeds:
        run = cnn / key / f"s{seed}"
        cleaned, masks, orig_test_id, short_p, long_p = panel(run / "nt400", run / "nt101", original)
        if arrays is None:
            arrays = [
                (cleaned[s + "_id"], loader.embeddings(owner, cleaned[s + "_id"]), cleaned[s + "_y"])
                for s, owner in (("train", source), ("val", source), ("test", target))
            ]
            reuse = bool(masks["train"].all() and masks["val"].all())
            if reuse:
                orig_test_x = loader.embeddings(target, orig_test_id)
        for split, arr in zip(("train", "val", "test"), arrays):
            np.testing.assert_array_equal(arr[0], cleaned[split + "_id"])
            np.testing.assert_array_equal(arr[2], cleaned[split + "_y"])
        if reuse:
            with np.load(original / f"s{seed}.npz") as prior:
                val, all_test = score_checkpoint(
                    original / f"s{seed}.pt", task, seed, arrays[1][1], orig_test_x, device
                )
                np.testing.assert_array_equal(val, prior["val"])
                np.testing.assert_array_equal(all_test, prior["test"])
                test = all_test[masks["test"]]
        else:
            fit_and_verify_head(folder, task, arrays, seed, cfg, device, info)
            with np.load(folder / f"s{seed}.npz") as trained:
                test = trained["test"]
        y = cleaned["test_y"]
        head = rank_metrics(y, test, device)
        for spec, pred in [(101, short_p), (400, long_p)]:
            comp = rank_metrics(y, pred, device)
            r = dict(
                encoder=enc,
                source=source,
                rbp=rbp,
                fold=fold,
                seed=seed,
                length=spec,
                original_fit_reused=reuse,
                train=len(arrays[0][0]),
                val=len(arrays[1][0]),
                test=len(y),
            )
            for tag, values in [("head", head), ("cnn", comp), ("delta", head - comp)]:
                r.update({tag + "_" + m: v for m, v in zip(METRICS, values)})
            rows.append(r)
        print("VERIFIED_MATCH", enc, source, fold, seed, "reused" if reuse else "refit", flush=True)
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--phase", choices=["first-fold", "full"], required=True)
    args = p.parse_args()
    root = args.root
    out = root / "e1_tail_context_heads_20261204"
    out.mkdir(exist_ok=True)
    cnn = root / "e1_tail_pysster_context_20261204"
    strict = root / "e1_tail_cross_cell_strict_20261204"
    full = args.phase == "full"
    n = 270 if full else 18
    if json.loads((cnn / f"{args.phase}.json").read_text())["pairs"] != n:
        raise ValueError("CNN comparison incomplete")
    if full and json.loads((out / "first-fold.json").read_text())["head_fits"] != 36:
        raise ValueError("First fold incomplete")
    sources = sorted(pd.read_csv(strict / "tasks.tsv", sep="\t").source.unique())
    device, info = require_cuda()
    records = []
    for enc in ENCODERS:
        cfg = SimpleNamespace(**json.loads((strict / f"{enc}_full_config.json").read_text()))
        loader = TaskLoader(cfg)
        for source in sources:
            for f in range(5 if full else 1):
                records.extend(
                    run_task(
                        out,
                        source,
                        f,
                        range(3 if full else 1),
                        enc,
                        cfg,
                        loader,
                        device,
                        info,
                        strict,
                        cnn,
                    )
                )
        del loader
    frame = pd.DataFrame(records)
    if len(frame) != 4 * n:
        raise ValueError("Incomplete common-row comparison")
    frame.to_csv(out / f"{args.phase}_tasks.tsv", sep="\t", index=False)
    cols = [tag + "_" + m for tag in ("head", "cnn", "delta") for m in METRICS]
    unit = frame.groupby(["encoder", "length", "rbp"])[cols].mean().reset_index()
    unit.to_csv(out / f"{args.phase}_per_rbp.tsv", sep="\t", index=False)
    summaries = []
    for (enc, length), g in unit.groupby(["encoder", "length"]):
        r = dict(encoder=enc, length=length, proteins=len(g), **g[cols].mean().to_dict())
        for m in METRICS:
            k = "delta_" + m
            r[k + "_lo"], r[k + "_hi"] = interval(g[k].to_numpy())
            r[k + "_positive"] = int((g[k] > 0).sum())
        summaries.append(r)
    pd.DataFrame(summaries).to_csv(out / f"{args.phase}_summary.tsv", sep="\t", index=False)
    fits = frame.query("length==400")
    (out / (args.phase + ".json")).write_text(
        json.dumps(
            dict(
                status="passed",
                head_fits=len(fits),
                reused=int(fits.original_fit_reused.sum()),
                refitted=int((~fits.original_fit_reused).sum()),
                cuda=info,
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
