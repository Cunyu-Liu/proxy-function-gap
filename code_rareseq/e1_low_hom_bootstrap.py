#!/usr/bin/env python3
"""POST-HOC supplementary low-homology paired window bootstrap (AUROC only).

Does NOT upgrade the prespecified descriptive label of the low-homology slice.
Slice per experiment: all test negatives + positives with d_hom < threshold.
AUROC is class-prior independent; AUPRC is reported as observed only (prior-sensitive).
Method mirrors e1_paired_bootstrap.py: within-experiment window resampling, macro over experiments.
"""
import argparse
import multiprocessing as mp
import os

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

from e1_locked_logger import E1RunLogger as RunLogger
from log_run import sha256_file

_DATA = None


def both_metrics(y, score):
    if y.min() == y.max():
        return np.nan, np.nan
    return roc_auc_score(y, score), average_precision_score(y, score)


def one_draw(args):
    seed, groups = args
    rng = np.random.default_rng(seed) if seed is not None else None
    per_exp = []
    for y, reference, modern in groups:
        ii = rng.integers(0, len(y), len(y)) if rng is not None else np.arange(len(y))
        yr = y[ii]
        ref = np.array(both_metrics(yr, reference[ii]))
        mod = np.array(both_metrics(yr, modern[ii]))
        per_exp.append(mod - ref)
    return np.nanmean(per_exp, axis=0)


def init_worker(groups):
    global _DATA
    _DATA = groups


def worker(seed):
    return one_draw((seed, _DATA))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--predictions", required=True, help="predictions_with_identity.tsv.gz (model/d_hom columns)")
    ap.add_argument("--modern-name", required=True)
    ap.add_argument("--reference-name", required=True)
    ap.add_argument("--low-hom-max", type=float, default=0.60)
    ap.add_argument("--tracks", default="neg1c,neg2")
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-boot", type=int, default=10000)
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--seed", type=int, default=20261130)
    ap.add_argument("--log", default="/home/ProxyFunctionGap/logs/experiments.jsonl")
    ap.add_argument("--data-version", default="e0-v2-id90-strict3train-main")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    lg = RunLogger(args.log, stage="E1", kind="low-hom-bootstrap-posthoc")
    config = vars(args).copy()
    config["code_sha256"] = sha256_file(os.path.abspath(__file__))
    lg.start(config=config, seed=args.seed, data_version=args.data_version,
             inputs=[args.predictions], code_version=config["code_sha256"])
    pred = pd.read_csv(args.predictions, sep="\t")
    if "split" in pred.columns:
        pred = pred[pred.split == "test"]
    base_keys = ["experiment", "rbp", "tier", "fold", "track", "window_id", "label"]
    keys = base_keys + ["occurrence"]
    modern_names = args.modern_name.split(",")
    frames = {}
    for name in modern_names + [args.reference_name]:
        f = pred[pred.model == name].copy()
        if f.empty:
            raise ValueError(f"model {name} not in predictions")
        f["occurrence"] = f.groupby(base_keys, sort=False).cumcount()
        frames[name] = f[keys + ["score", "d_hom"]].rename(columns={"score": name})
    mod = frames[modern_names[0]][keys + ["d_hom"] + modern_names[:1]]
    for name in modern_names[1:]:
        mod = mod.merge(frames[name][keys + [name]], on=keys, validate="one_to_one")
    mod["modern"] = mod[modern_names].mean(axis=1)
    data = mod[keys + ["d_hom", "modern"]].merge(
        frames[args.reference_name][keys + [args.reference_name]], on=keys, validate="one_to_one")
    data = data[(data.label == 0) | ((data.label == 1) & (data.d_hom < args.low_hom_max))]
    rows = []
    for track in args.tracks.split(","):
        subset = data[data.track == track]
        groups = []
        for _, g in subset.groupby("experiment", sort=True):
            if g.label.nunique() < 2:
                continue
            groups.append((g.label.to_numpy(), g[args.reference_name].to_numpy(), g["modern"].to_numpy()))
        observed = one_draw((None, groups))
        seeds_boot = np.random.SeedSequence(args.seed).generate_state(args.n_boot) + np.uint32(args.seed)
        if args.jobs > 1:
            with mp.Pool(args.jobs, initializer=init_worker, initargs=(groups,)) as pool:
                draws = []
                for i, d in enumerate(pool.imap_unordered(worker, seeds_boot, chunksize=20)):
                    draws.append(d)
                    if (i + 1) % 2000 == 0:
                        print(f"PROGRESS {track} {i+1}/{args.n_boot}", flush=True)
                boot = np.array(draws)
        else:
            boot = np.array([one_draw((s, groups)) for s in seeds_boot])
        np.savez_compressed(os.path.join(args.out, f"bootstrap_{track}_lowhom.npz"), deltas=boot)
        values = boot[:, 0]
        values = values[np.isfinite(values)]
        p = min(1.0, 2 * (1 + min(np.sum(values <= 0), np.sum(values >= 0))) / (len(values) + 1))
        rows.append({"track": track, "slice": f"low_hom<{args.low_hom_max:.2f}", "metric": "auroc",
                     "n_experiments": len(groups), "n_seeds": len(modern_names), "n_boot": len(values),
                     "observed_delta": observed[0], "ci_low": np.quantile(values, 0.025),
                     "ci_high": np.quantile(values, 0.975), "p_two_sided": p,
                     "auprc_observed_only": observed[1],
                     "note": "POST-HOC supplementary; AUPRC prior-sensitive, no CI"})
        print("BOOT_DONE", track, flush=True)
    result = pd.DataFrame(rows)
    result.to_csv(os.path.join(args.out, "low_hom_bootstrap.tsv"), sep="\t", index=False)
    lg.finish(metrics={"results": result.to_dict(orient="records")}, outputs=[args.out],
              notes="POST-HOC supplementary AUROC bootstrap; prespecified descriptive label unchanged")
    print(result.round(6).to_string(index=False))
    print("LOW_HOM_BOOT_DONE", args.out)


if __name__ == "__main__":
    main()