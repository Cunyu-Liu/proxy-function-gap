#!/usr/bin/env python3
"""POST-HOC supplementary E5 whole-RBP-holdout AUROC-OOD bootstrap.

Does NOT upgrade the prespecified descriptive label of the E5 pilot.
For each RBP x track x seed score npz, resamples windows within the pair and
computes AUROC-OOD CIs for msp/energy/deep_knn; flags CIs spanning 0.5.
Spawn context + thread caps (fork+threadpool deadlock lesson, 2026-11-30).
"""
import argparse
import multiprocessing as mp
import os

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

_DATA = None


def one_draw(args):
    seed, y, scores = args
    rng = np.random.default_rng(seed)
    ii = rng.integers(0, len(y), len(y)) if seed is not None else np.arange(len(y))
    yr = y[ii]
    if yr.min() == yr.max():
        return np.full(scores.shape[0], np.nan)
    return np.array([roc_auc_score(yr, scores[j, ii]) for j in range(scores.shape[0])])


def init_worker(data):
    global _DATA
    _DATA = data


def worker(seed):
    y, scores = _DATA
    return one_draw((seed, y, scores))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scores-dir", required=True, help="directory with {RBP}_{track}.npz score files")
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--seed", type=int, default=20261130)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    methods = ("msp", "energy", "deep_knn")
    rows = []
    files = sorted(f for f in os.listdir(args.scores_dir) if f.endswith(".npz"))
    if not files:
        raise ValueError(f"no npz in {args.scores_dir}")
    for fn in files:
        with np.load(os.path.join(args.scores_dir, fn), allow_pickle=False) as z:
            y = z["y_ood"].astype(np.int8)
            scores = np.stack([z[m].astype(np.float64) for m in methods])
        rbp, track = fn[:-4].rsplit("_", 1)
        observed = one_draw((None, y, scores))
        ctx = mp.get_context("spawn")
        seeds_boot = np.random.SeedSequence(args.seed).generate_state(args.n_boot) + np.uint32(args.seed)
        with ctx.Pool(args.jobs, initializer=init_worker, initargs=((y, scores),)) as pool:
            boot = np.array(list(pool.imap_unordered(worker, seeds_boot, chunksize=20)))
        for j, m in enumerate(methods):
            v = boot[:, j]
            v = v[np.isfinite(v)]
            lo, hi = np.quantile(v, 0.025), np.quantile(v, 0.975)
            rows.append({"rbp": rbp, "track": track, "method": m, "n_windows": len(y),
                         "observed_auroc_ood": observed[j], "ci_low": lo, "ci_high": hi,
                         "spans_half": bool(lo <= 0.5 <= hi), "n_boot": len(v),
                         "note": "POST-HOC supplementary; prespecified descriptive label unchanged"})
        print("PAIR_DONE", fn, flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(args.out, "e5_ood_bootstrap.tsv"), sep="\t", index=False)
    summ = df.groupby("method").agg(mean_auroc=("observed_auroc_ood", "mean"),
                                    n_pairs=("rbp", "count"),
                                    n_spans_half=("spans_half", "sum")).reset_index()
    summ.to_csv(os.path.join(args.out, "e5_ood_bootstrap_summary.tsv"), sep="\t", index=False)
    print(summ.round(5).to_string(index=False))
    print("E5_OOD_BOOT_DONE", args.out)


if __name__ == "__main__":
    main()