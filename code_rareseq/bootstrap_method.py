#!/usr/bin/env python3
"""Task-level paired bootstrap for method-candidate verdicts (fold-level, no training).

Pairs method per-task test metrics with E1 frozen BCE and kNN on (experiment, track).
Reference per metric = max(BCE, kNN) (strongest accepted baseline, best per metric).
Resamples tasks with replacement (10,000), percentile 95% CI of the mean delta,
exact two-sided sign test with the finite-sample minimum attainable p reported.
"""
import argparse
import json

import numpy as np
import pandas as pd
from scipy.stats import binomtest


def load_tasks(path, fold):
    df = pd.read_csv(path, sep="\t")
    if "split" in df.columns:
        df = df[df.split == "test"]
    if "fold" in df.columns:
        df = df[df.fold == fold]
    return df.set_index(["experiment", "track"])[["auroc", "auprc"]]


def boot_delta(delta, n_boot, rng):
    n = len(delta)
    idx = rng.integers(0, n, size=(n_boot, n))
    means = delta[idx].mean(axis=1)
    return float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--method", required=True, help="method test_metrics.tsv (per-task)")
    ap.add_argument("--bce", required=True, help="E1 modern_results.tsv (per-task, split col)")
    ap.add_argument("--knn", required=True, help="E1 knn_results.tsv (per-task, split col)")
    ap.add_argument("--fold", type=int, default=0)
    ap.add_argument("--n-boot", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    m = load_tasks(args.method, args.fold)
    b = load_tasks(args.bce, args.fold)
    k = load_tasks(args.knn, args.fold)
    common = m.index.intersection(b.index).intersection(k.index)
    if len(common) == 0:
        raise ValueError("no paired tasks among method/bce/knn")
    m, b, k = m.loc[common], b.loc[common], k.loc[common]
    tiers = pd.read_csv(args.bce, sep="\t")
    if "fold" in tiers.columns:
        tiers = tiers[tiers.fold == args.fold]
    tier_of = tiers.drop_duplicates("experiment").set_index("experiment").tier
    rng = np.random.default_rng(args.seed)
    rows = []
    for track in sorted({t for _, t in common}):
        sel = [i for i in common if i[1] == track]
        for tier in ("head", "mid", "tail"):
            idx = [i for i in sel if tier_of.get(i[0], "mid") == tier]
            if not idx:
                continue
            n = len(idx)
            for metric in ("auroc", "auprc"):
                mv = m.loc[idx, metric].to_numpy()
                bv = b.loc[idx, metric].to_numpy()
                kv = k.loc[idx, metric].to_numpy()
                d_bce = mv - bv
                d_best = mv - np.maximum(bv, kv)
                lo, hi = boot_delta(d_best, args.n_boot, rng)
                n_pos = int((d_best > 0).sum())
                p = float(binomtest(n_pos, n, 0.5).pvalue)
                rows.append({"track": track, "tier": tier, "metric": metric, "n_tasks": n,
                             "delta_vs_bce": float(d_bce.mean()),
                             "delta_vs_best": float(d_best.mean()),
                             "ci95_low": lo, "ci95_high": hi,
                             "p_sign": p, "min_attainable_p": 2 * 0.5 ** n,
                             "n_positive": n_pos})
    df = pd.DataFrame(rows)
    df.to_csv(args.out, sep="\t", index=False)
    print(df.round(6).to_string(index=False))
    json.dump({"n_boot": args.n_boot, "seed": args.seed, "fold": args.fold,
               "n_paired_tasks": len(common)}, open(args.out + ".json", "w"), indent=2)
    print("BOOTSTRAP_DONE", args.out)


if __name__ == "__main__":
    main()