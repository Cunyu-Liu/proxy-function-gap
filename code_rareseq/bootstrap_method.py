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
    ap.add_argument("--method-extra", nargs="*", default=[], help="additional seed test_metrics.tsv (same order as --bce-extra)")
    ap.add_argument("--bce-extra", nargs="*", default=[], help="additional seed E1 modern_results.tsv")
    ap.add_argument("--extra-baseline", nargs="*", default=[],
                    help="additional per-task baseline TSVs included in the strongest-reference max (e.g. LDAM for M-B gate)")
    ap.add_argument("--fold", type=int, default=0)
    ap.add_argument("--n-boot", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    if len(args.method_extra) != len(args.bce_extra):
        raise ValueError("--method-extra and --bce-extra must have equal length")
    k = load_tasks(args.knn, args.fold)
    extras = [load_tasks(p, args.fold) for p in args.extra_baseline]
    pairs = [(load_tasks(args.method, args.fold), load_tasks(args.bce, args.fold))]
    for mp, bp in zip(args.method_extra, args.bce_extra):
        pairs.append((load_tasks(mp, args.fold), load_tasks(bp, args.fold)))
    common = k.index
    for m, b in pairs:
        common = common.intersection(m.index).intersection(b.index)
    for e in extras:
        common = common.intersection(e.index)
    if len(common) == 0:
        raise ValueError("no paired tasks among method/bce/knn")
    pairs = [(m.loc[common], b.loc[common]) for m, b in pairs]
    k = k.loc[common]
    extras = [e.loc[common] for e in extras]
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
                kv = k.loc[idx, metric].to_numpy()
                ref = np.maximum(kv, np.max([e.loc[idx, metric].to_numpy() for e in extras], axis=0)) if extras else kv
                db_list, dbest_list = [], []
                for m, b in pairs:
                    mv = m.loc[idx, metric].to_numpy()
                    bv = b.loc[idx, metric].to_numpy()
                    db_list.append(mv - bv)
                    dbest_list.append(mv - np.maximum(bv, ref))
                d_bce = np.mean(db_list, axis=0)
                d_best = np.mean(dbest_list, axis=0)
                lo, hi = boot_delta(d_best, args.n_boot, rng)
                n_pos = int((d_best > 0).sum())
                p = float(binomtest(n_pos, n, 0.5).pvalue)
                rows.append({"track": track, "tier": tier, "metric": metric, "n_tasks": n,
                             "n_seeds": len(pairs),
                             "delta_vs_bce": float(d_bce.mean()),
                             "delta_vs_best": float(d_best.mean()),
                             "ci95_low": lo, "ci95_high": hi,
                             "p_sign": p, "min_attainable_p": 2 * 0.5 ** n,
                             "n_positive": n_pos})
    df = pd.DataFrame(rows)
    df.to_csv(args.out, sep="\t", index=False)
    print(df.round(6).to_string(index=False))
    json.dump({"n_boot": args.n_boot, "seed": args.seed, "fold": args.fold,
               "n_seeds": len(pairs), "n_paired_tasks": len(common)},
              open(args.out + ".json", "w"), indent=2)
    print("BOOTSTRAP_DONE", args.out)


if __name__ == "__main__":
    main()