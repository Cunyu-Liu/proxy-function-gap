#!/usr/bin/env python3
"""M-B SADE-style test-agnostic expert aggregation (post-hoc analysis, CPU; no training).

Aggregates diverse experts' per-window scores WITHOUT test labels in the weighting:
  A0 uniform mean (control lower bound)
  A1 confidence-weighted (per-task weight = mean 1 - normalized entropy of sigmoid score)
  A2 leave-one-out agreement-weighted (pseudo-label consensus among experts)
Selection by val tail macro AUPRC; test evaluated only for the selected method.
Trigger gate (prereg): run only after M-A and M-LDAM both fail their promotion gates.
Experts are accepted prediction TSVs (experiment/rbp/tier/fold/track/split/window_id/label/score).
"""
import argparse
import gzip
import json
import os

import numpy as np
import pandas as pd


def load_expert(path, fold, split):
    path = path.format(split=split)
    op = gzip.open if path.endswith(".gz") else open
    df = pd.read_csv(op(path, "rt"), sep="\t")
    df = df[(df.fold == fold) & (df.split == split)]
    if df.empty:
        raise ValueError(f"expert file {path} has no rows for fold={fold} split={split}")
    return df


def aggregate(scores):
    # scores: [n_windows, n_experts] probabilities in (0,1)
    p = np.clip(scores, 1e-6, 1 - 1e-6)
    out = {"A0_uniform": p.mean(axis=1)}
    ent = -(p * np.log(p) + (1 - p) * np.log(1 - p)) / np.log(2)
    conf = (1 - ent).mean(axis=0)  # per-expert mean confidence
    w1 = conf / conf.sum()
    out["A1_confidence"] = p @ w1
    yhat = (p > 0.5).astype(float)
    n = p.shape[1]
    agree = np.zeros(n)
    for e in range(n):
        others = [f for f in range(n) if f != e]
        if others:
            agree[e] = np.mean([np.mean(yhat[:, e] == yhat[:, f]) for f in others])
    w2 = agree / agree.sum() if agree.sum() > 0 else np.ones(n) / n
    out["A2_agreement"] = p @ w2
    return out


def metrics(y, s):
    from sklearn.metrics import roc_auc_score, average_precision_score
    if len(np.unique(y)) < 2:
        return np.nan, np.nan
    return float(roc_auc_score(y, s)), float(average_precision_score(y, s))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--experts", nargs="+", required=True,
                    help="name=path pairs; path may contain {split} placeholder for split-specific files")
    ap.add_argument("--fold", type=int, default=0)
    ap.add_argument("--tracks", default="neg1c,neg2")
    ap.add_argument("--positives-audit", default="/root/rareseq/data/e0/positives_audit.tsv")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    experts = {}
    for spec in args.experts:
        name, path = spec.split("=", 1)
        experts[name] = path
    names = list(experts)
    from e1_frozen_baselines import load_tiers
    tiers = load_tiers(args.positives_audit)

    rows = []
    for split in ("val", "test"):
        loaded = {n: load_expert(experts[n], args.fold, split) for n in names}
        base = loaded[names[0]]
        keys = ["experiment", "track", "window_id"]
        base = base.sort_values(keys).reset_index(drop=True)
        # align all experts to base window order
        mats, labels, meta = [], [], []
        ok = True
        for n in names:
            d = loaded[n].sort_values(keys).reset_index(drop=True)
            if not (d[keys].values == base[keys].values).all():
                raise ValueError(f"expert {n} window set differs from {names[0]}")
            mats.append(d.score.to_numpy())
        scores = np.stack(mats, axis=1)
        # per-expert sigmoid if that expert's scores look like logits (range outside [0,1])
        for j in range(scores.shape[1]):
            col = scores[:, j]
            if col.min() < 0 or col.max() > 1:
                scores[:, j] = 1 / (1 + np.exp(-col))
        aggs = aggregate(scores)
        y = base.label.to_numpy()
        exp_arr = base.experiment.to_numpy()
        trk_arr = base.track.to_numpy()
        for method, agg in aggs.items():
            for exp in np.unique(exp_arr):
                for trk in args.tracks.split(","):
                    m = (exp_arr == exp) & (trk_arr == trk)
                    if m.sum() == 0:
                        continue
                    auroc, auprc = metrics(y[m], agg[m])
                    rbp = exp.rsplit("_", 1)[0]
                    rows.append({"method": method, "experiment": exp, "rbp": rbp,
                                 "tier": tiers.get(rbp, "mid"), "track": trk, "fold": args.fold,
                                 "split": split, "auroc": auroc, "auprc": auprc, "n_eval": int(m.sum())})
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(args.out, "agg_metrics.tsv"), sep="\t", index=False)
    val = df[(df.split == "val") & (df.tier == "tail")]
    sel = val.groupby("method").auprc.mean()
    best = sel.idxmax()
    test = df[(df.split == "test") & (df.method == best)]
    summ = test.groupby(["track", "tier"])[["auroc", "auprc"]].mean().round(6)
    summ.to_csv(os.path.join(args.out, "selected_test_summary.tsv"), sep="\t")
    json.dump({"selected_method": best, "val_tail_auprc_by_method": sel.to_dict(),
               "experts": names}, open(os.path.join(args.out, "selection.json"), "w"), indent=2)
    print("VAL_TAIL_AUPRC_BY_METHOD\n" + sel.round(6).to_string())
    print(f"\nSELECTED {best}\n" + summ.to_string())
    print("M_B_SADE_DONE", args.out)


if __name__ == "__main__":
    main()