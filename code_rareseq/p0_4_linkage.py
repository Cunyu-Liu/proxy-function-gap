#!/usr/bin/env python3
"""P0-4 optional linkage: per-RBP proxy reliance vs whole-RBP-OOD degradation.

Prereg (P0_代理功能探针预注册_2026-11-29): RBPs whose binding discrimination relies
more on the sequence proxy should lose more when the whole RBP is held out.
Operationalization (verdict doc 2026-11-29 line 58): transfer drop vs E5 per-RBP
OOD drop. Transfer drop = diagonal - mean off-diagonal of the cross-RBP transfer
matrix (probe trained on RBP i, evaluated on others). OOD degradation = closed-set
per-RBP test AUROC (E1 fold0 BCE, neg1c, mean over cell lines) minus E5 holdout
AUROC-OOD (deep_knn, neg1c, mean over seeds). Secondary: binding neg1c->neg2 drop.
Descriptive linkage, n=12, no causal claim.
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PAL = {"blue": "#0F4D92", "teal": "#42949E", "red": "#B64342", "neutral": "#CFCECE", "ink": "#272727"}
plt.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
                     "font.size": 13, "axes.linewidth": 1.6,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "pdf.fonttype": 42, "svg.fonttype": "none"})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--report", required=True, help="p0_report.json run on the E5 holdout RBP set")
    ap.add_argument("--holdout", required=True, help="E5 holdout_per_rbp.tsv")
    ap.add_argument("--e1", required=True, help="E1 f0_modern_bce_s0/modern_results.tsv")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    rep = json.load(open(args.report))
    exps = rep["transfer_matrix"]["exps"]
    M = np.asarray(rep["transfer_matrix"]["auroc"])
    rbp_of = lambda e: e.rsplit("_", 1)[0]
    rows = []
    for i, e in enumerate(exps):
        off = np.delete(M[i], i)
        rows.append({"rbp": rbp_of(e), "experiment": e,
                     "transfer_diag": float(M[i, i]), "transfer_offdiag_mean": float(off.mean()),
                     "transfer_drop": float(M[i, i] - off.mean()),
                     "binding_neg1c": rep["binding"][e]["neg1c"], "binding_neg2": rep["binding"][e]["neg2"],
                     "binding_drop": rep["binding"][e]["neg1c"] - rep["binding"][e]["neg2"]})
    df = pd.DataFrame(rows).groupby("rbp", as_index=False).mean(numeric_only=True)

    h = pd.read_csv(args.holdout, sep="\t")
    h = h[(h.method == "deep_knn") & (h.track == "neg1c")]
    ood = h.groupby("holdout").auroc_ood.mean().rename("ood_auroc")
    e1 = pd.read_csv(args.e1, sep="\t")
    e1 = e1[(e1.split == "test") & (e1.track == "neg1c")]
    closed = e1.groupby("rbp").auroc.mean().rename("closed_auroc")
    df = df.set_index("rbp").join(ood).join(closed).dropna()
    df["ood_degradation"] = df.closed_auroc - df.ood_auroc
    if len(df) < 8:
        raise ValueError(f"only {len(df)} paired RBPs; need the probe report run on the E5 holdout set")

    res = {}
    for x in ("transfer_drop", "binding_drop"):
        rho, p = spearmanr(df[x], df.ood_degradation)
        res[x] = {"spearman_rho": float(rho), "p": float(p), "n": int(len(df))}
    df.round(6).to_csv(os.path.join(args.out, "p0_4_linkage.tsv"), sep="\t")
    json.dump(res, open(os.path.join(args.out, "p0_4_linkage.json"), "w"), indent=2)

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.4))
    for ax, x, color, label in ((axes[0], "transfer_drop", PAL["blue"], "Transfer drop (diag − off-diag)"),
                                (axes[1], "binding_drop", PAL["teal"], "Binding drop (neg1c → neg2)")):
        ax.scatter(df[x], df.ood_degradation, s=55, color=color, edgecolor="black", linewidth=0.8, zorder=3)
        for r, row in df.iterrows():
            ax.annotate(r, (row[x], row.ood_degradation), fontsize=8, xytext=(4, 3),
                        textcoords="offset points", color=PAL["ink"])
        rho, p = res[x]["spearman_rho"], res[x]["p"]
        ax.set_title(f"ρ = {rho:.3f} (p = {p:.3g}, n = {len(df)})", fontsize=12)
        ax.set_xlabel(label); ax.grid(color="#EEEEEE", lw=0.7); ax.set_axisbelow(True)
    axes[0].set_ylabel("Closed-set AUROC − holdout AUROC-OOD")
    fig.suptitle("P0-4 linkage: proxy reliance vs whole-RBP-OOD degradation (descriptive)", fontsize=14, y=1.02)
    fig.tight_layout(pad=2)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(os.path.join(args.out, f"Fig12_P0_4_linkage_20261129.{ext}"), dpi=300, bbox_inches="tight")
    print(json.dumps(res, indent=2))
    print("P0_4_LINKAGE_DONE", args.out)


if __name__ == "__main__":
    main()