#!/usr/bin/env python3
"""Fig15: cross-backbone tail BCE-minus-kNN effects with 95% CIs (RNA-FM vs RiNALMo).
Data: figures/data_20261128/paired_bootstrap.tsv + rinalmo_paired_bootstrap.tsv (slice==tail).
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "figures" / "data_20261128"
OUT = ROOT / "figures"
PAL = {"blue": "#0F4D92", "teal": "#42949E", "ink": "#272727"}
plt.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
                     "font.size": 14, "axes.linewidth": 1.6,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "pdf.fonttype": 42, "svg.fonttype": "none"})

rf = pd.read_csv(DATA / "paired_bootstrap.tsv", sep="\t")
rn = pd.read_csv(DATA / "rinalmo_paired_bootstrap.tsv", sep="\t")
rf = rf[rf.slice == "tail"].set_index(["track", "metric"])
rn = rn[rn.slice == "tail"].set_index(["track", "metric"])
groups = [("neg1c", "auroc"), ("neg1c", "auprc"), ("neg2", "auroc"), ("neg2", "auprc")]
labels = ["neg1c\nAUROC", "neg1c\nAUPRC", "neg2\nAUROC", "neg2\nAUPRC"]

x = np.arange(len(groups))
fig, ax = plt.subplots(figsize=(9.5, 4.8))
for off, df, color, name in ((-0.19, rf, PAL["blue"], "RNA-FM 640-D"),
                             (0.19, rn, PAL["teal"], "RiNALMo 1280-D")):
    vals = [df.loc[g, "observed_delta"] for g in groups]
    lo = [df.loc[g, "observed_delta"] - df.loc[g, "ci_low"] for g in groups]
    hi = [df.loc[g, "ci_high"] - df.loc[g, "observed_delta"] for g in groups]
    ax.bar(x + off, vals, 0.36, color=color, edgecolor="black", linewidth=1.0, label=name,
           yerr=[lo, hi], capsize=4, error_kw={"linewidth": 1.2})
    for xi, v in zip(x + off, vals):
        ax.text(xi, v + 0.0022, f"{v:.3f}", ha="center", fontsize=10.5, color=PAL["ink"])
ax.axhline(0, color=PAL["ink"], lw=1.2)
ax.set_xticks(x); ax.set_xticklabels(labels)
ax.set_ylabel("Tail BCE − cluster-deduplicated kNN (test)")
ax.set_ylim(0, 0.055)
ax.legend(fontsize=12, loc="upper right")
ax.grid(axis="y", color="#EEEEEE", lw=0.7); ax.set_axisbelow(True)
ax.set_title("Cross-backbone replication: tail advantage persists, smaller for RiNALMo", fontsize=14, pad=10)
fig.tight_layout(pad=2)
for ext in ("png", "pdf", "svg"):
    fig.savefig(OUT / f"Fig15_cross_backbone_tail_20261130.{ext}", dpi=300, bbox_inches="tight")
print("FIG15_CROSS_BACKBONE_SAVED")