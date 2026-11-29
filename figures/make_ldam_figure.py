#!/usr/bin/env python3
"""Fig11: LDAM frequency-margin intervention is near-baseline (m0.5/m1.0/m2.0, fold0 seed0, full verdict).
Tail test deltas vs E1 frozen BCE fold0; negligible effects across margins -> mechanism-consistent boundary.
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
PAL = {"blue": "#0F4D92", "teal": "#42949E", "red": "#B64342", "neutral": "#CFCECE", "ink": "#272727"}
plt.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
                     "font.size": 15, "axes.linewidth": 2.0,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "pdf.fonttype": 42, "svg.fonttype": "none"})

rows = []
for m, tag in (("0.5", "m_ldam_m05"), ("1.0", "m_ldam_m10"), ("2.0", "m_ldam_m20")):
    v = pd.read_csv(DATA / tag / "verdict.tsv", sep="\t")
    t = v[v.tier == "tail"]
    for _, r in t.iterrows():
        rows.append({"margin": m, "track": r.track, "dAUROC": r.d_auroc_vs_bce, "dAUPRC": r.d_auprc_vs_bce})
df = pd.DataFrame(rows)
print(df.round(5).to_string(index=False))

fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.6), sharey=True)
x = np.arange(3)  # three margins
for ax, track in zip(axes, ("neg1c", "neg2")):
    sub = df[df.track == track]
    for off, metric, color in ((-0.19, "dAUROC", PAL["blue"]), (0.19, "dAUPRC", PAL["teal"])):
        vals = sub[metric].to_numpy()
        ax.bar(x + off, vals, 0.36, color=color, edgecolor="black", linewidth=1.2, label=f"Δ{metric[1:]}")
        for xi, v in zip(x + off, vals):
            ax.text(xi, v + (0.0004 if v >= 0 else -0.0009), f"{v:+.4f}", ha="center", fontsize=10, color=PAL["ink"])
    ax.axhline(0, color=PAL["ink"], lw=1.4)
    ax.axhspan(-0.005, 0.005, color=PAL["neutral"], alpha=0.35, zorder=0)
    ax.set_xticks(x); ax.set_xticklabels([f"margin {m}" for m in sub.margin])
    ax.set_title(f"{track} (tail)", fontsize=14)
    ax.set_xlabel("LDAM max-margin")
    ax.grid(axis="y", color="#EEEEEE", lw=0.8); ax.set_axisbelow(True)
axes[0].set_ylabel("LDAM − E1 frozen BCE (test, fold0)")
axes[0].legend(fontsize=12, loc="upper left")
axes[0].set_ylim(-0.006, 0.006)
fig.suptitle("Frequency-margin intervention is near-baseline on proxy-dominated frozen representations",
             fontsize=15, y=1.02)
fig.tight_layout(pad=2)
for ext in ("png", "pdf", "svg"):
    fig.savefig(OUT / f"Fig11_LDAM_near_baseline_20261129.{ext}", dpi=300, bbox_inches="tight")
print("FIG11_LDAM_SAVED")