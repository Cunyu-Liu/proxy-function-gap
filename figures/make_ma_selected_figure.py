#!/usr/bin/env python3
"""Fig14: selected M-A configuration test verdict with identity-shuffle control (S2 gate).
Data: figures/data_20261128/m_a_selected/verdict.tsv + verdict_perm.tsv (method_verdict outputs).
Solid bars = main eval; hatched bars = RBP-identity-shuffled eval (functional gain must vanish).
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "figures" / "data_20261128" / "m_a_selected"
OUT = ROOT / "figures"
PAL = {"blue_main": "#0F4D92", "teal": "#42949E", "red_strong": "#B64342",
       "green_3": "#8BCF8B", "neutral": "#CFCECE", "ink": "#272727"}
plt.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
                     "font.size": 15, "axes.linewidth": 2.0,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "pdf.fonttype": 42, "svg.fonttype": "none"})

main = pd.read_csv(DATA / "verdict.tsv", sep="\t")
perm = pd.read_csv(DATA / "verdict_perm.tsv", sep="\t")
tiers = ["head", "mid", "tail"]
tracks = sorted(main.track.unique())

fig, axes = plt.subplots(1, len(tracks), figsize=(6.4 * len(tracks), 4.8), sharey=True, squeeze=False)
x = np.arange(len(tiers))
lo, hi = -0.01, 0.01
for ax, track in zip(axes[0], tracks):
    m = main[main.track == track].set_index("tier")
    p = perm[perm.track == track].set_index("tier")
    for off, metric, color in ((-0.30, "auroc", PAL["blue_main"]), (-0.10, "auprc", PAL["teal"])):
        vals = [m.loc[t, f"d_{metric}_vs_bce"] for t in tiers]
        ax.bar(x + off, vals, 0.18, color=color, edgecolor="black", linewidth=1.0,
               label=f"Δ{metric.upper()}")
        for xi, v in zip(x + off, vals):
            ax.text(xi, v + (0.0015 if v >= 0 else -0.004), f"{v:+.3f}", ha="center", fontsize=9.5, color=PAL["ink"])
        lo, hi = min(lo, min(vals) - 0.006), max(hi, max(vals) + 0.006)
    for off, metric, color in ((0.10, "auroc", PAL["blue_main"]), (0.30, "auprc", PAL["teal"])):
        vals = [p.loc[t, f"d_{metric}_vs_bce"] for t in tiers]
        ax.bar(x + off, vals, 0.18, color=color, alpha=0.45, hatch="//", edgecolor="black", linewidth=1.0)
        lo, hi = min(lo, min(vals) - 0.006), max(hi, max(vals) + 0.006)
    ax.axhline(0, color=PAL["ink"], lw=1.4)
    ax.set_xticks(x); ax.set_xticklabels(tiers)
    ax.set_title(track, fontsize=14)
    ax.set_xlabel("frequency tier")
    ax.grid(axis="y", color="#EEEEEE", lw=0.8); ax.set_axisbelow(True)
axes[0][0].set_ylabel("Selected M-A − E1 frozen BCE (test, fold0)")
axes[0][0].set_ylim(lo, hi)
from matplotlib.patches import Patch
handles = [Patch(facecolor=PAL["blue_main"], edgecolor="black", label="ΔAUROC"),
           Patch(facecolor=PAL["teal"], edgecolor="black", label="ΔAUPRC"),
           Patch(facecolor=PAL["neutral"], edgecolor="black", hatch="//", label="identity-shuffled")]
axes[0][0].legend(handles=handles, fontsize=11, loc="lower left")
fig.suptitle("Selected M-A configuration: test verdict with RBP-identity-shuffle control", fontsize=15, y=1.02)
fig.tight_layout(pad=2)
for ext in ("png", "pdf", "svg"):
    fig.savefig(OUT / f"Fig14_M_A_selected_verdict_20261129.{ext}", dpi=300, bbox_inches="tight")
print("FIG14_MA_SELECTED_SAVED")