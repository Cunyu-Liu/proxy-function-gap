#!/usr/bin/env python3
"""Fig10: M-A fold0 verdict (method - E1 frozen BCE, same fold0 seed0 test).
Data: figures/data_20261128/m_a_f0_{neg1c,neg2}_test.tsv + e1_cv_by_fold.tsv (split==test).
House style: scientific-figure-making (semantic palette, compact 15pt, spine 2, in-place values).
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
PAL = {"blue_main": "#0F4D92", "blue_secondary": "#3775BA", "teal": "#42949E",
       "green_3": "#8BCF8B", "red_strong": "#B64342", "neutral": "#CFCECE", "ink": "#272727"}
plt.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
                     "font.size": 15, "axes.linewidth": 2.0,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "pdf.fonttype": 42, "svg.fonttype": "none"})

e1 = pd.read_csv(DATA / "e1_cv_by_fold.tsv", sep="\t")
e1 = e1[(e1.fold == 0) & (e1.split == "test")]
tiers = ["head", "mid", "tail"]
deltas = {}
for track in ("neg1c", "neg2"):
    ma = pd.read_csv(DATA / f"m_a_f0_{track}_test.tsv", sep="\t").groupby("tier")[["auroc", "auprc"]].mean()
    ref = e1[e1.track == track].set_index("tier")
    deltas[track] = {m: [ma.loc[t, m.lower()] - ref.loc[t, f"{m.lower()}_modern"] for t in tiers]
                     for m in ("AUROC", "AUPRC")}
    print(track, {m: [round(v, 5) for v in vs] for m, vs in deltas[track].items()})

fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.6), sharey=True)
x = np.arange(len(tiers))
for ax, track, verdict in zip(axes, ("neg1c", "neg2"),
                              ("neg1c: tail gain, head cost", "neg2: loss at every tier")):
    for off, m, color in ((-0.19, "AUROC", PAL["blue_main"]), (0.19, "AUPRC", PAL["teal"])):
        vals = deltas[track][m]
        ax.bar(x + off, vals, 0.36, color=color, edgecolor="black", linewidth=1.2, label=f"Δ{m}")
        for xi, v in zip(x + off, vals):
            ax.text(xi, v + (0.0025 if v >= 0 else -0.0065), f"{v:+.3f}", ha="center",
                    fontsize=11, color=PAL["ink"])
    ax.axhline(0, color=PAL["ink"], lw=1.4)
    ax.axhspan(0, 0.025, color=PAL["green_3"], alpha=0.18, zorder=0)
    ax.axhspan(-0.075, 0, color=PAL["red_strong"], alpha=0.10, zorder=0)
    ax.set_xticks(x); ax.set_xticklabels(tiers)
    ax.set_title(verdict, fontsize=14)
    ax.set_xlabel("frequency tier")
    ax.grid(axis="y", color="#EEEEEE", lw=0.8); ax.set_axisbelow(True)
axes[0].set_ylabel("M-A − E1 frozen BCE (test, fold0)")
axes[0].legend(fontsize=12, loc="lower left")
axes[0].set_ylim(-0.075, 0.025)
fig.suptitle("Shared proxy + low-rank functional residual is mechanism-consistent, not a clear win",
             fontsize=15.5, y=1.02)
fig.tight_layout(pad=2)
for ext in ("png", "pdf", "svg"):
    fig.savefig(OUT / f"Fig10_M_A_fold0_verdict_20261129.{ext}", dpi=300, bbox_inches="tight")
print("FIG10_MA_SAVED")