#!/usr/bin/env python3
"""Fig13: M-A rank/shrinkage validation selection landscape (fold0 seed0 neg1c).
Heatmap of val tail AUPRC over rank x shrinkage; E1 frozen BCE reference marked;
best cell outlined. Input: figures/data_20261128/m_a_select_vals.tsv (tag,val_tail_auprc).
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
                     "font.size": 14, "axes.linewidth": 1.6,
                     "legend.frameon": False, "pdf.fonttype": 42, "svg.fonttype": "none"})

E1_VAL = 0.85317  # E1 frozen BCE fold0 neg1c tail val AUPRC (accepted)
df = pd.read_csv(DATA / "m_a_select_vals.tsv", sep="\t")
ranks = [4, 8, 16]
shrinks = [0.1, 1.0, 10.0]
grid = np.full((3, 3), np.nan)
for _, r in df.iterrows():
    parts = r.tag.split("_")
    rank = int(parts[2][1:])
    sh = float(parts[3][2:])
    grid[ranks.index(rank), shrinks.index(sh)] = r.val_tail_auprc

fig, ax = plt.subplots(figsize=(7.2, 5.4))
im = ax.imshow(grid, cmap="Blues", vmin=np.nanmin(grid) - 0.002, vmax=np.nanmax(grid) + 0.001, aspect="auto")
for i in range(3):
    for j in range(3):
        if np.isnan(grid[i, j]):
            ax.text(j, i, "pending", ha="center", va="center", fontsize=11, color=PAL["neutral"])
            continue
        delta = grid[i, j] - E1_VAL
        color = "white" if grid[i, j] > np.nanmax(grid) - 0.003 else PAL["ink"]
        ax.text(j, i - 0.12, f"{grid[i, j]:.5f}", ha="center", va="center", fontsize=13, color=color, fontweight="bold")
        ax.text(j, i + 0.22, f"{delta:+.4f} vs E1", ha="center", va="center", fontsize=10, color=color)
best = np.unravel_index(np.nanargmax(grid), grid.shape)
ax.add_patch(plt.Rectangle((best[1] - 0.5, best[0] - 0.5), 1, 1, fill=False, edgecolor=PAL["red"], linewidth=3))
ax.set_xticks(range(3)); ax.set_xticklabels([f"shrink {s}" for s in shrinks])
ax.set_yticks(range(3)); ax.set_yticklabels([f"rank {r}" for r in ranks])
ax.set_xlabel("Shrinkage (functional-residual penalty)")
ax.set_ylabel("Low-rank residual rank")
cb = fig.colorbar(im, ax=ax, shrink=0.85)
cb.set_label("Validation tail AUPRC (neg1c, fold0)")
ax.set_title(f"M-A validation selection (E1 reference {E1_VAL:.5f}; red = best)", fontsize=14, pad=12)
fig.tight_layout(pad=2)
for ext in ("png", "pdf", "svg"):
    fig.savefig(OUT / f"Fig13_M_A_selection_landscape_20261129.{ext}", dpi=300, bbox_inches="tight")
print("FIG13_MA_SELECTION_SAVED best=", ranks[best[0]], shrinks[best[1]], grid[best])