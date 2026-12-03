"""Compare within-cell and cross-cell gains for identically paired proteins."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pubstyle import PALETTE, apply_publication_style, finalize

here = Path(__file__).resolve().parent
root = here.parent / "E1_强基线/results"
within = pd.read_csv(root / "e1_tail_same_library_20261204/per_rbp.tsv", sep="\t")
cross = pd.read_csv(root / "e1_tail_cross_cell_20261204/per_rbp.tsv", sep="\t").query("subset == 'all'")
paired = within.merge(cross, on=["encoder", "track", "rbp"], validate="one_to_one")
if len(paired) != 36:
    raise ValueError("Expected all nine proteins for both encoders and references")

apply_publication_style(font_size=11, axes_linewidth=.8)
fig, axes = plt.subplots(2, 2, figsize=(7.3, 5.3), sharex=True, sharey=True)
fig.subplots_adjust(left=.14, right=.97, top=.90, bottom=.15, hspace=.29, wspace=.20)
for row, (enc, label, color) in enumerate([
        ("rnafm", "RNA-FM", PALETTE["blue_main"]), ("rinalmo", "RiNALMo", PALETTE["teal"])]):
    for col, (track, title) in enumerate([("neg1c", "Transcript background"), ("neg2", "Other RBP sites")]):
        ax = axes[row, col]
        unit = paired.query("encoder == @enc and track == @track").set_index("rbp")
        x, y = 100 * unit.auprc_difference, 100 * unit.delta_ap
        ax.plot([0, 7], [0, 7], ls="--", lw=.9, color=PALETTE["gray"], zorder=1)
        ax.axhline(0, color=PALETTE["gray"], lw=.7)
        ax.scatter(x, y, color=color, s=33, zorder=3, alpha=.9, edgecolors="white", linewidths=.5)
        ax.scatter(x.mean(), y.mean(), marker="+", color="black", s=82, linewidths=1.2, zorder=4)
        for name in y[y <= 0].index:
            ax.annotate(name, (x[name], y[name]), xytext=(6, 3), textcoords="offset points", fontsize=8)
        ax.set_title(f"{label}  ·  {title}", loc="left", fontsize=10)
        ax.set_xlim(0, 7)
        ax.set_ylim(-1.6, max(7, np.ceil(100 * paired.delta_ap.max())))
        ax.set_xticks([0, 2, 4, 6])
        ax.set_yticks([0, 2, 4, 6])
fig.supxlabel("Same-cell AP gain (percentage points)", y=.035, fontsize=11)
fig.supylabel("Cross-cell AP gain (percentage points)", x=.025, fontsize=11)
finalize(fig, here / "Fig21_tail_cross_cell", formats=("pdf", "png"), dpi=320)
