"""Protein-level differences from the matched Pysster-101 sequence baseline."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
import numpy as np
import pandas as pd

from pubstyle import PALETTE, apply_publication_style, finalize

here = Path(__file__).resolve().parent
data = pd.read_csv(here.parent / "E1_强基线/results/e1_tail_pysster101_20261204"
                   / "five_fold_three_seed/per_rbp.tsv", sep="\t").query("split != 'hek'")
proteins = sorted(data.rbp.unique())
apply_publication_style(font_size=11, axes_linewidth=.7)
colors = [PALETTE["blue_main"], PALETTE["teal"]]
models = [("rnafm", "RNA-FM", "o"), ("rinalmo", "RiNALMo", "s")]
fig, axes = plt.subplots(1, 4, figsize=(8.8, 4.5), sharex=True, sharey=True)
fig.subplots_adjust(left=.12, right=.98, top=.80, bottom=.16, wspace=.11)
panels = [("test","neg1c"), ("test","neg2"), ("cross","neg1c"), ("cross","neg2")]
for ax, (split, track) in zip(axes, panels):
    series = data.query("split == @split and track == @track")
    ax.axvline(0, color=PALETTE["gray"], lw=.85, ls="--", zorder=1)
    for i, (enc, _, marker) in enumerate(models):
        values = series[series.encoder == enc].set_index("rbp").loc[proteins].delta_ap * 100
        y = np.arange(len(proteins)) + (i-.5)*.22
        ax.scatter(values, y, s=26, marker=marker, color=colors[i], zorder=2)
        ax.scatter(values.mean(), len(proteins)+.3+(i-.5)*.22, s=36, marker=marker,
                   facecolor="white", edgecolor=colors[i], linewidth=1.5, zorder=3)
    ax.axhline(len(proteins)-.42, color=PALETTE["neutral"], lw=.7)
    ax.set_title("Transcript\nbackground" if track=="neg1c" else "Other RBP\nsites",
                 fontsize=9, fontweight="normal")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.xaxis.set_major_locator(MultipleLocator(2))
axes[0].set_yticks([*range(len(proteins)), len(proteins)+.3], [*proteins,"Mean"])
axes[0].invert_yaxis()
fig.text(.33,.94,"Within cell line",ha="center",weight="bold")
fig.text(.77,.94,"Across cell lines",ha="center",weight="bold")
fig.supxlabel("Frozen head AP minus Pysster-101 AP (percentage points)", fontsize=10, y=.078)
fig.legend([Line2D([],[],linestyle="none",marker=m,color=c,markersize=5)
            for (_,_,m),c in zip(models, colors)], [title for _,title,_ in models],
           loc="lower center", ncol=2, bbox_to_anchor=(.53,-.012), fontsize=9)
finalize(fig, here / "Fig22_tail_sequence_baseline", formats=("pdf","png"), dpi=320)
