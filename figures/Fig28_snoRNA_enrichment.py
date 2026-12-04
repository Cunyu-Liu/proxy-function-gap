"""Rank association between held-out RNA scores and four independent snoRNA measurements."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd

from pubstyle import PALETTE, apply_publication_style, finalize


HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "E5_OOD/results"
COMMON = DATA / "snorna_common_scores_20261204"
MODELS = [
    ("rnafm", "RNA-FM head", "o", PALETTE["blue_main"]),
    ("rinalmo", "RiNALMo head", "s", PALETTE["violet"]),
    ("Multi-resBind", "Multi-resBind", "^", PALETTE["teal"]),
]


def main():
    assays = [
        ("LARP7 · HEK293 native RIP", COMMON / "LARP7_RIP/center"),
        ("LARP7 · HepG2 chimeric eCLIP", COMMON / "LARP7_chimeric/center"),
        ("WDR43 · K562 chimeric eCLIP", COMMON / "WDR43_chimeric/center"),
        ("UTP18 · K562 chimeric eCLIP", COMMON / "UTP18_chimeric/center"),
    ]
    apply_publication_style(10, 0.7)
    fig, axes = plt.subplots(2, 2, figsize=(8.4, 4.1), sharex=True)
    fig.subplots_adjust(left=0.13, right=0.98, top=0.80, bottom=0.14, hspace=0.7, wspace=0.32)
    for ax, (title, folder) in zip(axes.flat, assays):
        table = pd.read_csv(folder / "family_intervals.tsv", sep="\t").set_index(["cell", "measure"])
        ax.set_title(title, loc="left", fontsize=10, pad=6)
        ax.text(
            1,
            0.99,
            f"n = {table.rnas.iloc[0]}",
            ha="right",
            va="top",
            transform=ax.transAxes,
            size=8,
            color=PALETTE["gray"],
        )
        ax.axvline(0, ls="--", color=PALETTE["gray"], lw=0.8)
        for i, cell in enumerate(["HepG2", "K562"]):
            for k, (model, _, marker, color) in enumerate(MODELS):
                row = table.loc[(cell, model)]
                y = 1 - i + (1 - k) * 0.19
                ax.plot([row.lo, row.hi], [y, y], color=color, lw=1.4)
                ax.scatter(
                    row.rho, y, marker=marker, color=color, s=29, linewidth=0.6, edgecolor="white", zorder=3
                )
        ax.set(
            xlim=(-0.4, 0.57),
            ylim=(-0.44, 1.47),
            yticks=[0, 1],
            yticklabels=["K562", "HepG2"],
            xticks=[-0.4, -0.2, 0, 0.2, 0.4],
        )
        ax.tick_params(axis="y", length=0)
    fig.legend(
        handles=[Line2D([], [], ls="", marker=m, color=c, label=l) for _, l, m, c in MODELS],
        ncol=3,
        loc="upper center",
        bbox_to_anchor=(0.55, 1.01),
        fontsize=9,
        handletextpad=0.4,
    )
    fig.supylabel("Training cell", x=0.012, y=0.47, fontsize=10)
    fig.supxlabel("Within-fold Spearman correlation with IP/input enrichment", fontsize=10, y=0.005)
    finalize(fig, HERE / "Fig28_snoRNA_enrichment", dpi=400)
    plt.close(fig)


if __name__ == "__main__":
    main()
