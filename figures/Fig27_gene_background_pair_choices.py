"""Compare cross-cell eCLIP gene weighting with forced choice on actual independent-assay pairs."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from pubstyle import PALETTE, apply_publication_style, finalize

HERE = Path(__file__).resolve().parent
INTERNAL = HERE.parent / "E1_强基线/results/e1_multiresbind_cross_cell_20261204/gene_background"
EXTERNAL = HERE.parent / "E5_OOD/results/external_multiresbind_20261204/pair_choices"
STYLES = [("rnafm", "RNA-FM", "o", PALETTE["blue_main"]), ("rinalmo", "RiNALMo", "s", PALETTE["violet"])]


def point(ax, x, y, lo, hi, marker, color):
    ax.plot([lo, hi], [y, y], color=color, lw=1.4, solid_capstyle="round", zorder=3)
    ax.scatter(x, y, s=35, marker=marker, color=color, edgecolor="white", linewidth=0.6, zorder=4)


def main():
    summary = pd.read_csv(INTERNAL / "summary.tsv", sep="\t").set_index(["encoder", "comparison"])
    proteins = pd.read_csv(INTERNAL / "per_rbp.tsv", sep="\t")
    assay = pd.read_csv(EXTERNAL / "summary.tsv", sep="\t").set_index(["encoder", "source"])
    apply_publication_style(font_size=10, axes_linewidth=0.75)
    fig, (left, right) = plt.subplots(1, 2, figsize=(8.2, 3.45))
    fig.subplots_adjust(left=0.14, right=0.98, top=0.77, bottom=0.25, wspace=0.64)
    encoders = []
    for j, (enc, label, marker, color) in enumerate(STYLES):
        encoders.append(
            Line2D([], [], linestyle="none", marker=marker, color=color, markersize=5, label=label)
        )
        offset = [0.15, -0.15][j]
        for i, comparison in enumerate(["full_delta", "support_delta", "matched_delta"]):
            r = summary.loc[enc, comparison]
            y = 2 - i + offset
            cloud = -100 * proteins.loc[proteins.encoder == enc, comparison].to_numpy()
            left.scatter(
                cloud,
                np.full(len(cloud), y),
                s=11,
                marker=marker,
                facecolors="none",
                edgecolors=color,
                linewidths=0.55,
                alpha=0.63,
                zorder=2,
            )
            point(left, -100 * r.delta, y, -100 * r.hi, -100 * r.lo, marker, color)
        for i, source in enumerate(["SSB_HepG2", "SSB_K562", "TROVE2_HepG2", "TROVE2_K562"]):
            r = assay.loc[enc, source]
            point(
                right,
                100 * r.head_minus_multi,
                3 - i + offset,
                100 * r.head_minus_multi_lo,
                100 * r.head_minus_multi_hi,
                marker,
                color,
            )
    left.set_yticks([2, 1, 0], ["Original rows", "Shared genes", "Gene-matched"])
    left.set_ylim(-0.48, 2.48)
    left.set_xlabel("Head − Multi-resBind\nstandardized AP difference (points)")
    right.set_yticks([3, 2, 1, 0], ["SSB · HepG2", "SSB · K562", "TROVE2 · HepG2", "TROVE2 · K562"])
    right.axhline(1.5, color=PALETTE["grid"], lw=0.7)
    right.set_ylim(-0.50, 3.50)
    right.set_xlabel("Head − Multi-resBind\ncorrect choices (percentage points)")
    for ax, title, letter in [(left, "Cross-cell eCLIP", "a"), (right, "Independent assays", "b")]:
        ax.axvline(0, color=PALETTE["gray"], ls="--", lw=0.75, zorder=1)
        ax.set_title(title, loc="left", fontsize=12, pad=10)
        ax.text(-0.08, 1.095, letter, weight="bold", fontsize=13, ha="right", transform=ax.transAxes)
        ax.tick_params(axis="y", length=0)
        ax.grid(False)
    fig.legend(
        handles=encoders,
        ncol=2,
        loc="upper center",
        bbox_to_anchor=(0.55, 1.005),
        frameon=False,
        handletextpad=0.3,
        columnspacing=1.4,
    )
    finalize(fig, HERE / "Fig27_gene_background_pair_choices", dpi=400)
    plt.close(fig)


if __name__ == "__main__":
    main()
