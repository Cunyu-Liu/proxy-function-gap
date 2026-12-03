"""Plot HeLa mitochondrial CLIP coverage and three-seed ranks at MT-TE."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter
import numpy as np
import pandas as pd

from pubstyle import PALETTE, apply_publication_style, finalize

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "E5_OOD/results/fastkd4_hela_20261204"


def main():
    counts = pd.read_csv(DATA / "coverage.tsv.gz", sep="\t")
    ranks = pd.read_csv(DATA / "locus_locus.tsv", sep="\t")
    tiles = pd.read_csv(DATA / "tiles.tsv.gz", sep="\t")
    target = tiles[tiles.mt_te & tiles.retained].squeeze()
    # Coordinates below are 1-based, inclusive, as in NCBI Gene 4556.
    a, b = 14674, 14742
    left, right = int(target.tile_start) + 1, int(target.tile_start) + 50
    window = counts[(counts.strand == "-") & counts.pos0.between(14599, 14799)]
    apply_publication_style(font_size=10, axes_linewidth=0.8)
    fig, (track, rank) = plt.subplots(1, 2, figsize=(8.35, 3.30), gridspec_kw={"width_ratios": [1.35, 1]})
    fig.subplots_adjust(left=0.105, right=0.985, bottom=0.24, top=0.83, wspace=0.62)
    track.axvspan(a - 0.5, b + 0.5, color="#F4E5B9", alpha=0.75, lw=0)
    for prefix, label, color in [
        ("FASTKD4", "Anti-FASTKD4", PALETTE["blue_main"]),
        ("HA", "Anti-HA", PALETTE["red_strong"]),
    ]:
        cols = [f"{prefix}_{i}" for i in (1, 2, 3)]
        norm = window[cols].div(counts[cols].sum()) * 1e6
        track.plot(window.pos0 + 1, norm.mean(axis=1), color=color, lw=1.7, label=label)
    track.set(
        xlim=(14600, 14800),
        xlabel="Mitochondrial position (bp)",
        ylabel="Coverage per million\nmitochondrial base counts",
    )
    track.set_ylim(bottom=0)
    track.set_xticks([14600, 14650, 14700, 14750, 14800])
    track.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    track.text(
        (a + b) / 2,
        1.02,
        "MT-TE",
        transform=track.get_xaxis_transform(),
        ha="center",
        va="bottom",
        fontsize=8,
    )
    track.plot(
        [left - 0.5, right + 0.5],
        [0.035, 0.035],
        lw=3,
        clip_on=False,
        transform=track.get_xaxis_transform(),
        color=PALETTE["teal"],
        solid_capstyle="butt",
    )
    track.tick_params(axis="x", pad=4)
    track.legend(loc="upper left", fontsize=7.8, handlelength=1.7)
    order = [(c, m) for c in ("HepG2", "K562") for m in ("rinalmo", "rnafm", "Multi-resBind")]
    names = {"rinalmo": "RiNALMo", "rnafm": "RNA-FM", "Multi-resBind": "Multi-resBind"}
    colors = [PALETTE["blue_main"], PALETTE["teal"], PALETTE["violet"]]
    ypos = np.array([6, 5, 4, 2.8, 1.8, 0.8])
    for (cell, model), y in zip(order, ypos):
        g = ranks[(ranks.source == cell) & (ranks.model == model)].set_index("seed").loc[[0, 1, 2]]
        assert (g.candidates == 11).all() and (g.signal_rank == 1).all()
        for seed, (symbol, offset) in enumerate(zip(("o", "s", "^"), (0.19, 0, -0.19))):
            rank.scatter(
                g.loc[seed, "rank"],
                y + offset,
                s=22,
                marker=symbol,
                color=colors[seed],
                label=f"Seed {seed}" if y == ypos[0] else None,
                zorder=3,
                linewidths=0,
            )
    rank.set_yticks(ypos, [c + "  " + names[m] for c, m in order], fontsize=8)
    rank.tick_params(axis="y", length=0)
    rank.set(xticks=[1, 3, 5, 7, 9, 11], xlim=(0.5, 11.5), ylim=(0.3, 6.5), xlabel="Rank among 11 candidates")
    rank.grid(axis="x", color="#E0E3E4", linewidth=0.6)
    rank.axhline(3.4, color="#CAD1D3", linewidth=0.7)
    rank.spines["left"].set_visible(False)
    rank.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.28),
        ncol=3,
        handletextpad=0.15,
        columnspacing=0.75,
        fontsize=7.8,
    )
    fig.text(0.035, 0.985, "a", va="top", fontsize=13, weight="bold")
    fig.text(0.10, 0.985, "HeLa HITS-CLIP, RNA minus strand", va="top", fontsize=10, weight="bold")
    fig.text(0.505, 0.985, "b", va="top", fontsize=13, weight="bold")
    fig.text(0.555, 0.985, "Position of the MT-TE tile", va="top", fontsize=10, weight="bold")
    finalize(fig, HERE / "Fig24_fastkd4_hela_mito", formats=("pdf", "png"), dpi=380, pad=0.09)
    plt.close(fig)


if __name__ == "__main__":
    main()
