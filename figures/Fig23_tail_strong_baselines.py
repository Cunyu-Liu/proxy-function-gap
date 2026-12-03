"""Plot paired head AP50 differences from long-context and multi-task comparators."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from pubstyle import PALETTE, apply_publication_style, finalize


ROOT = Path(__file__).resolve().parent
STUDIES = ROOT.parent / "E1_强基线/results"
ENCODERS = (("rnafm", "RNA-FM", "o", "blue_main"), ("rinalmo", "RiNALMo", "s", "teal"))


def panel_data(directory, prefix, encoder, comparator):
    per = pd.read_csv(directory / f"{prefix}_per_rbp.tsv", sep="\t")
    summary = pd.read_csv(directory / f"{prefix}_summary.tsv", sep="\t")
    tasks = pd.read_csv(directory / f"{prefix}_tasks.tsv", sep="\t")
    if comparator == "Pysster-400":

        def selected(t):
            return t[(t.length == 400) & (t.encoder == encoder)]

        n = selected(tasks).drop_duplicates(["source", "fold"]).test.sum()
        sign = 1
    else:

        def selected(t):
            return t[t.baseline == "head_" + encoder]

        n = selected(tasks).drop_duplicates(["source", "fold"]).windows.sum()
        sign = -1
    values = selected(per).set_index("rbp").delta_ap50 * 100 * sign
    row = selected(summary).iloc[0]
    mean = row.delta_ap50 * 100 * sign
    np.testing.assert_allclose(values.mean(), mean)
    endpoints = np.sort([row.delta_ap50_lo * 100 * sign, row.delta_ap50_hi * 100 * sign])
    return values.sort_index(), mean, endpoints, n


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phase", choices=("first-fold", "context-full", "full"), default="first-fold")
    phase = parser.parse_args().phase
    context_phase = "first-fold" if phase == "first-fold" else "full"
    multi_phase = "full" if phase == "full" else "pilot"
    studies = [
        ("Pysster-400", STUDIES / "e1_tail_context_heads_20261204", context_phase),
        ("Multi-resBind", STUDIES / "e1_multiresbind_cross_cell_20261204", multi_phase),
    ]
    apply_publication_style(font_size=11, axes_linewidth=0.7)
    fig, axes = plt.subplots(1, 2, figsize=(8, 4.65), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.15, right=0.985, top=0.79, bottom=0.19, wspace=0.16)
    proteins = None
    for i, (ax, (title, folder, prefix)) in enumerate(zip(axes, studies)):
        for j, (encoder, _, marker, color) in enumerate(ENCODERS):
            values, avg, ends, n = panel_data(folder, prefix, encoder, title)
            if proteins is None:
                proteins = values.index
            pd.testing.assert_index_equal(values.index, proteins)
            dy = (j - 0.5) * 0.31
            ax.scatter(
                values, np.arange(len(values)) + dy, s=27, marker=marker, color=PALETTE[color], zorder=3
            )
            mean_y = len(values) + 0.32 + dy
            ax.hlines(mean_y, *ends, color=PALETTE[color], lw=1.3, zorder=2)
            ax.scatter(
                avg,
                mean_y,
                s=36,
                marker=marker,
                facecolor="white",
                edgecolor=PALETTE[color],
                linewidth=1.4,
                zorder=3,
            )
        ax.axvline(0, color=PALETTE["gray"], lw=0.9, ls="--", zorder=1)
        ax.axhline(len(proteins) - 0.40, color=PALETTE["neutral"], lw=0.7)
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.set_title(f"{'AB'[i]}   {title}", loc="left", fontsize=12, pad=17)
        ax.text(
            0,
            1.013,
            f"{n:,} held-out windows",
            transform=ax.transAxes,
            fontsize=9,
            va="bottom",
            color=PALETTE["gray"],
        )
    axes[0].set_yticks([*range(len(proteins)), len(proteins) + 0.32], [*proteins, "Mean (95% CI)"])
    axes[0].invert_yaxis()
    low, high = axes[0].get_xlim()
    axes[0].set_xticks(np.arange(5 * np.floor(low / 5), 5 * np.ceil(high / 5) + 1, 5))
    fig.suptitle(
        "Cross-cell transfer on nine low-coverage RNA-binding proteins",
        x=0.15,
        y=0.975,
        ha="left",
        fontsize=13,
        weight="bold",
    )
    fig.text(
        0.15,
        0.90,
        {
            "first-fold": "Fold 0, seed 0 · both transfer directions",
            "context-full": "A: five folds, three seeds     B: fold 0, seed 0     Both: two transfer directions",
            "full": "Five held-out folds · three seeds · both transfer directions",
        }[phase],
        fontsize=10,
    )
    fig.supxlabel("Frozen head AP50 minus comparator AP50 (percentage points)", y=0.092, fontsize=10)
    handles = [
        Line2D([], [], linestyle="none", marker=m, color=PALETTE[c], markersize=5)
        for _, _, m, c in ENCODERS
    ]
    fig.legend(
        handles,
        [item[1] for item in ENCODERS],
        ncol=2,
        loc="lower center",
        bbox_to_anchor=(0.55, -0.02),
        fontsize=9,
    )
    finalize(fig, ROOT / f"Fig23_tail_strong_baselines_{phase}", formats=("pdf", "png"), dpi=320)
    plt.close(fig)


if __name__ == "__main__":
    main()
