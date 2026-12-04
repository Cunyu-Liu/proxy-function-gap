"""Compare the first-fold intervention with its held-out four-fold replication."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from pubstyle import PALETTE, apply_publication_style, finalize


HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "E1_强基线/results/e1_multiresbind_cross_cell_20261204/auxiliary_gradient"
STAGES = [
    ("pilot", "Fold 0, seed 0", "o", "#737D87", 0.16),
    ("confirmation", "Folds 1–4, three seeds", "s", PALETTE["blue_main"], -0.16),
]


def contrast(ax, y, row, metric, marker, color, filled):
    lo, hi = -100 * row[metric + "_hi"], -100 * row[metric + "_lo"]
    ax.plot([lo, hi], [y, y], lw=1.3, color=color)
    ax.scatter(
        -100 * row[metric],
        y,
        marker=marker,
        s=21,
        edgecolor=color,
        facecolor=color if filled else "white",
        linewidth=0.8,
        zorder=3,
    )


def main():
    apply_publication_style(10, 0.75)
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.4, 3.9))
    fig.subplots_adjust(left=0.12, right=0.985, bottom=0.17, top=0.77, wspace=0.67)
    external = ["SSB_HepG2", "SSB_K562", "TROVE2_HepG2", "TROVE2_K562"]
    stages = {}
    for stage, _, marker, color, offset in STAGES:
        r = pd.read_csv(DATA / f"{stage}_per_rbp.tsv", sep="\t").query("unit=='windows'").set_index("rbp")
        avg = pd.read_csv(DATA / f"{stage}_internal_summary.tsv", sep="\t").query("unit=='windows'").iloc[0]
        ext = pd.read_csv(DATA / f"{stage}_external_summary.tsv", sep="\t").set_index("source")
        np.testing.assert_allclose(r.delta_ap50.mean(), avg.delta_ap50)
        stages[stage] = r.delta_ap50
        order = sorted(r.index)
        filled = stage == "confirmation"
        a.scatter(
            -100 * r.loc[order, "delta_ap50"],
            np.arange(9, 0, -1) + offset,
            marker=marker,
            s=21,
            edgecolor=color,
            facecolor=color if filled else "white",
            linewidth=0.8,
            zorder=3,
        )
        contrast(a, -0.35 + offset, avg, "delta_ap50", marker, color, filled)
        for i, key in enumerate(external):
            contrast(b, (3 - i) * 1.15 + offset, ext.loc[key], "delta_ap", marker, color, filled)
    for i, rbp in enumerate(order):
        a.plot(
            [-100 * stages[stage].loc[rbp] for stage, *_ in STAGES],
            [9 - i + 0.16, 9 - i - 0.16],
            color=PALETTE["neutral"],
            lw=0.65,
            zorder=1,
        )
    a.set(
        yticks=[*range(9, 0, -1), -0.35],
        yticklabels=[*order, "Mean"],
        ylim=(-0.95, 9.65),
        xlabel="Change in AP50 (percentage points)",
    )
    b.set(
        yticks=np.arange(3, -1, -1) * 1.15,
        yticklabels=[v.replace("_", " / ") for v in external],
        ylim=(-0.65, 4.1),
        xlabel="Change in AP (percentage points)",
    )
    for ax, title in [(a, "a   Cross-cell eCLIP"), (b, "b   External protein / training cell")]:
        ax.axvline(0, color=PALETTE["gray"], ls="--", lw=0.7, zorder=0)
        ax.tick_params(axis="y", length=0, labelsize=8)
        ax.set_title(title, loc="left", fontsize=11, pad=8)
    fig.legend(
        handles=[
            Line2D(
                [],
                [],
                ls="",
                marker=m,
                color=c,
                label=l,
                markerfacecolor=c if s == "confirmation" else "white",
            )
            for s, l, m, c, _ in STAGES
        ],
        ncol=2,
        loc="upper center",
        bbox_to_anchor=(0.54, 0.99),
        fontsize=9,
    )
    finalize(fig, HERE / "Fig29_auxiliary_gradient_confirmation", dpi=400)
    plt.close(fig)


if __name__ == "__main__":
    main()
