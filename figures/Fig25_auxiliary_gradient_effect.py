"""Show the paired contribution of auxiliary task gradients in eCLIP and external assays."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pubstyle import PALETTE, apply_publication_style, finalize

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "E1_强基线/results/e1_multiresbind_cross_cell_20261204/auxiliary_gradient"


def main():
    tasks = (
        pd.read_csv(DATA / "pilot_per_rbp.tsv", sep="\t").query("unit=='windows'").sort_values("delta_ap50")
    )
    external = pd.read_csv(DATA / "pilot_external_summary.tsv", sep="\t").set_index("source")
    avg = pd.read_csv(DATA / "pilot_internal_summary.tsv", sep="\t").query("unit=='windows'").iloc[0]
    # Source tables use the sign of blocked minus original. Show the effect of allowing gradients.
    effect = -100 * tasks.delta_ap50.to_numpy()
    np.testing.assert_allclose(effect.mean(), -100 * avg.delta_ap50)
    apply_publication_style(font_size=9.5, axes_linewidth=0.7)
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.0, 2.70))
    fig.subplots_adjust(left=0.105, right=0.98, top=0.80, bottom=0.20, wspace=0.74)
    y = np.arange(len(tasks), 0, -1)
    a.scatter(effect, y, marker="o", s=19, color=PALETTE["blue_main"], zorder=3, linewidth=0)
    a.plot(-100 * np.array([avg.delta_ap50_hi, avg.delta_ap50_lo]), [0, 0], color=PALETTE["ink"], lw=1.3)
    a.scatter([-100 * avg.delta_ap50], [0], marker="D", s=28, color=PALETTE["ink"], zorder=3)
    a.set(
        yticks=[*y, 0],
        yticklabels=[*tasks.rbp, "Mean"],
        ylim=(-0.65, 9.65),
        xlim=(-3.0, 10.3),
        xticks=[-2, 0, 2, 4, 6, 8, 10],
        xlabel="Change in AP50 (percentage points)",
    )
    order = ["SSB_HepG2", "SSB_K562", "TROVE2_HepG2", "TROVE2_K562"]
    for key, pos in zip(order, [4, 3, 1.5, 0.5]):
        row = external.loc[key]
        value = -100 * row.delta_ap
        lo, hi = -100 * row.delta_ap_hi, -100 * row.delta_ap_lo
        b.plot([lo, hi], [pos, pos], color=PALETTE["teal"], lw=1.8)
        b.scatter([value], [pos], marker="s", s=27, color=PALETTE["teal"], zorder=3)
    b.set(
        yticks=[4, 3, 1.5, 0.5],
        yticklabels=[s.replace("_", "  /  ") for s in order],
        ylim=(-0.15, 4.7),
        xlim=(-12, 5),
        xticks=[-10, -5, 0, 5],
        xlabel="Change in AP (percentage points)",
    )
    for axis in (a, b):
        axis.axvline(0, color="#7D858B", lw=0.8, zorder=1)
        axis.tick_params(axis="y", length=0, pad=3, labelsize=7.5)
        axis.spines["left"].set_visible(False)
    fig.text(0.012, 0.985, "a", va="top", weight="bold", fontsize=12)
    fig.text(0.075, 0.985, "Cross-cell eCLIP, nine proteins", va="top", weight="bold", fontsize=9.6)
    fig.text(0.49, 0.985, "b", va="top", weight="bold", fontsize=12)
    fig.text(0.555, 0.985, "External assay / training cell", va="top", weight="bold", fontsize=9.6)
    finalize(fig, HERE / "Fig25_auxiliary_gradient_effect", formats=("pdf", "png"), dpi=380, pad=0.09)
    plt.close(fig)


if __name__ == "__main__":
    main()
