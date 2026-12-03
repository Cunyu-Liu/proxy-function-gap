"""Plot per-protein held-out AUROC changes after the training-positive projection."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from pubstyle import PALETTE, apply_publication_style, finalize


def main():
    here = Path(__file__).resolve().parent
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=here / "data_20261128/p0_residual_v2")
    p.add_argument("--out", type=Path, default=here)
    args = p.parse_args()
    report = json.loads((args.data / "paired_verification.json").read_text())
    if report["status"] != "passed" or report["metric_values_replayed"] != 192:
        raise ValueError("The paired replay is incomplete")
    tables = [pd.read_csv(args.data / enc / "residual_probe.tsv", sep="\t").set_index("rbp")
              for enc in ("rnafm", "rinalmo")]
    names = sorted(tables[0].index, key=lambda n: (tables[0].at[n, "tier"] == "head", n))
    apply_publication_style(font_size=11, axes_linewidth=.8)
    fig, axes = plt.subplots(1, 2, figsize=(8.3, 4.8), sharex=True, sharey=True)
    fig.subplots_adjust(left=.14, right=.98, top=.83, bottom=.16, wspace=.12)
    styles = [("RNA-FM", PALETTE["blue_main"], "o", -.12), ("RiNALMo", PALETTE["teal"], "D", .12)]
    for ax, (track, title) in zip(axes, [("neg1c", "Transcript background"), ("neg2", "Other RBP sites")]):
        ax.set_title(title, loc="left", pad=8, fontsize=12)
        ax.axvline(0, color=PALETTE["gray"], lw=1, ls="--")
        ax.axhline(5.5, color=PALETTE["grid"], lw=1)
        ax.grid(axis="x", color=PALETTE["grid"], lw=.7)
        ax.set_axisbelow(True)
        for table, (_, color, marker, offset) in zip(tables, styles):
            vals = table.loc[names, f"orig_{track}"] - table.loc[names, f"resid_{track}"]
            ax.scatter(100 * vals, np.arange(len(names)) + offset, s=30, marker=marker, color=color)
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
    axes[0].set_yticks(range(len(names)), names)
    axes[0].set_ylim(len(names)-.4, -.6)
    fig.supxlabel("AUROC difference, original minus residual features (percentage points)", y=.02, fontsize=11)
    fig.legend([Line2D([], [], ls="", marker=m, color=c, markersize=6) for _, c, m, _ in styles],
               [l for l, *_ in styles], loc="upper center", ncol=2, bbox_to_anchor=(.55, 1.0))
    finalize(fig, args.out / "Fig20_composition_holdout", formats=("pdf", "png"), dpi=320)


if __name__ == "__main__":
    main()
