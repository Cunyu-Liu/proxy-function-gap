import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm

PALETTE = {
    "blue_main": "#0F4D92",
    "teal": "#42949E",
    "red_strong": "#B64342",
    "neutral": "#CFCECE",
}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--paired", type=Path, required=True)
    parser.add_argument("--effects", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    paired = pd.read_csv(args.paired, sep="\t")
    effects = pd.read_csv(args.effects, sep="\t").set_index("effect")
    proteins = sorted(paired.rbp.unique())
    tracks = ["neg1c", "neg2"]
    heat = paired.groupby(["rbp", "track"])["lora_vs_matched_d_auprc"].mean().unstack().loc[proteins, tracks] * 100
    protein_means = paired.groupby("rbp")[["lora_vs_matched_d_auprc", "lora_vs_matched_d_auroc"]].mean().loc[proteins] * 100

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 11,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 1.2,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
        }
    )
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.6), gridspec_kw={"width_ratios": [0.9, 1.25]})
    norm = TwoSlopeNorm(vmin=float(heat.min().min()), vcenter=0.0, vmax=float(heat.max().max()))
    image = axes[0].imshow(heat.to_numpy(), cmap="RdBu_r", norm=norm, aspect="auto")
    axes[0].set_xticks(range(len(tracks)), ["Transcript background", "Other-RBP sites"])
    axes[0].set_yticks(range(len(proteins)), proteins)
    axes[0].set_title("A  Task-level LoRA − matched frozen", loc="left", fontweight="bold")
    for i in range(len(proteins)):
        for j in range(len(tracks)):
            value = heat.iloc[i, j]
            color = "white" if abs(value) > 0.55 * max(abs(norm.vmin), abs(norm.vmax)) else "black"
            axes[0].text(j, i, f"{value:+.1f}", ha="center", va="center", color=color, fontsize=10)
    cbar = fig.colorbar(image, ax=axes[0], fraction=0.046, pad=0.04)
    cbar.set_label("AUPRC difference (percentage points)")

    y = np.arange(len(proteins) + 1)
    offset = 0.16
    for metric, color, label, xpos in [
        ("lora_vs_matched_d_auprc", PALETTE["blue_main"], "AUPRC", -offset),
        ("lora_vs_matched_d_auroc", PALETTE["teal"], "AUROC", offset),
    ]:
        values = protein_means[metric].to_numpy()
        axes[1].scatter(values, y[:-1] + xpos, s=38, color=color, label=label, zorder=3)
        row = effects.loc[metric]
        axes[1].errorbar(
            row["mean"] * 100,
            y[-1] + xpos,
            xerr=np.array([[row["mean"] * 100 - row["lo_95"] * 100], [row["hi_95"] * 100 - row["mean"] * 100]]),
            fmt="o",
            color=color,
            capsize=4,
            markersize=7,
            linewidth=2,
            zorder=4,
        )
    axes[1].axvline(0, color="black", linewidth=0.9, linestyle="--")
    axes[1].set_yticks(y, proteins + ["Protein mean"])
    axes[1].invert_yaxis()
    axes[1].set_xlabel("LoRA − matched frozen (percentage points)")
    axes[1].set_title("B  Protein means and bootstrap intervals", loc="left", fontweight="bold")
    axes[1].grid(axis="x", color="#E6E6E6", linewidth=0.6)
    axes[1].set_axisbelow(True)
    axes[1].legend(frameon=False, loc="lower right")

    fig.tight_layout()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    for suffix in ("pdf", "png", "svg"):
        fig.savefig(args.out.with_suffix("." + suffix), dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
