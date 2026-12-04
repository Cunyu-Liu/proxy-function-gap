import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PALETTE = {
    "blue_main": "#0F4D92",
    "blue_secondary": "#3775BA",
    "green_3": "#8BCF8B",
    "red_strong": "#B64342",
    "teal": "#42949E",
    "violet": "#9A4D8E",
    "neutral": "#CFCECE",
}


def load_rows(paths):
    frames = []
    for path in paths:
        if path.exists():
            frames.append(pd.read_csv(path, sep="\t"))
    if not frames:
        raise FileNotFoundError("No SPIDR summary tables found")
    return pd.concat(frames, ignore_index=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--data", nargs="+", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    rows = load_rows([Path(value) for value in args.data])
    rows = rows[(rows.fold == "all") & (rows.scope == "covered")].copy()
    proteins = ["DDX52", "LARP7", "SSB"]
    series = [
        ("multiresbind_HepG2", "Multi-resBind HepG2", PALETTE["neutral"]),
        ("multiresbind_K562", "Multi-resBind K562", PALETTE["red_strong"]),
        ("rnafm_HepG2_neg1c", "RNA-FM HepG2", PALETTE["blue_main"]),
        ("rnafm_K562_neg1c", "RNA-FM K562", PALETTE["blue_secondary"]),
    ]
    for model, label, color in [
        ("rinalmo_HepG2_neg1c", "RiNALMo HepG2", PALETTE["teal"]),
        ("rinalmo_K562_neg1c", "RiNALMo K562", PALETTE["green_3"]),
        ("parnet_pen0_HepG2", "PARNET HepG2", PALETTE["violet"]),
        ("parnet_pen0_K562", "PARNET K562", "#D8B4E2"),
    ]:
        if model in set(rows.model):
            series.append((model, label, color))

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
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
    x = np.arange(len(proteins))
    width = 0.8 / len(series)
    for panel, metric, ylabel in [
        (axes[0], "auroc_top_decile", "Top-decile AUROC"),
        (axes[1], "spearman_target", "Spearman with SPIDR signal"),
    ]:
        for index, (model, label, color) in enumerate(series):
            values = [
                float(rows[(rows.rbp == protein) & (rows.model == model)][metric].iloc[0])
                for protein in proteins
            ]
            positions = x - 0.4 + width * (index + 0.5)
            panel.bar(positions, values, width=width, label=label, color=color, edgecolor="black", linewidth=0.4)
        panel.set_xticks(x, proteins)
        panel.set_ylabel(ylabel)
        panel.grid(axis="y", color="#E6E6E6", linewidth=0.6)
        panel.set_axisbelow(True)
    axes[0].axhline(0.5, color="black", linestyle="--", linewidth=0.8)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.12, 1, 1))
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    for suffix in ("png", "pdf", "svg"):
        fig.savefig(out.with_suffix("." + suffix), dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
