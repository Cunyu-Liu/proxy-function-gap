#!/usr/bin/env python3
"""Build Figure 6: four-inventory gate-head benchmark in the V14 house style."""
from pathlib import Path

import numpy as np
import pandas as pd

from figure_style_v14 import P, INK, GRID, apply_style, clean, panel_label, save

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
DATA = ROOT / "deliverables/reports/docs/gate_head_inventory_benchmark_20261205.csv"
BASENAME = "Figure6_gate_head_benchmark"

POLICIES = {
    "utility": ("utility-only", P["blue_main"], "o"),
    "dual": ("dual", P["red_strong"], "s"),
    "stable_gate": ("stable-gate", P["neutral_mid"], "^"),
}
INVENTORIES = [
    ("GBA1", "always-primary"),
    ("GCK", "always-fallback"),
    ("Parkin", "always-fallback"),
    ("RAD51D", "always-primary"),
]


def main():
    apply_style()
    frame = pd.read_csv(DATA)
    needed = set(POLICIES) | {"always_primary", "always_fallback"}
    assert set(frame.policy) == needed
    assert set(frame.inventory) == {x[0] for x in INVENTORIES}
    assert set(frame.pilot_size) == {50, 100, 200, 400, 600}

    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.0), sharex=True)
    for ax, (inventory, dominant) in zip(axes.flat, INVENTORIES):
        part = frame[frame.inventory == inventory]
        for policy, (label, color, marker) in POLICIES.items():
            rows = part[part.policy == policy].sort_values("pilot_size")
            ax.plot(rows.pilot_size, rows.loss_sd, color=color, marker=marker,
                    linewidth=1.4, markersize=4.8, label=label, zorder=3)
        ax.axhline(0, color=P["neutral_dark"], linestyle="--", linewidth=1.0,
                   label=f"{dominant} = 0", zorder=2)
        ax.set_title(f"{inventory}  ({dominant} dominant)", loc="left", fontweight="bold")
        ax.set_xscale("log")
        ax.set_xticks([50, 100, 200, 400, 600])
        ax.set_xticklabels(["50", "100", "200", "400", "600"])
        ax.set_xlim(42, 720)
        ymax = float(part[part.policy.isin(POLICIES)].loss_sd.max())
        ax.set_ylim(-0.008, max(0.012, ymax * 1.18))
        ax.set_ylabel("BoN-16 wrong-arm loss (SD)")
        clean(ax, grid=True)
        panel_label(ax, chr(ord("a") + INVENTORIES.index((inventory, dominant))))

    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, 1.02), fontsize=7.5)
    fig.tight_layout(rect=(0, 0, 1, 0.94), pad=1.4)
    save(fig, BASENAME, HERE)
    print(f"wrote {BASENAME}.* to {HERE}")


if __name__ == "__main__":
    import matplotlib.pyplot as plt
    main()
