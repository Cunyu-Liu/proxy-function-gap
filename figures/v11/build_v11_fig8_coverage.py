#!/usr/bin/env python3
"""Build V11 Figure 8a: opportunity-coverage decomposition of selection regret.

Data: paper1_p2b_opportunity_coverage_v1/results/summary.json (frozen T-cell scores, CPU).
Panels: (a) stacked decomposition across coverage for both T-cell repeats;
(b) C=16 -> C=64 contrasts with pool-cluster 95% intervals.
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from figure_style_v11 import C, apply_style, panel_label, clean, save

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "p2b_coverage_summary.json").read_text())
COVERAGES = [16, 32, 48, 64]
CONTEXTS = [("defined_tcell_r1", "T-cell repeat 1"), ("defined_tcell_r2", "T-cell repeat 2")]


def main():
    apply_style()
    fig = plt.figure(figsize=(7.2, 3.1))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.25, 1.0], wspace=0.30)

    ax = fig.add_subplot(gs[0, 0])
    width = 0.36
    for offset, (key, label) in zip((-width / 2 - 0.02, width / 2 + 0.02), CONTEXTS):
        means = DATA["contexts"][key]["pool_means"]
        opportunity = [means[str(c)]["opportunity"] for c in COVERAGES]
        within = [means[str(c)]["within_tail"] for c in COVERAGES]
        x = np.arange(len(COVERAGES)) + offset
        ax.bar(x, opportunity, width, color=C["gold"], zorder=3,
               label="Opportunity loss (coverage limit)" if offset < 0 else None)
        ax.bar(x, within, width, bottom=opportunity, color=C["blue"], zorder=3,
               label="Within-tail ranking loss" if offset < 0 else None)
        for xi, total in zip(x, np.asarray(opportunity) + np.asarray(within)):
            ax.text(xi, total + 0.08, f"{total:.2f}", ha="center", va="bottom", fontsize=6.5, color=C["sub"])
    ax.set_xticks(np.arange(len(COVERAGES)))
    ax.set_xticklabels([f"C={c}" for c in COVERAGES])
    ax.set_ylabel("Mean regret (measured MRL units)")
    ax.set_ylim(0, 6.2)
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles, labels, loc="upper right", fontsize=6.8)
    clean(ax)
    panel_label(ax, "a")

    ax = fig.add_subplot(gs[0, 1])
    groups = [("opportunity", "Opportunity\n16→64", C["gold"]),
              ("within_tail", "Within-tail\n16→64", C["blue"]),
              ("regret", "Total regret\n16→64", C["ink"])]
    x = np.arange(len(groups))
    for offset, (key, label) in zip((-0.19, 0.19), CONTEXTS):
        deltas, cis = [], []
        for component, _, _ in groups:
            contrast = DATA["contexts"][key]["contrasts"][f"{component}_16_to_64"]
            deltas.append(contrast["delta"])
            cis.append(contrast["ci95"])
        deltas = np.asarray(deltas)
        lowers = np.asarray([c[0] for c in cis])
        uppers = np.asarray([c[1] for c in cis])
        color = C["red"] if key.endswith("r1") else C["green"]
        marker = "o" if key.endswith("r1") else "s"
        ax.errorbar(x + offset, deltas,
                    yerr=[deltas - lowers, uppers - deltas],
                    fmt=marker, color=color, ms=4.5, capsize=2.5, lw=1.1, zorder=3,
                    label=label)
    ax.axhline(0, color=C["gray"], lw=0.8, ls="--", zorder=2)
    ax.set_xticks(x)
    ax.set_xticklabels([g[1] for g in groups], fontsize=7)
    ax.set_ylabel("Δ mean regret, C=16 → C=64\n(pool-cluster 95% CI)")
    ax.legend(loc="upper left", fontsize=6.8)
    clean(ax)
    panel_label(ax, "b")

    save(fig, "Figure8_v11_opportunity_coverage_decomposition", HERE)
    print("built Figure8_v11_opportunity_coverage_decomposition")


if __name__ == "__main__":
    main()
