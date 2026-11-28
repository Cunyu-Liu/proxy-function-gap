#!/usr/bin/env python3
"""Build V11 Figure 7: independent studies (Cao endogenous TE; Ogden AAV2 liver tropism).

Data: paper1_independent_cao_v1 results (pc3, pc3_cdsstrip, HEK_Andrev2015),
paper1_independent_ogden_v1 results (CNN ensemble + additive ridge arms),
cross_scenario_tail_audit_v2 (V10 association table).
Panels: (a) Cao equal-budget effects by pool with gene-cluster intervals and the
pre-registered 10% magnitude marker; (b) Ogden cap curve for CNN and ridge;
(c) unified diagnostic placement of the independent rows on the V10 map.
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from figure_style_v11 import C, apply_style, panel_label, clean, save

HERE = Path(__file__).resolve().parent
V10 = json.loads((HERE / "tail_audit_v2.json").read_text())
ROWS = V10["rows"] if isinstance(V10, dict) and "rows" in V10 else V10
CAO = json.loads((HERE / "p1a_cao_pc3_summary.json").read_text())
OGDEN_CNN = json.loads((HERE / "p1b_ogden_cnn_summary.json").read_text())
OGDEN_RIDGE = json.loads((HERE / "p1b_ogden_ridge_summary.json").read_text())


def main():
    apply_style()
    fig = plt.figure(figsize=(7.2, 6.6))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.0, 1.0, 1.35], hspace=0.52)

    # (a) Cao pools
    ax = fig.add_subplot(gs[0])
    entries = [
        ("PC3 (cross-cell-line)", CAO["primary"]["bon_minus_random_regret"],
         CAO["primary"]["ci95"], C["blue"]),
        ("PC3 CDS-stripped", json.loads((HERE / "p1a_cao_pc3_cdsstrip_summary.json").read_text())["primary"]["bon_minus_random_regret"],
         json.loads((HERE / "p1a_cao_pc3_cdsstrip_summary.json").read_text())["primary"]["ci95"], C["blue2"]),
        ("HEK293T (same cell line)", json.loads((HERE / "p1a_cao_hek_summary.json").read_text())["primary"]["bon_minus_random_regret"],
         json.loads((HERE / "p1a_cao_hek_summary.json").read_text())["primary"]["ci95"], C["teal"]),
        ("Muscle (cross-tissue)", json.loads((HERE / "p1a_cao_muscle_summary.json").read_text())["primary"]["bon_minus_random_regret"],
         json.loads((HERE / "p1a_cao_muscle_summary.json").read_text())["primary"]["ci95"], C["gold"]),
    ]
    for i, (label, delta, ci, color) in enumerate(entries):
        y = len(entries) - 1 - i
        ax.plot([ci[0], ci[1]], [y, y], color=color, lw=1.6, zorder=3)
        ax.scatter([delta], [y], s=46, color=color, zorder=4)
        ax.text(ci[1] + 0.04, y, f"{delta:+.3f} [{ci[0]:+.3f}, {ci[1]:+.3f}]",
                va="center", fontsize=6.8, color=C["sub"])
    ax.axvline(0, color=C["gray"], lw=0.8, ls="--", zorder=2)
    ax.set_yticks(range(len(entries)))
    ax.set_yticklabels([e[0] for e in entries][::-1], fontsize=7.5)
    ax.set_xlabel("BoN−RandomN regret (endogenous TE units, cap 16)")
    ax.set_xlim(-1.7, 2.1)
    clean(ax)
    panel_label(ax, "a")

    # (b) Ogden caps
    ax = fig.add_subplot(gs[1])
    caps = ["4", "16", "64"]
    cnn = [OGDEN_CNN["caps"][c] for c in caps]
    ridge = [OGDEN_RIDGE["caps"][c] for c in caps]
    x = np.arange(len(caps))
    for offset, series, color, label in ((-0.19, cnn, C["violet"], "CNN ensemble (3 seeds)"),
                                         (0.19, ridge, C["gold"], "Additive ridge (dev-selected)")):
        deltas = np.asarray([s["bon_minus_random_regret"] for s in series])
        lowers = np.asarray([s["ci95"][0] for s in series])
        uppers = np.asarray([s["ci95"][1] for s in series])
        ax.errorbar(x + offset, deltas, yerr=[deltas - lowers, uppers - deltas],
                    fmt="o", color=color, ms=5, capsize=3, lw=1.2, zorder=3, label=label)
        for xi, d in zip(x + offset, deltas):
            ax.text(xi, d + 0.25, f"{d:+.2f}", ha="center", fontsize=6.5, color=C["sub"])
    ax.axhline(0, color=C["gray"], lw=0.8, ls="--", zorder=2)
    ax.set_xticks(x)
    ax.set_xticklabels([f"cap {c}" for c in caps])
    ax.set_ylabel("BoN−RandomN regret\n(log2 liver tropism)")
    ax.set_ylim(-7.4, 1.2)
    ax.legend(loc="lower left", fontsize=6.8)
    clean(ax)
    panel_label(ax, "b")

    # (c) unified diagnostic
    ax = fig.add_subplot(gs[2])
    for row in ROWS:
        if row.get("relative_regret_reduction_pct") is None:
            continue
        family = row.get("family", "")
        color = {"mRNA": C["blue"], "protein": C["teal"], "gene therapy": C["violet"],
                 "enzyme": C["gold"]}.get(family, C["gray"])
        ax.scatter(row["tail_recall_decile"], row["relative_regret_reduction_pct"],
                   s=34, color=color, zorder=3, alpha=0.85)
    new_points = [
        ("Cao PC3 TE (this work)", CAO["unified_tail_diagnostic"]["tail_recall_decile"],
         CAO["primary"]["relative_regret_reduction_pct"], C["red"], (10, 6)),
        ("Cao HEK TE (this work)", json.loads((HERE / "p1a_cao_hek_summary.json").read_text())["unified_tail_diagnostic"]["tail_recall_decile"],
         json.loads((HERE / "p1a_cao_hek_summary.json").read_text())["primary"]["relative_regret_reduction_pct"], C["red"], (-4, -14)),
        ("Cao muscle TE (this work)", json.loads((HERE / "p1a_cao_muscle_summary.json").read_text())["unified_tail_diagnostic"]["tail_recall_decile"],
         json.loads((HERE / "p1a_cao_muscle_summary.json").read_text())["primary"]["relative_regret_reduction_pct"], C["red"], (-52, 8)),
        ("Ogden tropism (this work)", OGDEN_CNN["unified_tail_diagnostic"]["tail_recall_decile"],
         OGDEN_CNN["primary_cap16"]["relative_regret_reduction_pct"], C["green"], (8, -2)),
    ]
    for label, recall, reduction, color, offset in new_points:
        ax.scatter([recall], [reduction], s=90, color=color, marker="*", zorder=5,
                   edgecolors=C["ink"], linewidths=0.5)
        ax.annotate(label, (recall, reduction), textcoords="offset points", xytext=offset,
                    fontsize=6.8, color=color)
    ax.axhline(0, color=C["gray"], lw=0.8, ls="--", zorder=2)
    ax.axvline(0.15, color=C["gray"], lw=0.8, ls=":", zorder=2)
    ax.text(0.152, 92, "low-reliability\ncluster", fontsize=6.5, color=C["sub"])
    ax.set_xlabel("Unified top-decile tail recall")
    ax.set_ylabel("Relative regret reduction (%)")
    ax.set_xlim(-0.03, 0.78)
    ax.set_ylim(-45, 100)
    handles = [plt.Line2D([], [], marker="o", ls="", color=v, label=k, ms=5)
               for k, v in (("mRNA", C["blue"]), ("protein", C["teal"]),
                            ("gene therapy", C["violet"]), ("enzyme", C["gold"]))]
    handles.append(plt.Line2D([], [], marker="*", ls="", color=C["red"], label="independent (this work)", ms=9))
    ax.legend(handles=handles, loc="lower right", fontsize=6.8)
    clean(ax)
    panel_label(ax, "c")

    save(fig, "Figure7_v11_independent_studies", HERE)
    print("built Figure7_v11_independent_studies")


if __name__ == "__main__":
    main()
