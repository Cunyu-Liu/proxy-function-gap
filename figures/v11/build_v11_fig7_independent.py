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
V10 = json.loads((HERE / "tail_audit_v3_extension.json").read_text())
ROWS = V10["rows"] if isinstance(V10, dict) and "rows" in V10 else V10
NEW_SCENARIOS = {"Cao PC3 endogenous TE (frozen proxy)", "Cao HEK293T endogenous TE (frozen proxy)",
                 "Cao muscle endogenous TE (frozen proxy)", "Ogden AAV2 liver tropism (new-task CNN)",
                 "Cao PC3 frozen incumbent (gene-isolated test split)",
                 "Cao PC3 adapted mlp (gene-isolated test split)",
                 "Cao PC3 adapted ridge (gene-isolated test split)",
                 "Cao PC3 CDS-stripped (frozen proxy)"}
CAO = json.loads((HERE / "p1a_cao_pc3_summary.json").read_text())
OGDEN_CNN = json.loads((HERE / "p1b_ogden_cnn_summary.json").read_text())
OGDEN_RIDGE = json.loads((HERE / "p1b_ogden_ridge_summary.json").read_text())


def main():
    apply_style()
    fig = plt.figure(figsize=(7.2, 9.2))
    gs = fig.add_gridspec(4, 1, height_ratios=[0.82, 0.82, 1.25, 0.95], hspace=0.42)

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

    # (c) unified diagnostic (extended table, n=14)
    ax = fig.add_subplot(gs[2])
    for row in ROWS:
        if row.get("relative_regret_reduction_pct") is None:
            continue
        is_new = row["scenario"] in NEW_SCENARIOS
        family = row.get("family", "")
        color = {"mRNA": C["blue"], "protein": C["teal"], "gene therapy": C["violet"],
                 "enzyme": C["gold"]}.get(family, C["gray"])
        if is_new:
            ax.scatter(row["tail_recall_decile"], row["relative_regret_reduction_pct"],
                       s=95, color=color, marker="*", zorder=5, edgecolors=C["ink"], linewidths=0.5)
        else:
            ax.scatter(row["tail_recall_decile"], row["relative_regret_reduction_pct"],
                       s=34, color=color, zorder=3, alpha=0.85)
    extension = json.loads((HERE / "tail_association_v3_extension_summary.json").read_text())
    ax.text(0.30, 88, f"extended table n=18: ρ_tail = {extension['rho_tail']:.3f} (p = {extension['p_tail']:.5f}); "
            f"ρ_global = {extension['rho_global']:.3f}; superiority not established", fontsize=7, color=C["sub"])
    ax.axhline(0, color=C["gray"], lw=0.8, ls="--", zorder=2)
    ax.axvline(0.15, color=C["gray"], lw=0.8, ls=":", zorder=2)
    ax.text(0.152, 92, "low-reliability\ncluster", fontsize=6.5, color=C["sub"])
    ax.set_xlabel("Unified top-decile tail recall")
    ax.set_ylabel("Relative regret reduction (%)")
    ax.set_xlim(-0.03, 0.78)
    ax.set_ylim(-45, 105)
    handles = [plt.Line2D([], [], marker="o", ls="", color=v, label=k, ms=5)
               for k, v in (("mRNA", C["blue"]), ("protein", C["teal"]),
                            ("gene therapy", C["violet"]), ("enzyme", C["gold"]))]
    handles.append(plt.Line2D([], [], marker="*", ls="", color=C["red"], label="independent / new-task (this work)", ms=9))
    ax.legend(handles=handles, loc="lower right", fontsize=6.8)
    clean(ax)
    panel_label(ax, "c")

    # (d) Cao gene-isolated test split: architecture arms
    ax = fig.add_subplot(gs[3])
    arch = json.loads((HERE / "p1c_architecture_cao_summary.json").read_text())
    adapt = json.loads((HERE / "p1c_cao_adaptation_summary.json").read_text())
    arms_d = [("frozen 4-mer MLP", adapt["arms"]["frozen_incumbent"], C["gray"]),
              ("adapted ridge", adapt["arms"]["adapted_ridge"], C["gold"]),
              ("adapted MLP", adapt["arms"]["adapted_mlp"], C["blue2"]),
              ("transformer (MSE)", arch["arms"]["transformer_mse"], C["teal"]),
              ("transformer + evidential", arch["arms"]["transformer_edl"], C["green"])]
    for i, (label, arm, color) in enumerate(arms_d):
        y = len(arms_d) - 1 - i
        value = arm["relative_regret_reduction_pct"]
        ax.scatter([value], [y], s=52, color=color, zorder=4)
        ax.plot([0, value], [y, y], color=color, lw=1.4, zorder=3, alpha=0.65)
        recall = arm.get("tail_recall_decile")
        ax.text(value + 0.12, y,
                f"{value:+.2f}%  (recall {recall:.3f})" if recall is not None else f"{value:+.2f}%",
                va="center", ha="left", fontsize=7, color=C["sub"])
    ax.axvline(0, color=C["gray"], lw=0.9, zorder=2)
    ax.axvline(10, color=C["red"], lw=1.0, ls=":", zorder=2)
    ax.text(10.06, -0.62, "pre-registered 10% magnitude", fontsize=6.5, color=C["red"])
    ax.set_yticks(range(len(arms_d)))
    ax.set_yticklabels([a[0] for a in arms_d][::-1], fontsize=7.5)
    ax.set_xlabel("Relative regret reduction vs RandomN (%, Cao gene-isolated test split, cap 16)")
    ax.set_xlim(-1.4, 14.5)
    clean(ax)
    panel_label(ax, "d")

    save(fig, "Figure7_v11_independent_studies", HERE)
    print("built Figure7_v11_independent_studies")


if __name__ == "__main__":
    main()
