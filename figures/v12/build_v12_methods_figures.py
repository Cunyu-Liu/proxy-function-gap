#!/usr/bin/env python3
"""V12 methods-paper figures: RGS multi-surface, ablations, external bounds."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from figure_style_v12 import C, apply_style, panel_label, clean, save

HERE = Path(__file__).resolve().parent
RGS = json.loads((HERE / "rgs_ablation_summary.json").read_text())
COV = json.loads((HERE / "p2b_coverage_summary.json").read_text())
GSE = json.loads((HERE / "gse349290_summary.json").read_text())
CAO = json.loads((HERE / "p1c_architecture_cao_summary.json").read_text())
ADAPT = json.loads((HERE / "p1c_cao_adaptation_summary.json").read_text())
STUDY = json.loads((HERE / "study_level_summary.json").read_text())
ORDER = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden",
         "n50_hek293t_r1", "cao_pc3", "gse349290"]
LABEL = {"defined_tcell_r1": "T-cell r1", "defined_tcell_r2": "T-cell r2",
         "defined_hepg2_r1": "HepG2", "ogden": "Ogden tropism",
         "n50_hek293t_r1": "HEK N50", "cao_pc3": "Cao PC3", "gse349290": "GSE349290"}


def fig1():
    apply_style()
    fig = plt.figure(figsize=(7.2, 3.4))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.5, 1.0], wspace=0.3)
    ax = fig.add_subplot(gs[0, 0])
    vals, sigs, colors = [], [], []
    for k in ORDER:
        v = RGS["surfaces"][k]
        vals.append(v["arms"]["rgs"]["relative_regret_reduction_pct"])
        sig = v["contrasts"]["rgs_minus_random"]["significant"] and v["contrasts"]["rgs_minus_random"]["delta"] < 0
        sigs.append(sig)
        colors.append(C["blue"] if sig else C["gray"])
    y = np.arange(len(ORDER))[::-1]
    ax.barh(y, vals, color=colors, zorder=3, height=0.6)
    for yi, v, s in zip(y, vals, sigs):
        ax.text(v + 0.8 if v >= 0 else v - 0.8, yi, f"{v:.1f}%" + (" *" if s else ""),
                va="center", ha="left" if v >= 0 else "right", fontsize=7, color=C["sub"])
    ax.axvline(0, color=C["gray"], lw=0.8, zorder=2)
    ax.set_yticks(y)
    ax.set_yticklabels([LABEL[k] for k in ORDER], fontsize=7.5)
    ax.set_xlabel("Gated (RGS) relative regret reduction vs RandomN (%)")
    ax.set_xlim(-6, 55)
    clean(ax)
    panel_label(ax, "a")
    ax = fig.add_subplot(gs[0, 1])
    trust = [RGS["surfaces"][k]["gate"]["gate_trusts"] for k in ORDER]
    better = [RGS["surfaces"][k]["gate_selected_better_arm"] for k in ORDER]
    ax.scatter([1 if t else 0 for t in trust], y, s=60, color=C["blue"], zorder=4, label="gate trusts proxy")
    ax.scatter([1 if b else 0 for b in better], y, s=60, facecolors="none", edgecolors=C["red"], linewidths=1.4, zorder=4, label="selected better arm")
    ax.set_yticks(y)
    ax.set_yticklabels([LABEL[k] for k in ORDER], fontsize=7.5)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["no", "yes"])
    ax.set_xlim(-0.4, 1.4)
    ax.legend(loc="lower right", fontsize=6.8)
    clean(ax, grid=False)
    panel_label(ax, "b")
    save(fig, "Figure1_rgs_multisurface", HERE)


def fig2():
    apply_style()
    fig = plt.figure(figsize=(7.2, 3.2))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.8, 0.8, 1.4], wspace=0.4)
    ax = fig.add_subplot(gs[0, 0])
    ax.bar([0, 1], [RGS["gate_selected_better_arm_count"], RGS["gate_spearman_better_arm_count"]],
           color=[C["blue"], C["teal"]], zorder=3, width=0.5)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["tail-recall\ngate", "Spearman\ngate"], fontsize=7.5)
    ax.set_ylabel("surfaces selecting better arm (/7)")
    ax.set_ylim(0, 7.5)
    ax.text(0.5, 6.6, f"disagreements: {RGS['gate_signal_disagreements']}", ha="center", fontsize=7, color=C["sub"])
    clean(ax)
    panel_label(ax, "a")
    ax = fig.add_subplot(gs[0, 1])
    ax.bar([0, 1], [3, RGS["gate_selected_better_arm_count"]], color=[C["red"], C["blue"]], zorder=3, width=0.5)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["v1.0\n(dev-trained\nfallback)", "v1.1\n(train-only\nfallback)"], fontsize=7)
    ax.set_ylabel("surfaces selecting better arm (/7)")
    ax.set_ylim(0, 7.5)
    clean(ax)
    panel_label(ax, "b")
    ax = fig.add_subplot(gs[0, 2])
    covs = [16, 32, 48, 64]
    width = 0.36
    for off, key in zip((-width / 2 - 0.02, width / 2 + 0.02), ("defined_tcell_r1", "defined_tcell_r2")):
        means = COV["contexts"][key]["pool_means"]
        opp = [means[str(c)]["opportunity"] for c in covs]
        wit = [means[str(c)]["within_tail"] for c in covs]
        x = np.arange(4) + off
        ax.bar(x, opp, width, color=C["gold"], zorder=3)
        ax.bar(x, wit, width, bottom=opp, color=C["blue"], zorder=3)
    ax.set_xticks(np.arange(4))
    ax.set_xticklabels([f"C={c}" for c in covs])
    ax.set_ylabel("mean regret (MRL)")
    ax.set_ylim(0, 6.2)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=C["gold"], label="opportunity"), Patch(color=C["blue"], label="within-tail")],
              loc="upper right", fontsize=6.5)
    clean(ax)
    panel_label(ax, "c")
    save(fig, "Figure2_rgs_ablations", HERE)


def fig3():
    apply_style()
    fig = plt.figure(figsize=(7.2, 3.2))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.9, 1.1, 1.0], wspace=0.4)
    ax = fig.add_subplot(gs[0, 0])
    g = GSE["gate"]
    ax.bar([0, 1], [g["proxy_tail_recall"], g["ridge_tail_recall"]], color=[C["gray"], C["teal"]], zorder=3, width=0.5)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["frozen\nproxy", "fallback"], fontsize=7.5)
    ax.set_ylabel("dev top-decile tail recall")
    ax.set_ylim(0, 0.3)
    ax.text(0.5, 0.26, "gate declines trust", ha="center", fontsize=7, color=C["red"])
    clean(ax)
    panel_label(ax, "a")
    ax = fig.add_subplot(gs[0, 1])
    arms = [("frozen MLP", ADAPT["arms"]["frozen_incumbent"]), ("adapted ridge", ADAPT["arms"]["adapted_ridge"]),
            ("adapted MLP", ADAPT["arms"]["adapted_mlp"]), ("transformer", CAO["arms"]["transformer_mse"]),
            ("transformer+EDL", CAO["arms"]["transformer_edl"])]
    vals = [a[1]["relative_regret_reduction_pct"] for a in arms]
    y = np.arange(len(arms))[::-1]
    ax.barh(y, vals, color=[C["green"] if i == len(arms) - 1 else C["gray"] for i in range(len(arms))], zorder=3, height=0.6)
    ax.axvline(10, color=C["red"], lw=1.0, ls=":", zorder=2)
    ax.text(10.2, -0.6, "10% threshold", fontsize=6.5, color=C["red"])
    ax.set_yticks(y)
    ax.set_yticklabels([a[0] for a in arms], fontsize=7)
    ax.set_xlabel("relative regret reduction (%)")
    ax.set_xlim(-1, 13)
    clean(ax)
    panel_label(ax, "b")
    ax = fig.add_subplot(gs[0, 2])
    rows = STUDY["study_rows"]
    fam_color = {"T-cell": C["blue"], "Cao endogenous TE": C["blue"], "Ogden AAV2 tropism": C["violet"],
                 "GB1": C["teal"], "GFP": C["teal"], "AAV9 production": C["violet"],
                 "HEK293T N50": C["blue"], "HepG2 defined": C["blue"], "mRNA stability": C["blue"], "TEM-1": C["gold"]}
    for r in rows:
        ax.scatter(r["tail_recall_decile"], r["relative_regret_reduction_pct"], s=40,
                   color=fam_color.get(r["study"], C["gray"]), zorder=3)
    ax.set_xlabel("study-level tail recall")
    ax.set_ylabel("relative regret reduction (%)")
    ax.text(0.05, 80, f"ρ = {STUDY['rho_tail']:.3f}\np = {STUDY['p_tail']:.5f}", fontsize=7, color=C["sub"])
    clean(ax)
    panel_label(ax, "c")
    save(fig, "Figure3_external_bounds", HERE)


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    print("built v12 figures 1-3")
