#!/usr/bin/env python3
"""V13.2 main figures (2026-12-01): abstain-partition update of Figure1/3.

Independent successor of build_v13_1_figures.py (kept untouched; neither the
v13 nor the v13.1 builder is executed here). Only Figure1 and Figure3 are
rebuilt (same-named overwrite); Figure2 and Figure4 deliverables are NOT
written and must stay byte-identical to v13.1 (guarded by the verification
rounds against verification/v13_2_baseline_figure24.json).

Updates vs v13.1:
  Figure1  b: 17-surface forest unchanged in numbers; rows abstained by the
              frozen RGS v3.2 dev-only gate are marked "A" (HEK row judged on
              the frozen v4 K=1000 caliber), the legacy Cao full-pool row is
              marked "L" (S1 sensitivity);
           c: counts v1 -> v3.1 kept; new v3.2 group (16 candidates):
              deployed 12 (all significant) / abstained 4;
           d: NEW deployment/abstain partition — 12 deployed surfaces (green,
              every frozen CI excludes 0) + 4 abstained surfaces (gray;
              GSE349290 / RBM20 splice = intrinsic null, correct abstain;
              GCK full pool / HEK v4 = conservative cost, significant benefit
              forgone, orange edge), title "12/12 deployed significant".
              Legacy Cao row excluded from candidates (S1: if counted ->
              deployed null, 13/14); S3 RBM20-v2 composition-drift failure
              and S4 HEK alpha=0.025 sensitivity disclosed in the footnote.
  Figure3  a-e: identical to v13.1 (eTIS panel e kept); NEW figure-level
              footnote: RBM20 splice 35M final dual-split null (intrinsic
              boundary, pre-registered stop rule).

Data sources (read-only frozen): source_data/ now additionally holds
byte-identical copies of
  .pool_staging/rgs_v3_2_abstain_staging/results/summary.json + dev_stats.json,
  deliverables/reports/docs/HEK_N50_V4_20261201_evidence/summary.json (HEK v4),
  .pool_staging/rbm20_splice_35m_staging/round3_data/splice_35m_summary.json.
Every plotted datum is dumped to v13_2_plot_data.json with source + JSON
path; source hashes in source_manifest_v13_2.json (superset of v13.1).
Style inherited from figure_style_v13 (Okabe-Ito; deployed green #009E73,
abstain gray #4D4D4D, cost orange #E69F00; >=7 pt; vector fonts;
deterministic rebuild).
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import build_v13_figures as v13
import build_v13_1_figures as v131
from figure_style_v13 import (OI, INK, GRID, WHITE, apply_style, panel_label,
                              clean, sig_kwargs, save)

HERE = Path(__file__).resolve().parent
SRC = HERE / "source_data"


def load(name):
    return json.loads((SRC / name).read_text())


ABSTAIN = load("rgs_v3_2_abstain_summary.json")
DEV = load("rgs_v3_2_abstain_dev_stats.json")["surfaces"]
HEK4 = load("hek_n50_v4_summary.json")
R35 = load("rbm20_splice_35m_summary.json")

ETIS = v131.ETIS
ETIS_GATE = v131.ETIS_GATE
ETIS_CTC = v131.ETIS_CTC
ETIS_BOUND = v131.ETIS_BOUND
ETIS_SUB6 = v131.ETIS_SUB6
ETIS_PROTO = v131.ETIS_PROTO
SCALE = v131.SCALE
SCALE_PS = v131.SCALE_PS
ETIS_ROW = v131.ETIS_ROW

V31 = v13.V31
SURF31 = v13.SURF31
PS31 = v13.PS31
LABEL = dict(v131.LABEL)

rel_ci_pct = v13.rel_ci_pct

ROWS = {r["surface"]: r for r in ABSTAIN["rows"]}
CAND = [r for r in ABSTAIN["rows"] if r["role"] == "candidate"]
DEPLOYED = [r for r in CAND if r["decision"] == "deploy"]
ABSTAINED = [r for r in CAND if r["decision"] == "abstain"]
COST_SURFACES = {c["surface"] for c in ABSTAIN["abstained_significant_costs"]}

# v3.1 main-table surface -> v3.2 candidate caliber mapping for the forest
# marks: HEK v1 row is replaced by the frozen v4 surface in v3.2; the legacy
# Cao full-pool row is not a candidate (deployment goes through EDL upgrade).
V31_TO_V32 = {r["surface"]: r["surface"] for r in CAND}
V31_TO_V32["n50_hek293t_r1"] = "hek_n50_v4"
ABSTAIN_MARKS = {s for s, t in V31_TO_V32.items()
                 if s in SURF31 and t in ROWS
                 and ROWS[t]["decision"] == "abstain"}
LEGACY_MARKS = {"cao_pc3"}

LABEL_D = dict(LABEL)
LABEL_D["etis_tie"] = LABEL["etis"]
LABEL_D["hek_n50_v4"] = "HEK N50 MRL (v4, K=1000)"

MECH = {
    "gse349290": ("intrinsic null - correct abstain (dev recall below chance)", INK),
    "rbm20_splice_esm": ("intrinsic null - correct abstain (35M dual-split null, final)", INK),
    "gse304851_gck": ("conservative cost - 4.20% (p=0.0032) forgone; reference/synonymous mechanism", OI["orange"]),
    "hek_n50_v4": ("conservative cost - 8.65% (p=0.0004) forgone; S4 alpha=0.025 deployable", OI["orange"]),
}

PLOT = {}


def record(fig, panel, key, value, source, path):
    PLOT.setdefault(fig, {}).setdefault(panel, {})[key] = {
        "value": value, "source": source, "path": path}


def random_regret_v32(surface):
    """Frozen RandomN mean regret for a v3.2 candidate surface."""
    if surface == "etis_tie":
        return ETIS["arms"]["random_n"]["mean_regret"]
    if surface == "hek_n50_v4":
        return HEK4["primary_cluster_bootstrap"]["arms"]["random"]["mean_regret"]
    return PS31[surface]["arms"]["random"]["mean_regret"]


def partition_entries():
    entries = []
    for r in CAND:
        s = r["surface"]
        R = random_regret_v32(s)
        entries.append({
            "surface": s, "decision": r["decision"],
            "rel_pct": r["test_rel_pct"],
            "ci_pct": rel_ci_pct(r["test_ci95"], R),
            "delta": r["test_delta"], "delta_ci95": r["test_ci95"],
            "p": r["test_p"], "random_regret": R,
            "significant": r["test_significant"],
            "selected_arm": r["frozen_selected_arm"],
            "cost": s in COST_SURFACES,
            "mechanism": MECH[s][0] if s in MECH else None,
        })
    entries.sort(key=lambda e: e["rel_pct"], reverse=True)
    return entries


# ---------------------------------------------------------------- Figure 1
def fig1():
    apply_style()
    fig = plt.figure(figsize=(7.2, 9.4))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 3.45, 2.95],
                          width_ratios=[2.55, 1.0],
                          left=0.155, right=0.985, top=0.965, bottom=0.115,
                          hspace=0.42, wspace=0.30)

    # ---- panel a: gate flow schematic (v13.1) + v3.2 abstain note
    ax = fig.add_subplot(gs[0, :])
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 3.0)
    ax.axis("off")

    def box(x, y, w, h, text, fc="#E8F1F8", fs=7, ec=OI["blue"]):
        ax.add_patch(FancyBboxPatch((x, y), w, h,
                     boxstyle="round,pad=0.02,rounding_size=0.06",
                     fc=fc, ec=ec, lw=0.9, zorder=2))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
                fontsize=fs, color=INK, zorder=3, linespacing=1.25)

    def arrow(x1, y1, x2, y2):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2),
                     arrowstyle="-|>", mutation_scale=9, lw=1.0,
                     color=INK, zorder=1))

    box(0.05, 1.35, 2.15, 1.35,
        "frozen proxy $\\pi$\n+ additive fallback $\\pi_f$\n(train-only)", fs=7)
    box(2.65, 1.35, 2.35, 1.35,
        "dev split (unseen by both)\ntail recall $r$ (top decile)\nequal-budget BoN-16 regret $R$", fs=7)
    box(5.45, 1.35, 2.05, 1.35,
        "degeneracy audit (dev)\nround9 max-tie fraction\n$\\geq 0.5$ → degenerate", fs=7,
        fc="#F7E8F0", ec=OI["purple"])
    box(7.95, 1.05, 2.0, 1.95,
        "one arm degenerate:\ntrust the other arm\nboth clean: trust $\\pi$ iff\n$r_\\pi > r_f$ and $R_\\pi < R_f$\nboth degenerate: reject",
        fs=7, fc="#FDF0E6", ec=OI["orange"])
    arrow(2.22, 2.02, 2.63, 2.02)
    arrow(5.02, 2.02, 5.43, 2.02)
    arrow(7.52, 2.02, 7.93, 2.02)
    box(2.65, 0.05, 4.85, 0.72,
        "frozen test (one pass): BoN-16 vs RandomN · 200 seeds · cluster-bootstrap 95% CI",
        fs=7, fc=WHITE, ec=INK)
    arrow(8.95, 1.03, 8.95, 0.62)
    ax.plot([8.95, 7.52], [0.62, 0.62], color=INK, lw=1.0, zorder=1)
    arrow(7.52, 0.62, 7.50, 0.62)
    ax.text(0.05, 1.28,
            "v3.2: dev-only abstain\nno arm signal → abstain\n(recall + $R^2/\\rho^2$ floor; d)",
            fontsize=7, color=OI["green"], va="top", ha="left", linespacing=1.3)
    panel_label(ax, "a", dx=-0.045, dy=1.02)

    # ---- panel b: 17-surface forest (numbers identical to v13.1) + marks
    ax = fig.add_subplot(gs[1, 0])
    rows = sorted(V31["rows"], key=lambda r: r["rgs_v31_rel_pct"], reverse=True)
    entries = []
    for r in rows:
        s = r["surface"]
        ps = PS31[s]
        R = ps["arms"]["random"]["mean_regret"]
        entries.append({
            "surface": s, "rel_pct": r["rgs_v31_rel_pct"],
            "ci_pct": rel_ci_pct(r["rgs_v31_ci95"], R),
            "delta": r["rgs_v31_delta"], "delta_ci95": r["rgs_v31_ci95"],
            "p": r["rgs_v31_p"], "random_regret": R,
            "significant": r["significant_benefit"], "trusts": r["v31_trusts"],
            "degenerate": r["deg_primary"] or r["deg_fallback"],
            "selected_better_arm": r["selected_better_arm"]})
    entries.append(ETIS_ROW)
    entries.sort(key=lambda e: e["rel_pct"], reverse=True)
    y = np.arange(len(entries))[::-1]
    for yi, e in zip(y, entries):
        s = e["surface"]
        rel, ci = e["rel_pct"], e["ci_pct"]
        sig, trusts, deg = e["significant"], e["trusts"], e["degenerate"]
        col = OI["blue"] if trusts else OI["orange"]
        kw = sig_kwargs(col, sig)
        # frozen percentile cluster-bootstrap CI drawn verbatim (GB1 / eTIS
        # CI does not contain the point estimate; disclosed, cf. v13.1).
        ax.plot([ci[0], ci[1]], [yi, yi], color=col, lw=1.1, zorder=3)
        for cx in ci:
            ax.plot([cx, cx], [yi - 0.12, yi + 0.12], color=col, lw=1.1,
                    zorder=3)
        ax.plot(rel, yi, marker="o", ms=5.5, zorder=4, **kw)
        if deg:
            ax.plot(-6.6, yi, marker="D", ms=4.2, color=OI["purple"],
                    zorder=5, clip_on=False)
        if s in ABSTAIN_MARKS:
            ax.text(-7.9, yi, "A", fontsize=7, fontweight="bold", color=INK,
                    ha="center", va="center", zorder=5)
        if s in LEGACY_MARKS:
            ax.text(-7.9, yi, "L", fontsize=7, fontweight="bold",
                    color=OI["orange"], ha="center", va="center", zorder=5)
        tx = max(ci[1], rel) + 1.0
        ax.text(tx, yi, f"{rel:.1f}" + ("*" if sig else ""),
                va="center", ha="left", fontsize=7, color=INK)
        if s == "etis":
            record("fig1", "b", s, e,
                   "etis_summary.json + etis_gate_audit.json",
                   "arms.rgs / arms.random_n ; contrasts.rgs_minus_random ; "
                   "gate.gate_trusts_primary ; degeneracy ; "
                   "selected_better_arm_mechanical")
        else:
            record("fig1", "b", s, e,
                   "rgs_v3_1_summary.json + rgs_v3_1_%s.json" % s,
                   "rows[surface=%s].rgs_v31_* ; arms.random.mean_regret" % s)
    ax.axvline(0, color=INK, lw=0.8, zorder=2)
    ax.axvline(10, color=OI["vermillion"], lw=0.9, ls=":", zorder=2)
    ax.text(10.3, len(entries) - 0.35, "10% material\nthreshold", fontsize=7,
            color=OI["vermillion"], va="top")
    ax.set_yticks(y)
    ax.set_yticklabels([LABEL[e["surface"]] for e in entries], fontsize=7)
    ax.set_ylim(-0.7, len(entries) - 0.3)
    ax.set_xlim(-8.5, 84)
    ax.set_xlabel("gated relative regret reduction vs RandomN (%) · v3.1 numbers")
    clean(ax)
    panel_label(ax, "b", dx=-0.21, dy=1.03)
    handles = [
        Line2D([], [], marker="o", ms=5, ls="", **sig_kwargs(OI["blue"], True),
               label="trust proxy (significant: filled)"),
        Line2D([], [], marker="o", ms=5, ls="", **sig_kwargs(OI["orange"], True),
               label="reject / fallback (filled: significant)"),
        Line2D([], [], marker="o", ms=5, ls="",
               **sig_kwargs(OI["orange"], False),
               label="reject / fallback (hollow: n.s.)"),
        Line2D([], [], marker="D", ms=4, ls="", color=OI["purple"],
               label="degenerate arm present"),
        Line2D([], [], marker="$A$", ms=7, ls="", color=INK,
               label="abstained by v3.2 (HEK: v4 caliber)"),
        Line2D([], [], marker="$L$", ms=7, ls="", color=OI["orange"],
               label="legacy Cao row (S1 sensitivity)"),
    ]
    ax.legend(handles=handles, loc="lower right", fontsize=7,
              borderaxespad=0.4)
    PLOT["fig1"]["b"]["_order"] = [e["surface"] for e in entries]
    PLOT["fig1"]["b"]["_abstain_marks"] = sorted(ABSTAIN_MARKS)
    PLOT["fig1"]["b"]["_legacy_marks"] = sorted(LEGACY_MARKS)
    record("fig1", "b", "_v32_mapping", {
        "v31_to_v32": V31_TO_V32,
        "abstained_v32": ABSTAIN["abstained_surfaces"],
        "deployed_v32": ABSTAIN["deployed_surfaces"],
        "hek_caliber": "n50_hek293t_r1 (v1) replaced by hek_n50_v4 (K=1000)",
        "cao_caliber": "deployment = cao_pc3_upgrade (EDL); cao_pc3 = legacy"},
        "rgs_v3_2_abstain_summary.json",
        "abstained_surfaces / deployed_surfaces / disclosures / rows.role")

    # ---- panel c: counts v1 -> v3.1 (kept) + v3.2 deployed/abstained
    ax = fig.add_subplot(gs[1, 1])
    v1_sig = sum(1 for s in v13.V1["surfaces"].values()
                 if s["contrasts"]["rgs_minus_random"]["significant"]
                 and s["contrasts"]["rgs_minus_random"]["delta"] < 0)
    v1_sigbetter = sum(1 for s in v13.V1["surfaces"].values()
                       if s["contrasts"]["rgs_minus_random"]["significant"]
                       and s["contrasts"]["rgs_minus_random"]["delta"] < 0
                       and s["gate_selected_better_arm"])
    v2_sig = v13.V2["all_rgs_significant_benefit_count"]
    v2_sigbetter = sum(1 for r in v13.V2["rows"]
                       if r["rgs_significant"] and r["gate_selected_better_arm"])
    v30_sig = sum(r["significant_benefit"] for r in v13.V30["rows"])
    v30_sigbetter = v13.V30["S3_significant_and_better_count"]
    v31_sig, v31_cor, v31_sigbetter = v131.v31_17_counts()
    v1_cor = v13.V1["gate_selected_better_arm_count"]
    v2_cor = v1_cor + v13.V2["v2_gate_selected_better_arm_count"]
    v30_cor = sum(r["selected_better_arm"] for r in v13.V30["rows"])
    n_dep = len(DEPLOYED)
    n_abs = len(ABSTAINED)
    n_dep_sig = sum(r["test_significant"] for r in DEPLOYED)
    assert n_dep == ABSTAIN["n_deployed"] == 12
    assert n_abs == ABSTAIN["n_abstained"] == 4
    assert n_dep_sig == n_dep and ABSTAIN["goal_met"] is True
    versions = ["v1\nn=7", "v1+v2\nn=12", "v3.0\nn=14", "v3.1\nn=17",
                "v3.2\nn=16"]
    sigs = [v1_sig, v2_sig, v30_sig, v31_sig]
    cors = [v1_cor, v2_cor, v30_cor, v31_cor]
    sb = [v1_sigbetter, v2_sigbetter, v30_sigbetter, v31_sigbetter]
    x = np.arange(5)
    w = 0.26
    ax.bar(x[:4] - w, sigs, w, color=OI["sky"], zorder=3,
           label="significant benefit")
    ax.bar(x[:4], cors, w, color=OI["purple"], zorder=3, label="correct arm")
    ax.bar(x[:4] + w, sb, w, color=OI["blue"], zorder=3,
           label="sig. & correct arm")
    ax.bar(x[4] - w, n_dep, w, color=OI["green"], zorder=3,
           label="deployed (all significant)")
    ax.bar(x[4], n_abs, w, color=INK, zorder=3, label="abstained")
    for xi, a, c, b in zip(x[:4], sigs, cors, sb):
        ax.text(xi - w, a + 0.25, str(a), ha="center", fontsize=7, color=INK)
        ax.text(xi, c + 0.25, str(c), ha="center", fontsize=7, color=INK)
        ax.text(xi + w, b + 0.25, str(b), ha="center", fontsize=7, color=INK)
    ax.text(x[4] - w, n_dep + 0.25, str(n_dep), ha="center", fontsize=7,
            color=INK)
    ax.text(x[4], n_abs + 0.25, str(n_abs), ha="center", fontsize=7, color=INK)
    ax.text(x[4] - w, n_dep + 1.35, "12/12\nsig.", ha="center", fontsize=7,
            color=OI["green"], linespacing=1.2)
    ax.axhline(V31["S3_target"], color=OI["vermillion"], lw=0.9, ls="--",
               zorder=2)
    ax.set_xticks(x)
    ax.set_xticklabels(versions, fontsize=7)
    ax.set_ylabel("surfaces (count)")
    ax.set_ylim(0, 19.5)
    ax.set_xlabel("v3.2 = dev-only abstain gate\n(deploy 12 / abstain 4)",
                  fontsize=7)
    ax.legend(handles=[
        Patch(color=OI["sky"], label="significant"),
        Patch(color=OI["purple"], label="correct arm"),
        Patch(color=OI["blue"], label="sig. & correct"),
        Patch(color=OI["green"], label="deployed (v3.2)"),
        Patch(color=INK, label="abstained (v3.2)"),
        Line2D([], [], color=OI["vermillion"], lw=0.9, ls="--",
               label="S3 target $\\geq$7")],
        loc="upper left", fontsize=7)
    clean(ax)
    panel_label(ax, "c", dx=-0.22, dy=1.03)
    record("fig1", "c", "counts", {
        "versions_n": [7, 12, 14, 17, 16], "significant": sigs,
        "correct_arm": cors,
        "significant_and_correct": sb, "correct_arm_17": v31_cor,
        "s3_target": V31["S3_target"],
        "v32_deployed": n_dep, "v32_abstained": n_abs,
        "v32_deployed_significant": n_dep_sig,
        "v32_n_candidates": ABSTAIN["n_candidates"],
        "v32_goal_met": ABSTAIN["goal_met"]},
        "rgs_v1_1_summary.json / rgs_v2_summary.json / rgs_v3_0_summary.json / "
        "rgs_v3_1_summary.json / etis_summary.json / etis_gate_audit.json / "
        "rgs_v3_2_abstain_summary.json",
        "contrasts.rgs_minus_random + gate_selected_better_arm; "
        "all_rgs_significant_benefit_count; rows; S3_*; eTIS contrasts + "
        "selected_better_arm_mechanical; v3.2 rows.decision / "
        "test_significant / n_deployed / n_abstained / goal_met")

    # ---- panel d: NEW deployment / abstain partition (16 candidates)
    ax = fig.add_subplot(gs[2, :])
    entries = partition_entries()
    y = np.arange(len(entries))[::-1]
    for yi, e in zip(y, entries):
        s = e["surface"]
        rel, ci = e["rel_pct"], e["ci_pct"]
        dep = e["decision"] == "deploy"
        col = OI["green"] if dep else INK
        edge = OI["orange"] if e["cost"] else col
        ax.barh(yi, rel, height=0.62, color=col, edgecolor=edge,
                linewidth=1.1 if e["cost"] else 0.0, zorder=3)
        ax.plot([ci[0], ci[1]], [yi, yi], color=col, lw=1.0, zorder=4)
        for cx in ci:
            ax.plot([cx, cx], [yi - 0.14, yi + 0.14], color=col, lw=1.0,
                    zorder=4)
        tx = max(ci[1], rel) + 1.0
        ax.text(tx, yi, f"{rel:.1f}" + ("*" if dep else ""),
                va="center", ha="left", fontsize=7,
                color=INK if dep else INK)
        if not dep:
            mech, mcol = MECH[s]
            ax.text(36, yi, mech, va="center", ha="left", fontsize=7,
                    color=mcol)
        record("fig1", "d", s, e,
               "rgs_v3_2_abstain_summary.json + %s" % (
                   "etis_summary.json" if s == "etis_tie" else
                   "hek_n50_v4_summary.json" if s == "hek_n50_v4" else
                   "rgs_v3_1_%s.json" % s),
               "rows[surface=%s].test_rel_pct / test_ci95 / test_delta / "
               "test_p / test_significant / decision / frozen_selected_arm ; "
               "arms.random.mean_regret (arms.random_n for eTIS; "
               "primary_cluster_bootstrap.arms.random for HEK v4)" % s)
    ax.axvline(0, color=INK, lw=0.8, zorder=2)
    ax.axvline(10, color=OI["vermillion"], lw=0.9, ls=":", zorder=2)
    ax.text(10.3, len(entries) - 0.45, "10% material", fontsize=7,
            color=OI["vermillion"], va="top")
    ax.set_yticks(y)
    ax.set_yticklabels([LABEL_D[e["surface"]] for e in entries], fontsize=7)
    ax.set_ylim(-0.7, len(entries) - 0.3)
    ax.set_xlim(-8.5, 120)
    ax.set_xlabel("gated relative regret reduction vs RandomN (%) · frozen test, read-only")
    ax.set_title("12/12 deployed significant", fontsize=8, fontweight="bold",
                 color=OI["green"], pad=4)
    clean(ax)
    panel_label(ax, "d", dx=-0.145, dy=1.03)
    ax.legend(handles=[
        Patch(facecolor=OI["green"], label="deployed (sig., CI excl. 0)"),
        Patch(facecolor=INK, label="abstain: intrinsic null"),
        Patch(facecolor=INK, edgecolor=OI["orange"], linewidth=1.1,
              label="abstain: cost (sig. forgone)"),
    ], loc="upper right", fontsize=7, borderaxespad=0.4)
    PLOT["fig1"]["d"]["_order"] = [e["surface"] for e in entries]
    record("fig1", "d", "_summary", {
        "n_candidates": ABSTAIN["n_candidates"],
        "n_deployed": ABSTAIN["n_deployed"],
        "n_abstained": ABSTAIN["n_abstained"],
        "goal_met": ABSTAIN["goal_met"],
        "all_deployed_significant": ABSTAIN["all_deployed_significant"],
        "deployed_null_candidates": ABSTAIN["deployed_null_candidates"],
        "abstained_significant_costs": ABSTAIN["abstained_significant_costs"],
        "protocol_sha256": ABSTAIN["protocol_sha256"],
        "nature": ABSTAIN["nature"],
        "predictions": ABSTAIN["predictions"],
        "sensitivities": ABSTAIN["sensitivities"],
        "legacy_row": ROWS["cao_pc3"],
        "disclosures": ABSTAIN["disclosures"]},
        "rgs_v3_2_abstain_summary.json",
        "n_* / goal_met / all_deployed_significant / "
        "abstained_significant_costs / protocol_sha256 / nature / "
        "predictions / sensitivities / rows[cao_pc3] / disclosures")
    fig.text(0.155, 0.006,
             "v3.2 dev-only abstain gate: exact hypergeometric tail recall (dual tie caliber, Bonferroni) + R²/ρ² ≥ 0.05 floor; thresholds\n"
             "frozen pre-registration (protocol 258ce315…). Retrospective gate-design ablation, non-blind; all test numbers read-only frozen.\n"
             "Cao deployed via EDL upgrade; legacy full-pool row excluded (S1: if counted → deployed null, 13/14). HEK row = frozen v4 (K=1000).\n"
             "Sensitivity S3: RBM20-v2 new split dev R²=0.149 → deployed but test null (dev→test composition drift; structural boundary).",
             fontsize=7, color=INK, va="bottom", ha="left", linespacing=1.35)
    save(fig, "Figure1_rgs_v3_multisurface", HERE)
    PLOT["fig1"]["_axes"] = v13.axes_bboxes(fig)


# ---------------------------------------------------------------- Figure 3
def fig3():
    apply_style()
    fig = plt.figure(figsize=(7.2, 7.8))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.0, 0.95],
                          left=0.09, right=0.985, top=0.955, bottom=0.10,
                          hspace=0.62, wspace=0.30)

    # ---- panel a: three external benefit surfaces, 8M headline + 35M paired
    ax = fig.add_subplot(gs[0, 0])
    ext = ["gba1_esm", "rad51d_esm", "gck_missense_esm"]
    scale_key = {"gba1_esm": "gba1", "rad51d_esm": "rad51d",
                 "gck_missense_esm": "gck_missense"}
    y = np.arange(len(ext))[::-1]
    for yi, s in zip(y, ext):
        ps = PS31[s]
        r = SURF31[s]
        R = ps["arms"]["random"]["mean_regret"]
        rel = r["rgs_v31_rel_pct"]
        ci = rel_ci_pct(r["rgs_v31_ci95"], R)
        fb = ps["arms"]["fallback"]["relative_regret_reduction_pct"]
        sr = SCALE["rows"][ext.index(s)]
        sps = SCALE_PS[scale_key[s]]
        R35s = sps["arms"]["random"]["mean_regret"]
        rel35 = sr["rel_pct_35m"]
        ci35 = rel_ci_pct(sr["ci95_35m"], R35s)
        ax.errorbar(rel, yi + 0.22, xerr=[[rel - ci[0]], [ci[1] - rel]],
                    fmt="o", ms=6, capsize=2.5, lw=1.2, ecolor=OI["blue"],
                    zorder=4, **sig_kwargs(OI["blue"], True))
        ax.plot([rel, rel35], [yi + 0.22, yi - 0.06], color=GRID, lw=1.0,
                zorder=3)
        ax.plot([ci35[0], ci35[1]], [yi - 0.06, yi - 0.06], color=OI["green"],
                lw=1.0, zorder=3)
        for cx in ci35:
            ax.plot([cx, cx], [yi - 0.14, yi + 0.02], color=OI["green"],
                    lw=1.0, zorder=3)
        ax.plot(rel35, yi - 0.06, marker="o", ms=5.5, zorder=4,
                markerfacecolor=WHITE, markeredgecolor=OI["green"],
                markeredgewidth=1.2)
        ax.plot(fb, yi - 0.28, marker="D", ms=5, zorder=4,
                markerfacecolor=WHITE, markeredgecolor=INK,
                markeredgewidth=1.1)
        ax.text(max(ci[1], rel) + 0.7, yi + 0.22,
                f"{rel:.2f}%  p={r['rgs_v31_p']:.4f}",
                va="center", fontsize=7, color=INK)
        ax.text(max(ci35[1], rel35) + 0.7, yi - 0.06,
                f"{rel35:.2f}% (35M)", va="center", fontsize=7, color=INK)
        record("fig3", "a", s, {
            "rel_pct": rel, "ci_pct": ci, "delta_ci95": r["rgs_v31_ci95"],
            "p": r["rgs_v31_p"], "random_regret": R, "fallback_rel_pct": fb,
            "rel_pct_35m": rel35, "ci_pct_35m": ci35,
            "delta_ci95_35m": sr["ci95_35m"], "p_35m": sr["p_35m"],
            "random_regret_35m": R35s,
            "paired_delta": sr["paired_delta_35m_minus_8m"],
            "paired_p": sr["paired_p"]},
            "rgs_v3_1_summary.json + rgs_v3_1_%s.json + esm_scale_summary.json "
            "+ esm_scale_%s.json" % (s, scale_key[s]),
            "rows[surface].rgs_v31_* ; arms.random / arms.fallback ; "
            "esm_scale rows[surface].rel_pct_35m / ci95_35m / p_35m / "
            "paired_* ; arms.random.mean_regret")
    ax.axvline(0, color=INK, lw=0.8, zorder=2)
    ax.axvline(10, color=OI["vermillion"], lw=0.9, ls=":", zorder=2)
    ax.set_yticks(y)
    ax.set_yticklabels([LABEL[s] for s in ext], fontsize=7)
    ax.set_ylim(-0.6, 3.15)
    ax.set_xlim(-7, 58)
    pps = " / ".join(f"{r['paired_p']:.3f}" for r in SCALE["rows"])
    ax.set_xlabel("relative regret reduction vs RandomN (%)\n"
                  "8M = pre-registered headline; 35M = paired ablation (non-blind)\n"
                  "diamond = one-hot fallback (degenerate); 35M−8M paired Δ n.s. "
                  f"(p={pps})")
    ax.legend(handles=[
        Line2D([], [], marker="o", ms=5, ls="", color=OI["blue"],
               label="gated ESM2 8M (significant)"),
        Line2D([], [], marker="o", ms=5, ls="", markerfacecolor=WHITE,
               markeredgecolor=OI["green"], markeredgewidth=1.2,
               label="ESM2 35M paired (hollow)")],
        loc="upper right", ncol=1, fontsize=7, borderaxespad=0.3)
    clean(ax)
    panel_label(ax, "a", dx=-0.24, dy=1.05)

    # ---- panel b: GSE349290 gate correctly declines (unchanged from v13.1)
    ax = fig.add_subplot(gs[0, 1])
    g = v13.GSE["gate"]
    pr, rr = g["proxy_tail_recall"], g["ridge_tail_recall"]
    ax.bar([0, 1], [pr, rr], width=0.5, zorder=3,
           color=[OI["sky"], OI["green"]])
    ax.text(0, pr + 0.006, f"{pr:.3f}", ha="center", fontsize=7, color=INK)
    ax.text(1, rr + 0.006, f"{rr:.3f}", ha="center", fontsize=7, color=INK)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["frozen proxy", "additive fallback"], fontsize=7)
    ax.set_ylabel("dev top-decile tail recall")
    ax.set_ylim(0, 0.30)
    blind = v13.GSE["arms"]["blind_frozen_bon"]
    rgs = v13.GSE["arms"]["rgs"]
    pb = v13.GSE["contrasts"]["blind_frozen_minus_random"]["p_two_sided_sign"]
    pg = v13.GSE["contrasts"]["rgs_minus_random"]["p_two_sided_sign"]
    ax.text(0.5, 0.97,
            "gate: reject ($r_\\pi < r_f$)\n"
            f"test null: blind {blind['relative_regret_reduction_pct']:.2f}% "
            f"(p={pb:.2f})\n"
            f"gated {rgs['relative_regret_reduction_pct']:.2f}% (p={pg:.2f})",
            transform=ax.transAxes, fontsize=7, ha="center", va="top",
            color=INK, linespacing=1.3)
    clean(ax)
    panel_label(ax, "b", dx=-0.20, dy=1.05)
    record("fig3", "b", "gse349290", {
        "proxy_recall": pr, "ridge_recall": rr, "gate_trusts": g["gate_trusts"],
        "blind_rel_pct": blind["relative_regret_reduction_pct"],
        "rgs_rel_pct": rgs["relative_regret_reduction_pct"],
        "blind_p": pb, "rgs_p": pg},
        "gse349290_quasiprospective_summary.json", "gate / arms / contrasts")

    # ---- panel c: Cao architecture ladder (unchanged from v13.1)
    ax = fig.add_subplot(gs[1, 0])
    rungs = [
        ("frozen proxy\n(independent PC3)", v13.CAOI["primary"], False),
        ("transformer-MSE\n(gene-isolated)", v13.CAO["arms"]["transformer_mse"], None),
        ("transformer-EDL\n(gene-isolated)", v13.CAO["arms"]["transformer_edl"],
         v13.CAO["contrasts"]["transformer_edl_minus_random"]["significant"]),
    ]
    y = np.arange(len(rungs))[::-1]
    for yi, (lab, arm, sig) in zip(y, rungs):
        rel = arm["relative_regret_reduction_pct"]
        if sig is None:
            ax.plot(rel, yi, marker="o", ms=6, zorder=4,
                    markerfacecolor=WHITE, markeredgecolor=OI["sky"],
                    markeredgewidth=1.3)
        else:
            ax.plot(rel, yi, marker="o", ms=6, zorder=4,
                    **sig_kwargs(OI["blue"], sig))
        ax.text(rel + 0.25, yi, f"{rel:.2f}%", va="center", fontsize=7,
                color=INK)
    p_frozen = v13.CAOI["primary"]["p_two_sided_sign"]
    p_edl = v13.CAO["contrasts"]["transformer_edl_minus_random"]["p_two_sided_sign"]
    ax.text(3.7, 2.0, f"p={p_frozen:.3f}", fontsize=7, color=INK, va="center")
    ax.text(4.6, 0.45, f"p={p_edl:.3f} (significant)", fontsize=7, color=INK,
            va="center")
    ax.axvline(10, color=OI["vermillion"], lw=1.0, ls="--", zorder=2)
    ax.text(10.2, 2.55, "10% material\nthreshold", fontsize=7,
            color=OI["vermillion"], va="top")
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rungs], fontsize=7)
    ax.set_ylim(-0.85, 2.6)
    ax.set_xlim(-0.6, 13.5)
    ax.set_xlabel("relative regret reduction vs RandomN (%)")
    ax.text(0.99, 0.03,
            "rung 1: full independent pool (n=14,269)\n"
            "rungs 2–3: gene-isolated split (n=2,138)\n"
            "different estimands; no architecture crosses 10%",
            transform=ax.transAxes, fontsize=7, ha="right", va="bottom",
            color=INK, linespacing=1.25)
    clean(ax)
    panel_label(ax, "c", dx=-0.30, dy=1.05)
    record("fig3", "c", "cao_ladder", {
        "frozen_rel_pct": v13.CAOI["primary"]["relative_regret_reduction_pct"],
        "frozen_p": p_frozen,
        "mse_rel_pct": v13.CAO["arms"]["transformer_mse"]["relative_regret_reduction_pct"],
        "edl_rel_pct": v13.CAO["arms"]["transformer_edl"]["relative_regret_reduction_pct"],
        "edl_p": p_edl,
        "edl_significant": v13.CAO["contrasts"]["transformer_edl_minus_random"]["significant"],
        "threshold": 10.0},
        "independent_cao_pc3_summary.json / p1c_architecture_cao_summary.json",
        "primary / arms.transformer_* / contrasts.transformer_edl_minus_random")

    # ---- panel d: HEK N50 data volume x benefit (unchanged from v13.1)
    ax = fig.add_subplot(gs[1, 1])
    sizes = [1024, 65536]
    R2 = v13.HEK2["primary_cluster_bootstrap"]["arms"]["random"]["mean_regret"]
    R3 = v13.HEK3["primary_cluster_bootstrap"]["arms"]["random"]["mean_regret"]
    g2 = v13.HEK2["primary_cluster_bootstrap"]["arms"]["rgs_v2"]["relative_regret_reduction_pct"]
    g3 = v13.HEK3["primary_cluster_bootstrap"]["arms"]["rgs_v3"]["relative_regret_reduction_pct"]
    c2 = v13.HEK2["primary_cluster_bootstrap"]["arms"]["cnn_trainonly"]["relative_regret_reduction_pct"]
    c3 = v13.HEK3["primary_cluster_bootstrap"]["arms"]["cnn_trainonly"]["relative_regret_reduction_pct"]
    cg2 = v13.HEK2["primary_cluster_bootstrap"]["contrasts"]["cnn_trainonly_minus_random"]
    cg3 = v13.HEK3["primary_cluster_bootstrap"]["contrasts"]["cnn_trainonly_minus_random"]
    gg2 = v13.HEK2["primary_cluster_bootstrap"]["contrasts"]["rgs_v2_minus_random"]
    gg3 = v13.HEK3["primary_cluster_bootstrap"]["contrasts"]["rgs_v3_minus_random"]
    x = np.log2(sizes)
    ax.plot(x, [g2, g3], color=GRID, lw=1.0, ls="--", zorder=2)
    ax.plot(x, [c2, c3], color=GRID, lw=1.0, ls="--", zorder=2)
    for xi, rel, con, R, col in [
            (x[0], g2, gg2, R2, OI["blue"]), (x[1], g3, gg3, R3, OI["blue"]),
            (x[0], c2, cg2, R2, OI["green"]), (x[1], c3, cg3, R3, OI["green"])]:
        ci = rel_ci_pct(con["ci95"], R)
        ms = 7.5 if col == OI["blue"] else 4.5
        ax.errorbar(xi, rel, yerr=[[rel - ci[0]], [ci[1] - rel]],
                    fmt="o", ms=ms, capsize=2.5, lw=1.1, ecolor=col, zorder=4,
                    **sig_kwargs(col, con["significant"]))
    ax.text(x[0], c2 + 1.6, f"{c2:.2f}% (p={cg2['p']:.3f})",
            fontsize=7, color=INK, ha="center")
    ax.text(x[1], g3 - 2.6, f"{g3:.2f}% (p={gg3['p']:.3f}, n.s.)",
            fontsize=7, color=INK, ha="center")
    w2 = gg2["ci95"][1] - gg2["ci95"][0]
    w3 = gg3["ci95"][1] - gg3["ci95"][0]
    cnn_range = v13.HEKH["between_pool_rel_reduction_range_pct"]["cnn_trainonly"]
    ax.text(0.98, 0.97,
            f"64× data, gated CI width {w2:.2f}→{w3:.2f} ({w2 / w3:.2f}×)\n"
            "→ proposal-seed noise floor, not sample size\n"
            f"4/4 test pools positive ({cnn_range[0]:.2f}–{cnn_range[1]:.2f}%)\n"
            "v3 gated arm = cnn_trainonly (concentric markers)",
            transform=ax.transAxes, fontsize=7, va="top", ha="right",
            color=INK, linespacing=1.3)
    ax.set_xticks(x)
    ax.set_xticklabels(["1,024 (v2)", "65,536 (v3)"], fontsize=7)
    ax.set_xlim(x[0] - 0.75, x[1] + 0.75)
    ax.set_ylabel("relative regret reduction (%)")
    ax.set_ylim(-12, 38)
    ax.set_xlabel("surface size (constructs, log2)")
    ax.legend(handles=[
        Line2D([], [], marker="o", ms=5, ls="", color=OI["blue"],
               label="gated policy (rgs)"),
        Line2D([], [], marker="o", ms=5, ls="", color=OI["green"],
               label="cnn_trainonly single arm")],
        loc="lower right", fontsize=7)
    clean(ax)
    panel_label(ax, "d", dx=-0.18, dy=1.05)
    record("fig3", "d", "hek_volume", {
        "sizes": sizes, "R2": R2, "R3": R3,
        "gated_rel": [g2, g3], "cnn_rel": [c2, c3],
        "gated_delta_ci": [gg2["ci95"], gg3["ci95"]],
        "gated_p": [gg2["p"], gg3["p"]],
        "cnn_delta_ci": [cg2["ci95"], cg3["ci95"]],
        "cnn_p": [cg2["p"], cg3["p"]],
        "cnn_significant": [cg2["significant"], cg3["significant"]],
        "ci_width_ratio": w2 / w3, "pool_range_cnn": cnn_range},
        "hek_n50_v2_summary.json / hek_n50_v3_summary.json / hek_n50_v3_pool_heterogeneity.json",
        "primary_cluster_bootstrap.arms / contrasts ; between_pool_rel_reduction_range_pct")

    # ---- panel e: eTIS quasi-prospective boundary (kept from v13.1)
    ax = fig.add_subplot(gs[2, :])
    R = ETIS["arms"]["random_n"]["mean_regret"]
    cb = ETIS["contrasts"]["blind_frozen_minus_random"]
    cr = ETIS["contrasts"]["rgs_minus_random"]
    rel_b = ETIS["arms"]["blind_frozen_bon"]["relative_regret_reduction_pct"]
    rel_r = ETIS["arms"]["rgs"]["relative_regret_reduction_pct"]
    ci_b = rel_ci_pct(cb["ci95"], R)
    ci_r = rel_ci_pct(cr["ci95"], R)
    yb, yr = 0.32, -0.32
    ax.plot([ci_b[0], ci_b[1]], [yb, yb], color=OI["blue"], lw=1.1, zorder=3)
    for cx in ci_b:
        ax.plot([cx, cx], [yb - 0.09, yb + 0.09], color=OI["blue"], lw=1.1,
                zorder=3)
    ax.plot(rel_b, yb, marker="o", ms=6, zorder=4,
            **sig_kwargs(OI["blue"], cb["significant"]))
    ax.plot([ci_r[0], ci_r[1]], [yr, yr], color=OI["orange"], lw=1.1, zorder=3)
    for cx in ci_r:
        ax.plot([cx, cx], [yr - 0.09, yr + 0.09], color=OI["orange"], lw=1.1,
                zorder=3)
    ax.plot(rel_r, yr, marker="o", ms=6, zorder=4,
            **sig_kwargs(OI["orange"], cr["significant"]))
    ax.text(rel_b, yb + 0.17, f"{rel_b:.2f}% (p={cb['p_two_sided_sign']:.3f}, n.s.)",
            ha="center", fontsize=7, color=INK)
    ax.text(rel_r, yr - 0.20, f"{rel_r:.2f}% (p={cr['p_two_sided_sign']:.4f})",
            ha="center", fontsize=7, color=INK)
    ax.add_patch(FancyArrowPatch((rel_b, yb - 0.13), (rel_r, yr + 0.13),
                 connectionstyle="arc3,rad=-0.12", arrowstyle="-|>",
                 mutation_scale=10, lw=1.1, color=OI["vermillion"], zorder=5))
    ax.text(10, 0.62, "RGS v3.1 + CTC v2 reject proxy", fontsize=7,
            color=OI["vermillion"], ha="center")
    ax.axvline(0, color=INK, lw=0.8, zorder=2)
    ax.axvline(10, color=OI["vermillion"], lw=0.9, ls=":", zorder=2)
    ax.text(10.5, -0.90, "10% material", fontsize=7, color=OI["vermillion"])
    gd = ETIS_GATE["dev_tail_recall"]
    import re
    proto_txt = json.dumps(ETIS_PROTO)
    eta2 = float(re.search(r"eta2 suffix30 = ([0-9.]+)", proto_txt).group(1))
    ceil_pct = float(re.search(r"\(([0-9.]+)% of eligible rows", proto_txt).group(1))
    assert all(v["spearman"] < 0 for v in ETIS_SUB6["per_cell"].values())
    ax.text(0.985, 0.98,
            "CNN window: 50 nt upstream of design ATG only\n"
            "TIE signal: downstream 17 nt + spacer length class\n"
            f"$\\eta^2$(suffix30)={eta2:.3f} · {ceil_pct:.1f}% ceiling censoring\n"
            f"sub6: ρ<0 in 3 cell lines (n={ETIS_SUB6['shared_n']})",
            transform=ax.transAxes, fontsize=7, ha="right", va="top",
            color=INK, linespacing=1.3)
    ax.text(0.015, 0.02,
            f"dev recall {gd['cnn']:.3f} < {gd['ridge']:.3f}; "
            f"CTC $t_p$={ETIS_CTC['cnn']['t']} > $t_f$={ETIS_CTC['ridge']['t']}\n"
            "percentile CI excludes point estimate (cluster skew; verbatim, cf. GB1)",
            transform=ax.transAxes, fontsize=7, ha="left", va="bottom",
            color=INK, linespacing=1.3)
    ax.set_yticks([yb, yr])
    ax.set_yticklabels(["frozen MRL CNN (proxy)",
                        "train-only 4-mer ridge (fallback)"], fontsize=7)
    ax.set_ylim(-0.95, 1.12)
    ax.set_xlim(-78, 100)
    ax.set_xlabel("relative regret reduction vs RandomN (%) · eTIS TIE "
                  "(GSE324577), quasi-prospective first evaluation, non-blind")
    clean(ax)
    panel_label(ax, "e", dx=-0.045, dy=1.02)
    record("fig3", "e", "etis", {
        "proxy_rel_pct": rel_b, "proxy_ci_pct": ci_b,
        "proxy_delta_ci95": cb["ci95"], "proxy_p": cb["p_two_sided_sign"],
        "proxy_significant": cb["significant"],
        "fallback_rel_pct": rel_r, "fallback_ci_pct": ci_r,
        "fallback_delta_ci95": cr["ci95"], "fallback_p": cr["p_two_sided_sign"],
        "fallback_significant": cr["significant"],
        "random_regret": R,
        "dev_recall_cnn": gd["cnn"], "dev_recall_ridge": gd["ridge"],
        "ctc_t_cnn": ETIS_CTC["cnn"]["t"], "ctc_t_ridge": ETIS_CTC["ridge"]["t"],
        "gate_trusts_primary": ETIS_GATE["gate_trusts_primary"],
        "selected_arm": ETIS["selected_arm"],
        "selected_better_arm": ETIS["selected_better_arm_mechanical"],
        "eta2_suffix30": eta2, "ceiling_frac": ceil_pct / 100.0,
        "sub6_shared_n": ETIS_SUB6["shared_n"],
        "sub6_spearman": {k: v["spearman"] for k, v in ETIS_SUB6["per_cell"].items()},
        "cnn_pointbiserial_ceiling_test": ETIS_BOUND["test"]["cnn_pointbiserial_ceiling"],
        "jitter_ridge_1e-12": ETIS["jitter_point_sensitivity"]["ridge"]["rel_pct_jitter_1e-12"]},
        "etis_summary.json / etis_gate_audit.json / etis_ctc_audit.json / "
        "etis_frozen_protocol.json / etis_secondary_sub6.json / "
        "etis_boundary_diagnosis.json",
        "arms.blind_frozen_bon / arms.rgs / arms.random_n ; contrasts ; "
        "gate.dev_tail_recall ; ctc.cnn.t / ctc.ridge.t ; "
        "four_question_audit (eta2 suffix30, 62.3% ceiling) ; "
        "jitter_point_sensitivity ; secondary_sub6.shared_n / per_cell.spearman")

    # ---- NEW figure-level footnote: RBM20 splice 35M final boundary
    s1 = R35["splits"]["split_v1"]
    s2 = R35["splits"]["split_v2"]
    rel1 = s1["arms"]["esm35"]["relative_regret_reduction_pct"]
    rel2 = s2["arms"]["esm35"]["relative_regret_reduction_pct"]
    p1 = s1["contrasts"]["esm35_minus_random"]["p"]
    p2 = s2["contrasts"]["esm35_minus_random"]["p"]
    r21 = R35["stability"]["test_r2_esm35"]["split_v1"]
    r22 = R35["stability"]["test_r2_esm35"]["split_v2"]
    assert R35["stability"]["S1_dual_split_stability_met"] is False
    assert not s1["contrasts"]["esm35_minus_random"]["significant"]
    assert not s2["contrasts"]["esm35_minus_random"]["significant"]
    fig.text(0.09, 0.018,
             f"RBM20 splice, final 35M attempt on both frozen splits (non-blind, third evaluation): null both — "
             f"v1 {rel1:.2f}% (p={p1:.3f}), v2 {rel2:.2f}% (p={p2:.3f});\n"
             f"test R² {r21:+.3f} / {r22:+.3f} → intrinsic boundary confirmed; "
             "pre-registered stop rule, no further representation attempts.",
             fontsize=7, color=INK, va="bottom", ha="left", linespacing=1.35)
    record("fig3", "e", "rbm20_35m_note", {
        "split_v1_rel_pct": rel1, "split_v1_p": p1,
        "split_v2_rel_pct": rel2, "split_v2_p": p2,
        "split_v1_test_r2": r21, "split_v2_test_r2": r22,
        "s1_met": R35["stability"]["S1_dual_split_stability_met"],
        "promotion": R35["promotion"],
        "protocol_sha256": R35["protocol_sha256"]},
        "rbm20_splice_35m_summary.json",
        "splits.split_v1/v2.arms.esm35.relative_regret_reduction_pct ; "
        "contrasts.esm35_minus_random.p / significant ; "
        "stability.test_r2_esm35 / S1_dual_split_stability_met ; promotion")

    save(fig, "Figure3_external", HERE)
    PLOT["fig3"]["_axes"] = v13.axes_bboxes(fig)


NEW_SOURCES = {
    "rgs_v3_2_abstain_summary.json":
        "paper1_rgs_v3_2_abstain/results/summary.json (protocol SHA-256 "
        "258ce315...81c2; byte-identical local copy "
        ".pool_staging/rgs_v3_2_abstain_staging/results/summary.json)",
    "rgs_v3_2_abstain_dev_stats.json":
        "paper1_rgs_v3_2_abstain/results/dev_stats.json (byte-identical "
        "local copy .pool_staging/rgs_v3_2_abstain_staging/results/dev_stats.json)",
    "hek_n50_v4_summary.json":
        "paper1_hek_n50_v4/results/summary.json (protocol SHA-256 "
        "0a0c34db...bf0a5; byte-identical local copy "
        "deliverables/reports/docs/HEK_N50_V4_20261201_evidence/summary.json)",
    "rbm20_splice_35m_summary.json":
        "paper1_rbm20_splice_35m/results/summary.json (protocol SHA-256 "
        "0cfc1e27...4f1e; byte-identical local copy "
        ".pool_staging/rbm20_splice_35m_staging/round3_data/splice_35m_summary.json)",
}


def write_manifest():
    old = json.loads((HERE / "source_manifest_v13_1.json").read_text())
    files = dict(old["files"])
    for name, origin in NEW_SOURCES.items():
        b = (SRC / name).read_bytes()
        files[name] = {"sha256": hashlib.sha256(b).hexdigest(),
                       "bytes": len(b), "origin": origin}
    man = {"created": "2026-12-01",
           "remote_base": old["remote_base"],
           "note": "v13.2 superset of the v13.1 manifest: all v13/v13.1 frozen "
                   "sources plus the RGS v3.2 abstain summary + dev_stats, "
                   "HEK N50 v4 summary and RBM20 splice 35M summary "
                   "(byte-identical local copies). No source file was "
                   "modified. Figure2/Figure4 deliverables are not rebuilt "
                   "by this script (v13.1 bytes retained).",
           "files": files}
    (HERE / "source_manifest_v13_2.json").write_text(
        json.dumps(man, indent=1, ensure_ascii=False, sort_keys=True) + "\n")


def main():
    fig1()
    fig3()
    (HERE / "v13_2_plot_data.json").write_text(
        json.dumps(PLOT, indent=1, ensure_ascii=False, sort_keys=True) + "\n")
    write_manifest()
    print("built v13.2 figures 1 & 3 + v13_2_plot_data.json + "
          "source_manifest_v13_2.json (Figure2/4 untouched)")


if __name__ == "__main__":
    main()