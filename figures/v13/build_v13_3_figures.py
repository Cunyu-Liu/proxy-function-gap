#!/usr/bin/env python3
"""V13.3 main figures (2026-12-02): strong-baseline correction per the
independent narrative audit (NARRATIVE_EVIDENCE_AUDIT_20261202.md) and the
gate-increment audit (GATE_INCREMENT_AUDIT_20261202.md).

Independent successor of build_v13_2_figures.py (kept untouched; no older
builder is executed here -- they are imported for frozen data/helpers only).
Only Figure1 is rebuilt (same-named overwrite) and Figure5 is NEW; Figure2,
Figure3 and Figure4 deliverables are NOT written and must stay byte-identical
to v13.2 (guarded against verification/v13_3_baseline_figure234.json).

Updates vs v13.2:
  Figure1  a/b/c: identical to v13.2 (code copied verbatim, data unchanged);
           d: title changed to the dual-number headline
              "12/12 significant vs RandomN · 7/12 material ≥10%"
              (12/12 is a WEAK-baseline claim vs RandomN; only 7 deployed
              surfaces reach the internal 10% material screen); footnote
              adds the significance definition, the internal provenance of
              the 10% anchor (weakest V10 positive scenario 17.7%, frozen in
              independent_cao_pc3_summary.json primary.pre_registered_success_rule)
              and a strong-baseline pointer to Figure5 with the honest counts
              (oracle match 10/12; sig. beats always-fallback 5/12 and
              always-proxy 1/12 (eTIS); sig. worse than always-proxy 1/12
              (GB1, 30.77 pp cost); 4 faces sig. vs RandomN yet n.s. vs
              always-fallback). Partition bars/numbers unchanged.
  Figure5  NEW "gate vs strong baselines": 12 deployed surfaces, two forest
           series per face -- gated−always-fallback (circle) and gated−oracle
           gap (diamond) -- frozen cluster-bootstrap 95% CIs drawn verbatim.
           Significant = filled (green better / vermillion worse), n.s. =
           hollow gray; structural coincidence (gated = fallback arm, Δ=0:
           GB1/eTIS) drawn as a gray tick; oracle match (Δ=0, 10/12) as a
           small green diamond. GB1 negative (gated−always-proxy +1.053,
           p=0.0008) gets a dedicated vermillion callout with the 30.77 pp
           wrong-arm cost (proxy 34.19% vs gated fallback 3.42%); eTIS
           rejection (gated−always-proxy −559.678, p=0.0004) a green callout.
           Footnote discloses: two-arm selector structure (beating both blind
           policies at once is impossible, 0/12), oracle = test-knowledge
           upper bound (not deployable), retrospective/non-blind, P1 not met
           (5/10 < 6), and the 4 sig-vs-RandomN-yet-n.s.-vs-fallback faces.

Data sources (read-only frozen): source_data/ now additionally holds
byte-identical copies of
  .pool_staging/gate_increment_staging/results/per_surface.json
  .pool_staging/gate_increment_staging/results/summary.json
(protocol SHA-256 0393ae21...4d57; zero new test evaluation, zero new
bootstrap randomness -- every contrast is read from the frozen audit).
Every plotted datum is dumped to v13_3_plot_data.json with source + JSON
path; source hashes in source_manifest_v13_3.json (superset of v13.2).
Style inherited from figure_style_v13 (Okabe-Ito; negative vermillion
#D55E00, significant green #009E73, n.s. hollow gray #4D4D4D; >=7 pt;
vector fonts; deterministic rebuild).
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
import build_v13_2_figures as v132
from figure_style_v13 import (OI, INK, GRID, WHITE, apply_style, panel_label,
                              clean, sig_kwargs, save)

HERE = Path(__file__).resolve().parent
SRC = HERE / "source_data"


def load(name):
    return json.loads((SRC / name).read_text())


GI = load("gate_increment_per_surface.json")
GIS = load("gate_increment_summary.json")
CAOI = load("independent_cao_pc3_summary.json")

ABSTAIN = v132.ABSTAIN
ROWS = v132.ROWS
CAND = v132.CAND
DEPLOYED = v132.DEPLOYED
ABSTAINED = v132.ABSTAINED
COST_SURFACES = v132.COST_SURFACES
V31_TO_V32 = v132.V31_TO_V32
ABSTAIN_MARKS = v132.ABSTAIN_MARKS
LEGACY_MARKS = v132.LEGACY_MARKS
LABEL_D = v132.LABEL_D
MECH = v132.MECH
ETIS_ROW = v131.ETIS_ROW
V31 = v13.V31
PS31 = v13.PS31
LABEL = dict(v131.LABEL)
rel_ci_pct = v13.rel_ci_pct

MATERIAL_THRESHOLD = 10.0
ANCHOR_RULE = CAOI["primary"]["pre_registered_success_rule"]
assert "17.7%" in ANCHOR_RULE and ">= 10.0" in ANCHOR_RULE

PLOT = {}


def record(fig, panel, key, value, source, path):
    PLOT.setdefault(fig, {}).setdefault(panel, {})[key] = {
        "value": value, "source": source, "path": path}


# ------------------------------------------------- gate-increment helpers
def contrast_class(con):
    """better / worse / ns / coincident, re-derived from frozen flags+values."""
    if con["delta"] == 0.0 and con["ci95"] == [0.0, 0.0] and con["p"] == 1.0:
        return "coincident"
    if con["sig_improve_a_over_b"]:
        return "better"
    if con["sig_worse_a_vs_b"]:
        return "worse"
    return "ns"


DEP_GI = sorted((s for s in GI if GI[s]["deployed"]),
                key=lambda s: GI[s]["arms"]["gated"]["relative_regret_reduction_pct"],
                reverse=True)
assert len(DEP_GI) == GIS["aggregates"]["n_deployed"] == 12

NS4 = sorted(s for s in DEP_GI
             if contrast_class(GI[s]["contrasts"]["gated_minus_always_fallback"]) == "ns"
             and GI[s]["contrasts"]["gated_minus_random"]["sig_improve_a_over_b"]
             and GI[s]["contrasts"]["gated_minus_always_fallback"]["delta"] < 0)
assert NS4 == ["defined_hepg2_r1", "defined_tcell_r2",
               "gck_missense_esm", "rad51d_esm"], NS4


def gi_counts():
    fb_better = [s for s in DEP_GI if contrast_class(
        GI[s]["contrasts"]["gated_minus_always_fallback"]) == "better"]
    fb_worse = [s for s in DEP_GI if contrast_class(
        GI[s]["contrasts"]["gated_minus_always_fallback"]) == "worse"]
    px_better = [s for s in DEP_GI if contrast_class(
        GI[s]["contrasts"]["gated_minus_always_proxy"]) == "better"]
    px_worse = [s for s in DEP_GI if contrast_class(
        GI[s]["contrasts"]["gated_minus_always_proxy"]) == "worse"]
    match = [s for s in DEP_GI
             if GI[s]["gated_arm"] == GI[s]["oracle_arm"]]
    gap_sig = [s for s in DEP_GI
               if GI[s]["contrasts"]["gated_minus_oracle"]["sig_worse_a_vs_b"]]
    return {"fb_better": fb_better, "fb_worse": fb_worse,
            "px_better": px_better, "px_worse": px_worse,
            "oracle_match": match, "oracle_gap_sig": gap_sig}


GC = gi_counts()
AGG = GIS["aggregates"]
assert len(GC["fb_better"]) == AGG["n_deployed_gated_sig_better_always_fallback"] == 5
assert len(GC["fb_worse"]) == AGG["n_deployed_gated_sig_worse_always_fallback"] == 0
assert len(GC["px_better"]) == AGG["n_deployed_gated_sig_better_always_proxy"] == 1
assert GC["px_better"] == ["etis_tie"]
assert len(GC["px_worse"]) == AGG["n_deployed_gated_sig_worse_always_proxy"] == 1
assert GC["px_worse"] == ["scenario_gb1"]
assert len(GC["oracle_match"]) == AGG["n_deployed_gated_equals_oracle"] == 10
assert len(GC["oracle_gap_sig"]) == AGG["n_deployed_oracle_gap_sig"] == 1
assert AGG["n_deployed_gated_sig_better_both_blind"] == 0
assert GIS["protocol_sha256"].startswith("0393ae21")
assert GIS["predictions"]["P1_gate_beats_fallback_strong"]["met"] is False
assert GIS["predictions"]["P1_gate_beats_fallback_strong"]["count"] == 5

# cross-source anchor: deployed gated rel% == frozen v3.2 row rel%
for r in DEPLOYED:
    s = r["surface"]
    g = GI[s]["arms"]["gated"]
    assert abs(g["relative_regret_reduction_pct"] - r["test_rel_pct"]) < 1e-9
    assert g["arm"] == r["frozen_selected_arm"]

N_MAT = sum(1 for r in DEPLOYED if r["test_rel_pct"] >= MATERIAL_THRESHOLD)
MAT_SURFACES = sorted(r["surface"] for r in DEPLOYED
                      if r["test_rel_pct"] >= MATERIAL_THRESHOLD)
assert N_MAT == 7
assert N_MAT == sum(1 for s in DEP_GI
                    if GI[s]["arms"]["gated"]["relative_regret_reduction_pct"]
                    >= MATERIAL_THRESHOLD)

GB1 = GI["scenario_gb1"]
GB1_CON = GB1["contrasts"]["gated_minus_always_proxy"]
GB1_COST_PP = (GB1["arms"]["always_proxy"]["relative_regret_reduction_pct"]
               - GB1["arms"]["gated"]["relative_regret_reduction_pct"])
assert GB1_CON["sig_worse_a_vs_b"] and abs(GB1_COST_PP - 30.7656) < 1e-3
assert not GB1["jitter_guard"]["jitter_1e-10"]["oracle_flip"]
assert not GB1["jitter_guard"]["jitter_1e-12"]["oracle_flip"]
ETIS = GI["etis_tie"]
ETIS_CON = ETIS["contrasts"]["gated_minus_always_proxy"]
assert ETIS_CON["sig_improve_a_over_b"]
assert not ETIS["contrasts"]["always_proxy_minus_random"]["sig_improve_a_over_b"]


# ---------------------------------------------------------------- Figure 1
def fig1():
    apply_style()
    fig = plt.figure(figsize=(7.2, 9.4))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 3.45, 2.95],
                          width_ratios=[2.55, 1.0],
                          left=0.155, right=0.985, top=0.965, bottom=0.15,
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

    # ---- panel b: 17-surface forest (numbers identical to v13.1/v13.2)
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

    # ---- panel d: deployment / abstain partition (numbers = v13.2) with
    #      the audit-corrected dual-number headline + strong-baseline pointer
    ax = fig.add_subplot(gs[2, :])
    entries = v132.partition_entries()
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
    title_d = (f"{n_dep_sig}/{n_dep} significant vs RandomN · "
               f"{N_MAT}/{n_dep} material ≥10%")
    ax.set_title(title_d, fontsize=8, fontweight="bold", color=INK, pad=4)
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
    record("fig1", "d", "_dual_headline", {
        "title": title_d,
        "n_deployed": n_dep, "n_significant_vs_randomn": n_dep_sig,
        "n_material": N_MAT, "material_surfaces": MAT_SURFACES,
        "material_threshold_pct": MATERIAL_THRESHOLD,
        "material_anchor": "internal project anchor: weakest positive V10 "
                           "scenario 17.7% (NOT an external standard)",
        "significance_definition": "frozen delta CI excludes 0 AND p<0.05, "
                                   "vs RandomN (weak baseline)",
        "baseline_caveat": "12/12 is relative to RandomN only; it does NOT "
                           "claim superiority over always-proxy/always-fallback"},
        "rgs_v3_2_abstain_summary.json + independent_cao_pc3_summary.json + "
        "gate_increment_summary.json",
        "rows[decision=deploy].test_rel_pct / test_significant ; "
        "primary.pre_registered_success_rule (17.7% anchor) ; aggregates")
    record("fig1", "d", "_strong_baseline_pointer", {
        "figure": "Figure5_gate_increment",
        "oracle_match": f"{len(GC['oracle_match'])}/{n_dep}",
        "sig_better_always_fallback": f"{len(GC['fb_better'])}/{n_dep}",
        "sig_better_always_proxy": f"{len(GC['px_better'])}/{n_dep} (eTIS)",
        "sig_worse_always_proxy": f"{len(GC['px_worse'])}/{n_dep} (GB1)",
        "gb1_cost_pp": GB1_COST_PP,
        "sig_vs_randomn_yet_ns_vs_fallback": NS4,
        "both_blind_sig": AGG["n_deployed_gated_sig_better_both_blind"],
        "nature": "retrospective strong-baseline audit, non-blind"},
        "gate_increment_summary.json + gate_increment_per_surface.json",
        "aggregates.n_deployed_* ; contrasts.gated_minus_always_* ; "
        "arms.gated/always_proxy.relative_regret_reduction_pct (GB1)")
    fig.text(0.155, 0.006,
             "v3.2 dev-only abstain gate: exact hypergeometric tail recall (dual tie caliber, Bonferroni) + R²/ρ² ≥ 0.05 floor; thresholds\n"
             "frozen pre-registration (protocol 258ce315…). Retrospective gate-design ablation, non-blind; all test numbers read-only frozen.\n"
             "Cao deployed via EDL upgrade; legacy full-pool row excluded (S1: if counted → deployed null, 13/14). HEK row = frozen v4 (K=1000).\n"
             "Sensitivity S3: RBM20-v2 new split dev R²=0.149 → deployed but test null (dev→test composition drift; structural boundary).\n"
             f"{n_dep_sig}/{n_dep} is vs RandomN (weak baseline); sig. = frozen CI excludes 0. 10% material = internal anchor (weakest V10 positive 17.7%),\n"
             f"not an external standard. Strong baselines → Fig. 5 (retrospective): oracle match {len(GC['oracle_match'])}/12; sig. beats always-fallback {len(GC['fb_better'])}/12,\n"
             f"always-proxy {len(GC['px_better'])}/12 (eTIS); sig. worse than always-proxy {len(GC['px_worse'])}/12 (GB1, {GB1_COST_PP:.2f} pp); 4 faces sig. vs RandomN yet n.s. vs fallback.",
             fontsize=7, color=INK, va="bottom", ha="left", linespacing=1.35)
    save(fig, "Figure1_rgs_v3_multisurface", HERE)
    PLOT["fig1"]["_axes"] = v13.axes_bboxes(fig)


# ---------------------------------------------------------------- Figure 5
def fig5():
    apply_style()
    fig = plt.figure(figsize=(7.2, 7.0))
    ax = fig.add_axes([0.205, 0.285, 0.78, 0.62])

    entries = []
    for s in DEP_GI:
        d = GI[s]
        cf = d["contrasts"]["gated_minus_always_fallback"]
        co = d["contrasts"]["gated_minus_oracle"]
        cp = d["contrasts"]["gated_minus_always_proxy"]
        fb_coincident = d["gated_arm"] == d["arms"]["always_fallback"]["arm"]
        oracle_match = d["gated_arm"] == d["oracle_arm"]
        if fb_coincident:
            assert cf["delta"] == 0.0 and cf["ci95"] == [0.0, 0.0]
        if oracle_match:
            assert co["delta"] == 0.0 and co["ci95"] == [0.0, 0.0]
        cls_f, cls_o = contrast_class(cf), contrast_class(co)
        lab_a = "=0" if fb_coincident else (
            f"{cf['delta']:+.3f}" + ("*" if cls_f in ("better", "worse")
                                     else f" (p={cf['p']:.3f})"))
        lab_b = None if oracle_match else (
            f"{co['delta']:+.3f}" + ("*" if cls_o in ("better", "worse")
                                     else f" (p={co['p']:.3f})"))
        entries.append({
            "surface": s, "gated_arm": d["gated_arm"],
            "oracle_arm": d["oracle_arm"],
            "gated_rel_pct": d["arms"]["gated"]["relative_regret_reduction_pct"],
            "fb": {"delta": cf["delta"], "ci95": cf["ci95"], "p": cf["p"],
                   "class": cls_f},
            "oracle": {"delta": co["delta"], "ci95": co["ci95"],
                       "p": co["p"], "class": cls_o},
            "proxy": {"delta": cp["delta"], "ci95": cp["ci95"],
                      "p": cp["p"], "class": contrast_class(cp)},
            "fb_coincident": fb_coincident, "oracle_match": oracle_match,
            "label_a": lab_a, "label_b": lab_b,
        })

    y = np.arange(len(entries))[::-1]
    for yi, e in zip(y, entries):
        s = e["surface"]
        ya, yb = yi + 0.21, yi - 0.21
        cf, co = e["fb"], e["oracle"]
        # series A: gated - always-fallback (circle)
        if e["fb_coincident"]:
            ax.plot(0, ya, marker="_", ms=7, color=INK, zorder=4)
            ax.text(0.09, ya, "=0", va="center", ha="left", fontsize=7,
                    color=INK)
        else:
            col = (OI["green"] if cf["class"] == "better"
                   else OI["vermillion"] if cf["class"] == "worse" else INK)
            sig = cf["class"] in ("better", "worse")
            ci = cf["ci95"]
            ax.plot([ci[0], ci[1]], [ya, ya], color=col, lw=1.1, zorder=3)
            for cx in ci:
                ax.plot([cx, cx], [ya - 0.10, ya + 0.10], color=col, lw=1.1,
                        zorder=3)
            ax.plot(cf["delta"], ya, marker="o", ms=5.5, ls="", color=col,
                    zorder=4, **sig_kwargs(col, sig))
            ax.text(max(ci[1], cf["delta"]) + 0.07, ya, e["label_a"],
                    va="center", ha="left", fontsize=7,
                    color=OI["vermillion"] if cf["class"] == "worse" else INK)
        # series B: gated - oracle gap (diamond)
        if e["oracle_match"]:
            ax.plot(0, yb, marker="D", ms=3.6, color=OI["green"], zorder=4)
        else:
            col = (OI["vermillion"] if co["class"] == "worse"
                   else OI["green"] if co["class"] == "better" else INK)
            sig = co["class"] in ("better", "worse")
            ci = co["ci95"]
            ax.plot([ci[0], ci[1]], [yb, yb], color=col, lw=1.1, zorder=3)
            for cx in ci:
                ax.plot([cx, cx], [yb - 0.10, yb + 0.10], color=col, lw=1.1,
                        zorder=3)
            ax.plot(co["delta"], yb, marker="D", ms=5.2, ls="", color=col,
                    zorder=4, **sig_kwargs(col, sig))
            ax.text(max(ci[1], co["delta"]) + 0.07, yb, e["label_b"],
                    va="center", ha="left", fontsize=7,
                    color=OI["vermillion"] if co["class"] == "worse" else INK)
        record("fig5", "a", s, e,
               "gate_increment_per_surface.json (staging byte-identical copy "
               "of .pool_staging/gate_increment_staging/results/per_surface.json)",
               "deployed ; gated_arm / oracle_arm ; arms.gated / "
               "always_fallback.arm / always_proxy ; contrasts.gated_minus_"
               "always_fallback / gated_minus_oracle / gated_minus_always_proxy "
               "(delta / ci95 / p / sig_improve_a_over_b / sig_worse_a_vs_b)")

    ax.axvline(0, color=INK, lw=0.8, zorder=2)
    ax.set_yticks(y)
    ax.set_yticklabels([LABEL_D[e["surface"]] for e in entries], fontsize=7)
    for lab in ax.get_yticklabels():
        if lab.get_text() == LABEL_D["scenario_gb1"]:
            lab.set_color(OI["vermillion"])
            lab.set_fontweight("bold")
    ax.set_ylim(-0.7, len(entries) - 0.3)
    ax.set_xlim(-2.95, 2.15)
    ax.set_xlabel("delta BoN-16 regret (gated - baseline) · negative = gated better\n"
                  "frozen cluster-bootstrap 95% CI (percentile, verbatim) · 12 deployed surfaces")
    clean(ax)
    fig.text(0.5, 0.985, "gate vs strong baselines", ha="center", va="top",
             fontsize=8, fontweight="bold", color=INK)
    handles = [
        Line2D([], [], marker="o", ms=5, ls="",
               **sig_kwargs(OI["green"], True),
               label=f"gated - always-fallback: sig. better ({len(GC['fb_better'])}/12)"),
        Line2D([], [], marker="o", ms=5, ls="", **sig_kwargs(INK, False),
               label="gated - always-fallback: n.s. (hollow)"),
        Line2D([], [], marker="_", ms=7, ls="", color=INK,
               label="coincident: gated = fallback arm (=0)"),
        Line2D([], [], marker="D", ms=3.6, ls="", color=OI["green"],
               label=f"gated - oracle: match (=0, {len(GC['oracle_match'])}/12)"),
        Line2D([], [], marker="D", ms=5, ls="",
               **sig_kwargs(OI["vermillion"], True),
               label="gated - oracle: sig. gap (GB1)"),
        Line2D([], [], marker="D", ms=5, ls="", **sig_kwargs(INK, False),
               label="gated - oracle: n.s. gap (Cao)"),
    ]
    fig.legend(handles=handles, loc="upper center",
               bbox_to_anchor=(0.5, 0.962), ncol=3, fontsize=7, frameon=False)

    # ---- eTIS green callout: the only significant win vs always-proxy
    ec = ETIS_CON
    etis_txt = (
        f"eTIS: only sig. win vs always-proxy (gated - always-proxy = {ec['delta']:.3f} "
        f"[{ec['ci95'][0]:.3f}, {ec['ci95'][1]:.3f}], p={ec['p']:.4f});\n"
        f"harmful CNN proxy {ETIS['arms']['always_proxy']['relative_regret_reduction_pct']:.2f}% "
        f"(n.s., p={ETIS['contrasts']['always_proxy_minus_random']['p']:.3f}) rejected; "
        f"train-only ridge +{ETIS['arms']['gated']['relative_regret_reduction_pct']:.2f}% deployed (Fig. 3e).")
    fig.text(0.205, 0.168, etis_txt, fontsize=7, color=OI["green"],
             va="bottom", ha="left", linespacing=1.3)
    record("fig5", "a", "_etis_callout", {
        "text": etis_txt,
        "gated_minus_always_proxy_delta": ec["delta"],
        "gated_minus_always_proxy_ci95": ec["ci95"],
        "gated_minus_always_proxy_p": ec["p"],
        "proxy_rel_pct": ETIS["arms"]["always_proxy"]["relative_regret_reduction_pct"],
        "proxy_minus_random_p": ETIS["contrasts"]["always_proxy_minus_random"]["p"],
        "proxy_significant": ETIS["contrasts"]["always_proxy_minus_random"]["sig_improve_a_over_b"],
        "gated_rel_pct": ETIS["arms"]["gated"]["relative_regret_reduction_pct"]},
        "gate_increment_per_surface.json",
        "etis_tie.contrasts.gated_minus_always_proxy / always_proxy_minus_random ; "
        "arms.always_proxy / gated.relative_regret_reduction_pct")

    # ---- GB1 vermillion callout: real wrong-arm cost (audit-mandated)
    gc = GB1_CON
    gb1_txt = (
        f"GB1 (red row): sig. WORSE than always-proxy (gated - always-proxy = +{gc['delta']:.3f} "
        f"[{gc['ci95'][0]:+.3f}, {gc['ci95'][1]:+.3f}], p={gc['p']:.4f});\n"
        f"real wrong-arm cost {GB1_COST_PP:.2f} pp (proxy "
        f"{GB1['arms']['always_proxy']['relative_regret_reduction_pct']:.2f}% vs gated fallback "
        f"{GB1['arms']['gated']['relative_regret_reduction_pct']:.2f}%); jitter-stable 1e-10/1e-12; dev unrepresentative.")
    fig.text(0.205, 0.107, gb1_txt, fontsize=7, color=OI["vermillion"],
             va="bottom", ha="left", linespacing=1.3,
             bbox=dict(boxstyle="round,pad=0.35", fc=WHITE,
                       ec=OI["vermillion"], lw=0.9))
    record("fig5", "a", "_gb1_callout", {
        "text": gb1_txt,
        "gated_minus_always_proxy_delta": gc["delta"],
        "gated_minus_always_proxy_ci95": gc["ci95"],
        "gated_minus_always_proxy_p": gc["p"],
        "sig_worse": gc["sig_worse_a_vs_b"],
        "cost_pp": GB1_COST_PP,
        "proxy_rel_pct": GB1["arms"]["always_proxy"]["relative_regret_reduction_pct"],
        "gated_rel_pct": GB1["arms"]["gated"]["relative_regret_reduction_pct"],
        "jitter_1e-10_oracle_flip": GB1["jitter_guard"]["jitter_1e-10"]["oracle_flip"],
        "jitter_1e-12_oracle_flip": GB1["jitter_guard"]["jitter_1e-12"]["oracle_flip"]},
        "gate_increment_per_surface.json",
        "scenario_gb1.contrasts.gated_minus_always_proxy ; arms.always_proxy / "
        "gated.relative_regret_reduction_pct ; jitter_guard.jitter_1e-10/1e-12.oracle_flip")

    # ---- figure-level footnote: structure / upper bound / P1 / ns4
    p1 = GIS["predictions"]["P1_gate_beats_fallback_strong"]
    short = {"defined_tcell_r2": "T-cell r2", "defined_hepg2_r1": "HepG2",
             "rad51d_esm": "RAD51D", "gck_missense_esm": "GCK missense"}
    ns4_txt = ", ".join(
        f"{short[s]} p={GI[s]['contrasts']['gated_minus_always_fallback']['p']:.3f}"
        for s in ["defined_tcell_r2", "defined_hepg2_r1", "rad51d_esm",
                  "gck_missense_esm"])
    foot = (
        "Two-arm selector: gated equals always-proxy or always-fallback on every face; beating both blind policies at once is structurally\n"
        f"impossible ({AGG['n_deployed_gated_sig_better_both_blind']}/12 - a definitional property, not a defect). oracle = test-knowledge upper bound, NOT deployable. Retrospective, non-blind;\n"
        f"zero new test evaluation; frozen bootstrap arrays read-only (protocol {GIS['protocol_sha256'][:8]}...). P1 not met: sig. beats fallback on strong-proxy faces\n"
        f"{p1['count']}/{p1['of']} < 6. Sig. vs RandomN yet n.s. vs always-fallback (4 faces): {ns4_txt}.")
    fig.text(0.03, 0.016, foot, fontsize=7, color=INK, va="bottom", ha="left",
             linespacing=1.35)
    record("fig5", "a", "_footnote", {"text": foot},
        "gate_increment_summary.json + gate_increment_per_surface.json",
        "aggregates.n_deployed_gated_sig_better_both_blind ; protocol_sha256 ; "
        "predictions.P1_gate_beats_fallback_strong ; contrasts (ns4 p)")
    record("fig5", "a", "_summary", {
        "title": "gate vs strong baselines",
        "n_deployed": len(DEP_GI),
        "counts": {k: sorted(v) for k, v in GC.items()},
        "ns4_sig_vs_randomn_yet_ns_vs_fallback": NS4,
        "aggregates": AGG,
        "predictions": GIS["predictions"],
        "protocol_sha256": GIS["protocol_sha256"],
        "nature": GIS["nature"],
        "disclosures": GIS["disclosures"],
        "material_threshold_pct": MATERIAL_THRESHOLD,
        "n_material": N_MAT},
        "gate_increment_summary.json",
        "aggregates / predictions / protocol_sha256 / nature / disclosures")
    PLOT["fig5"]["a"]["_order"] = [e["surface"] for e in entries]
    save(fig, "Figure5_gate_increment", HERE)
    PLOT["fig5"]["_axes"] = v13.axes_bboxes(fig)


NEW_SOURCES = {
    "gate_increment_per_surface.json":
        "paper1_gate_increment_v1/results/per_surface.json (protocol SHA-256 "
        "0393ae21...4d57; byte-identical local copy "
        ".pool_staging/gate_increment_staging/results/per_surface.json)",
    "gate_increment_summary.json":
        "paper1_gate_increment_v1/results/summary.json (byte-identical local "
        "copy .pool_staging/gate_increment_staging/results/summary.json)",
}


def write_manifest():
    old = json.loads((HERE / "source_manifest_v13_2.json").read_text())
    files = dict(old["files"])
    for name, origin in NEW_SOURCES.items():
        b = (SRC / name).read_bytes()
        files[name] = {"sha256": hashlib.sha256(b).hexdigest(),
                       "bytes": len(b), "origin": origin}
    man = {"created": "2026-12-02",
           "remote_base": old["remote_base"],
           "note": "v13.3 superset of the v13.2 manifest: all prior frozen "
                   "sources plus the gate-increment strong-baseline audit "
                   "per_surface + summary (byte-identical local copies). No "
                   "source file was modified. Figure2/3/4 deliverables are "
                   "not rebuilt by this script (v13.2 bytes retained).",
           "files": files}
    (HERE / "source_manifest_v13_3.json").write_text(
        json.dumps(man, indent=1, ensure_ascii=False, sort_keys=True) + "\n")


def main():
    fig1()
    fig5()
    (HERE / "v13_3_plot_data.json").write_text(
        json.dumps(PLOT, indent=1, ensure_ascii=False, sort_keys=True) + "\n")
    write_manifest()
    print("built v13.3 figures 1 & 5 + v13_3_plot_data.json + "
          "source_manifest_v13_3.json (Figure2/3/4 untouched)")


if __name__ == "__main__":
    main()