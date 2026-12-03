#!/usr/bin/env python3
"""V14 main figures (2026-12-03): top-journal house-style redo of Figure1-5.

Independent successor of the v13.x builders (kept untouched; nothing here
imports or executes them). Same frozen numbers, new visual language:

  * house palette (figure_style_v14): method blue #0F4D92/#3775BA, gain
    greens #DDF3DE/#AADCA9/#8BCF8B, contrast reds #F6CFCB/#E9A6A1/#B64342,
    neutrals #CFCECE/#767676/#4D4D4D, gold #FFD700 only for the single
    "new analysis-prospective surface" callout;
  * dot-interval forests after gallery oa-tech-pone-0258309-f05 (Fig1b,
    Fig3a/c/e/f, Fig5); filled = significant, hollow = n.s.;
  * NEW Fig1d alluvial (gallery alluvial-stages-outlined): 16 candidates ->
    deploy 12 / abstain 4 -> material 7 / sig.<10% 5 / intrinsic null 2 /
    forgone cost 2, outlined nodes + pale ribbons + dashed guides;
  * Fig1e ranked deployment/abstain partition bars (after gallery
    ranked-bars-rose-ring / stacked-bars-two-part-rank), black edges, direct labels;
  * Fig4a certificate scatter with trust/reject region tints after gallery
    pred-vs-obs-model-grid (diagonal + shaded decision regions);
  * Fig4c study-level association after gallery
    oa-bio-plos-pbio-3000391-f05 (semantic point colors, dashed fit, zero line);
  * NEW Fig3f: analysis-prospective surface etis_hek_library4_sub1
    (gated ridge +16.88%, p=0.0004; CNN -5.18% n.s.; CTC 828 > 545),
    read from .pool_staging/prospective_firsteval_staging/results/summary.json;
  * Fig5 GB1 callout extended with the frozen repeated-split calibration
    (.pool_staging/gb1_repeated_split_staging/results/summary.json):
    0/20 trust votes, 4/5 dev positions favor fallback on both conditions.

Data sources (read-only frozen): ../v13/source_data/*.json (byte-identical
staging copies, hashes re-verified in source_manifest_v14.json) plus the two
staging summaries above. Every plotted datum is dumped to v14_plot_data.json
with source + JSON path. No simulated data anywhere; the only schematic
panels (Fig1a gate flow, Fig4d certificate semantics) are protocol
illustrations, not data plots.

Outputs per figure: PDF + SVG + PNG 300 dpi + PNG 600 dpi, deterministic
metadata (fixed Creator / hashsalt, no timestamps) for byte-identical rebuild.
"""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from figure_style_v14 import (P, INK, GRID, WHITE, BLUE_TINT, RED_TINT,
                              GREEN_TINT, BAR_EDGE, apply_style, panel_label,
                              clean, sig_kwargs, draw_ci, value_label, save)

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "v13" / "source_data"          # read-only frozen copies
ROOT = HERE.parents[2]
STAGING = ROOT / ".pool_staging"

SOURCE_FILES = {}


def load(name):
    b = (SRC / name).read_bytes()
    SOURCE_FILES[str(SRC / name)] = b
    return json.loads(b)


def load_staging(rel):
    p = STAGING / rel
    b = p.read_bytes()
    SOURCE_FILES[str(p)] = b
    return json.loads(b)


V31 = load("rgs_v3_1_summary.json")
V30 = load("rgs_v3_0_summary.json")
V1 = load("rgs_v1_1_summary.json")
V1F = load("rgs_v1_flawed_summary.json")
V2 = load("rgs_v2_summary.json")
V2AUD = load("rgs_v2_gate_audit.json")
AUD31 = load("rgs_v3_1_gate_audit.json")
CTC2 = load("ctc_gate_v2_summary.json")
CTCE = load("ctc_v2_extended_summary.json")
COV = load("p2b_coverage_summary.json")
STUDY = load("study_level_summary.json")
GSE = load("gse349290_quasiprospective_summary.json")
CAO = load("p1c_architecture_cao_summary.json")
CAOI = load("independent_cao_pc3_summary.json")
HEK2 = load("hek_n50_v2_summary.json")
HEK3 = load("hek_n50_v3_summary.json")
HEKH = load("hek_n50_v3_pool_heterogeneity.json")
RBM = load("rbm20_splice_summary.json")
ABSTAIN = load("rgs_v3_2_abstain_summary.json")
HEK4 = load("hek_n50_v4_summary.json")
R35 = load("rbm20_splice_35m_summary.json")
ETIS = load("etis_summary.json")
ETIS_GATE = load("etis_gate_audit.json")
ETIS_CTC = load("etis_ctc_audit.json")
ETIS_BOUND = load("etis_boundary_diagnosis.json")
ETIS_SUB6 = load("etis_secondary_sub6.json")
ETIS_PROTO = load("etis_frozen_protocol.json")
SCALE = load("esm_scale_summary.json")
SCALE_PS = {r["surface"]: load(f"esm_scale_{r['surface']}.json")
            for r in SCALE["rows"]}
GI = load("gate_increment_per_surface.json")
GIS = load("gate_increment_summary.json")
PROSP = load_staging("prospective_firsteval_staging/results/summary.json")
GB1REP = load_staging("gb1_repeated_split_staging/results/summary.json")

SURF31 = {r["surface"]: r for r in V31["rows"]}
SURF30 = {r["surface"]: r for r in V30["rows"]}
PS31 = {s: load(f"rgs_v3_1_{s}.json") for s in SURF31}

LABEL = {
    "defined_tcell_r1": "T-cell MRL r1",
    "defined_tcell_r2": "T-cell MRL r2",
    "defined_hepg2_r1": "HepG2 MRL",
    "ogden": "Ogden AAV2 tropism",
    "n50_hek293t_r1": "HEK N50 MRL",
    "cao_pc3": "Cao PC3 TE",
    "gse349290": "GSE349290 polysome",
    "gse304851_gck": "GCK Y2H full pool",
    "scenario_gb1": "GB1 binding",
    "scenario_gfp": "GFP fluorescence",
    "scenario_aav9": "AAV9 production",
    "cao_pc3_upgrade": "Cao PC3 TE (EDL)",
    "gba1_esm": "GBA1 DMS (ESM2)",
    "rad51d_esm": "RAD51D DMS (ESM2)",
    "gck_missense_esm": "GCK missense (ESM2)",
    "rbm20_splice_esm": "RBM20 splice (ESM2)",
    "etis": "eTIS TIE (fallback ridge)",
}
LABEL_D = dict(LABEL)
LABEL_D["etis_tie"] = LABEL["etis"]
LABEL_D["hek_n50_v4"] = "HEK N50 MRL (v4, K=1000)"


def rel_ci_pct(delta_ci, random_regret):
    """Descriptive rescaling of a frozen delta CI onto the relative (%) scale.

    rel% = -100 * delta / R_random. Significance is always judged on the
    frozen delta CI / p, never on the rescaled interval.
    """
    lo, hi = delta_ci
    return [-100.0 * hi / random_regret, -100.0 * lo / random_regret]


def etis_row():
    R = ETIS["arms"]["random_n"]["mean_regret"]
    con = ETIS["contrasts"]["rgs_minus_random"]
    rel = ETIS["arms"]["rgs"]["relative_regret_reduction_pct"]
    deg = (ETIS_GATE["degeneracy"]["cnn"]["degenerate"]
           or ETIS_GATE["degeneracy"]["ridge"]["degenerate"])
    return {
        "surface": "etis", "rel_pct": rel,
        "ci_pct": rel_ci_pct(con["ci95"], R),
        "delta": con["delta"], "delta_ci95": con["ci95"],
        "p": con["p_two_sided_sign"], "random_regret": R,
        "significant": con["significant"],
        "trusts": ETIS_GATE["gate_trusts_primary"],
        "degenerate": deg,
        "selected_better_arm": ETIS["selected_better_arm_mechanical"],
    }


ETIS_ROW = etis_row()


def v31_17_counts():
    sig = sum(r["significant_benefit"] for r in V31["rows"])
    cor = sum(r["selected_better_arm"] for r in V31["rows"])
    sb = sum(r["significant_benefit"] and r["selected_better_arm"]
             for r in V31["rows"])
    assert sig == 12 and cor == 10 and sb == V31["S3_significant_and_better_count"] == 9
    e = ETIS_ROW
    return (sig + int(e["significant"]), cor + int(e["selected_better_arm"]),
            sb + int(e["significant"] and e["selected_better_arm"]))


ROWS = {r["surface"]: r for r in ABSTAIN["rows"]}
CAND = [r for r in ABSTAIN["rows"] if r["role"] == "candidate"]
DEPLOYED = [r for r in CAND if r["decision"] == "deploy"]
ABSTAINED = [r for r in CAND if r["decision"] == "abstain"]
COST_SURFACES = {c["surface"] for c in ABSTAIN["abstained_significant_costs"]}

V31_TO_V32 = {r["surface"]: r["surface"] for r in CAND}
V31_TO_V32["n50_hek293t_r1"] = "hek_n50_v4"
ABSTAIN_MARKS = {s for s, t in V31_TO_V32.items()
                 if s in SURF31 and t in ROWS
                 and ROWS[t]["decision"] == "abstain"}
LEGACY_MARKS = {"cao_pc3"}

MECH = {
    "gse349290": ("intrinsic null · correct abstain (dev recall below chance)", INK),
    "rbm20_splice_esm": ("intrinsic null · 35M dual-split null (final)", INK),
    "gse304851_gck": ("cost · 4.20% (p=0.0032) forgone", P["red_strong"]),
    "hek_n50_v4": ("cost · 8.65% (p=0.0004) forgone; S4 α=0.025 deployable",
                   P["red_strong"]),
}


def random_regret_v32(surface):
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


def contrast_class(con):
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
    match = [s for s in DEP_GI if GI[s]["gated_arm"] == GI[s]["oracle_arm"]]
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

for r in DEPLOYED:
    s = r["surface"]
    g = GI[s]["arms"]["gated"]
    assert abs(g["relative_regret_reduction_pct"] - r["test_rel_pct"]) < 1e-9
    assert g["arm"] == r["frozen_selected_arm"]

MATERIAL_THRESHOLD = 10.0
ANCHOR_RULE = CAOI["primary"]["pre_registered_success_rule"]
assert "17.7%" in ANCHOR_RULE and ">= 10.0" in ANCHOR_RULE
N_MAT = sum(1 for r in DEPLOYED if r["test_rel_pct"] >= MATERIAL_THRESHOLD)
MAT_SURFACES = sorted(r["surface"] for r in DEPLOYED
                      if r["test_rel_pct"] >= MATERIAL_THRESHOLD)
assert N_MAT == 7

GB1 = GI["scenario_gb1"]
GB1_CON = GB1["contrasts"]["gated_minus_always_proxy"]
GB1_COST_PP = (GB1["arms"]["always_proxy"]["relative_regret_reduction_pct"]
               - GB1["arms"]["gated"]["relative_regret_reduction_pct"])
assert GB1_CON["sig_worse_a_vs_b"] and abs(GB1_COST_PP - 30.7656) < 1e-3
assert not GB1["jitter_guard"]["jitter_1e-10"]["oracle_flip"]
assert not GB1["jitter_guard"]["jitter_1e-12"]["oracle_flip"]
ETIS_GI = GI["etis_tie"]
ETIS_CON = ETIS_GI["contrasts"]["gated_minus_always_proxy"]
assert ETIS_CON["sig_improve_a_over_b"]
assert not ETIS_GI["contrasts"]["always_proxy_minus_random"]["sig_improve_a_over_b"]

# new analysis-prospective surface (frozen staging summary, read-only)
assert PROSP["surface"] == "etis_hek_library4_sub1"
assert PROSP["gate"]["decision"] == "deploy"
assert PROSP["gate"]["selected_arm"] == "ridge"
assert PROSP["gated_significant"] and PROSP["gated_material_S1"]
assert abs(PROSP["arms"]["gated"]["relative_regret_reduction_pct"] - 16.88234341324441) < 1e-9
assert PROSP["ctc"]["cnn"]["t"] == 828 and PROSP["ctc"]["ridge"]["t"] == 545
assert PROSP["ctc"]["trusts_primary"] is False
# GB1 repeated-split calibration (frozen staging summary, read-only)
assert GB1REP["gb1"]["n_trust_votes"] == 0 and GB1REP["gb1"]["n_reject_votes"] == 20
assert GB1REP["gb1_diagnosis"]["n_positions_favor_fallback_both_conditions"] == 4
assert GB1REP["gb1_diagnosis"]["leave_one_cluster_out_flip_count"] == 0

PLOT = {}


def record(fig, panel, key, value, source, path):
    PLOT.setdefault(fig, {}).setdefault(panel, {})[key] = {
        "value": value, "source": source, "path": path}


def axes_bboxes(fig):
    out = []
    for ax in fig.axes:
        b = ax.get_position()
        out.append([b.x0, b.y0, b.x1, b.y1])
    return out


def forest_color(rel, significant, trusts):
    """House semantic: negative = red family; trust proxy = main blue;
    fallback selected = secondary blue; filled = significant."""
    if rel < 0:
        return P["red_strong"] if significant else P["red_2"]
    return P["blue_main"] if trusts else P["blue_secondary"]# ---------------------------------------------------------------- Figure 1
def fig1():
    apply_style()
    fig = plt.figure(figsize=(7.2, 11.0))
    gs = fig.add_gridspec(4, 2, height_ratios=[1.0, 3.3, 1.9, 2.9],
                          width_ratios=[2.55, 1.0],
                          left=0.20, right=0.985, top=0.965, bottom=0.13,
                          hspace=0.50, wspace=0.30)

    # ---- panel a: gate flow schematic (protocol illustration, not data)
    ax = fig.add_subplot(gs[0, :])
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 3.0)
    ax.axis("off")

    def box(x, y, w, h, text, fc=BLUE_TINT, fs=7, ec=P["blue_main"]):
        ax.add_patch(FancyBboxPatch((x, y), w, h,
                     boxstyle="round,pad=0.02,rounding_size=0.06",
                     fc=fc, ec=ec, lw=1.2, zorder=2))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
                fontsize=fs, color=INK, zorder=3, linespacing=1.25)

    def arrow(x1, y1, x2, y2):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2),
                     arrowstyle="-|>", mutation_scale=9, lw=1.1,
                     color=INK, zorder=1))

    box(0.05, 1.35, 2.15, 1.35,
        "frozen proxy $\\pi$\n+ additive fallback $\\pi_f$\n(train-only)")
    box(2.65, 1.35, 2.35, 1.35,
        "dev split (unseen by both)\ntail recall $r$ (top decile)\nequal-budget BoN-16 regret $R$")
    box(5.45, 1.35, 2.05, 1.35,
        "degeneracy audit (dev)\nround9 max-tie fraction\n$\\geq 0.5$ → degenerate",
        fc=RED_TINT, ec=P["red_strong"])
    box(7.95, 1.05, 2.0, 1.95,
        "one arm degenerate:\ntrust the other arm\nboth clean: trust $\\pi$ iff\n$r_\\pi > r_f$ and $R_\\pi < R_f$\nboth degenerate: reject",
        fc=GREEN_TINT, ec=P["green_3"])
    arrow(2.22, 2.02, 2.63, 2.02)
    arrow(5.02, 2.02, 5.43, 2.02)
    arrow(7.52, 2.02, 7.93, 2.02)
    box(2.65, 0.05, 4.85, 0.72,
        "frozen test (one pass): BoN-16 vs RandomN · 200 seeds · cluster-bootstrap 95% CI",
        fc=WHITE, ec=INK)
    arrow(8.95, 1.03, 8.95, 0.62)
    ax.plot([8.95, 7.52], [0.62, 0.62], color=INK, lw=1.1, zorder=1)
    arrow(7.52, 0.62, 7.50, 0.62)
    ax.text(0.05, 1.28,
            "v3.2: dev-only abstain\nno arm signal → abstain\n(recall + $R^2/\\rho^2$ floor; d)",
            fontsize=7, color=P["blue_main"], va="top", ha="left",
            linespacing=1.3)
    panel_label(ax, "a", dx=-0.045, dy=1.02)

    # ---- panel b: 17-surface dot-interval forest (v3.1 numbers + eTIS)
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
        col = forest_color(rel, sig, trusts)
        # frozen percentile cluster-bootstrap CI drawn verbatim (GB1 / eTIS
        # CI does not contain the point estimate; disclosed, cf. v13.1).
        draw_ci(ax, rel, ci, yi, col, sig, ms=5.5, lw=1.2, cap=0.12)
        if deg:
            ax.plot(-6.6, yi, marker="D", ms=4.2, color=P["neutral_mid"],
                    zorder=5, clip_on=False)
        if s in ABSTAIN_MARKS:
            ax.text(-7.9, yi, "A", fontsize=7, fontweight="bold", color=INK,
                    ha="center", va="center", zorder=5)
        if s in LEGACY_MARKS:
            ax.text(-7.9, yi, "L", fontsize=7, fontweight="bold",
                    color=P["neutral_mid"], ha="center", va="center", zorder=5)
        value_label(ax, max(ci[1], rel), yi, f"{rel:.1f}" + ("*" if sig else ""),
                    dx=1.0)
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
    ax.axvline(0, color=INK, lw=0.9, zorder=2)
    ax.axvline(10, color=P["red_strong"], lw=1.0, ls=":", zorder=2)
    ax.text(10.3, len(entries) - 0.35, "10% material\nthreshold", fontsize=7,
            color=P["red_strong"], va="top")
    ax.set_yticks(y)
    ax.set_yticklabels([LABEL[e["surface"]] for e in entries], fontsize=7.5)
    ax.set_ylim(-0.7, len(entries) - 0.3)
    ax.set_xlim(-8.5, 84)
    ax.set_xlabel("gated relative regret reduction vs RandomN (%) · v3.1 numbers")
    clean(ax)
    panel_label(ax, "b", dx=-0.21, dy=1.03)
    handles = [
        Line2D([], [], marker="o", ms=5, ls="",
               **sig_kwargs(P["blue_main"], True),
               label="trust proxy (filled: significant)"),
        Line2D([], [], marker="o", ms=5, ls="",
               **sig_kwargs(P["blue_secondary"], True),
               label="fallback selected (filled: significant)"),
        Line2D([], [], marker="o", ms=5, ls="",
               **sig_kwargs(P["blue_secondary"], False),
               label="hollow: n.s."),
        Line2D([], [], marker="o", ms=5, ls="",
               **sig_kwargs(P["red_2"], False),
               label="negative estimate (red family)"),
        Line2D([], [], marker="D", ms=4, ls="", color=P["neutral_mid"],
               label="degenerate arm present"),
        Line2D([], [], marker="$A$", ms=7, ls="", color=INK,
               label="abstained by v3.2 (HEK: v4 caliber)"),
        Line2D([], [], marker="$L$", ms=7, ls="", color=P["neutral_mid"],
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

    # ---- panel c: counts v1 -> v3.2
    ax = fig.add_subplot(gs[1, 1])
    v1_sig = sum(1 for s in V1["surfaces"].values()
                 if s["contrasts"]["rgs_minus_random"]["significant"]
                 and s["contrasts"]["rgs_minus_random"]["delta"] < 0)
    v1_sigbetter = sum(1 for s in V1["surfaces"].values()
                       if s["contrasts"]["rgs_minus_random"]["significant"]
                       and s["contrasts"]["rgs_minus_random"]["delta"] < 0
                       and s["gate_selected_better_arm"])
    v2_sig = V2["all_rgs_significant_benefit_count"]
    v2_sigbetter = sum(1 for r in V2["rows"]
                       if r["rgs_significant"] and r["gate_selected_better_arm"])
    v30_sig = sum(r["significant_benefit"] for r in V30["rows"])
    v30_sigbetter = V30["S3_significant_and_better_count"]
    v31_sig, v31_cor, v31_sigbetter = v31_17_counts()
    v1_cor = V1["gate_selected_better_arm_count"]
    v2_cor = v1_cor + V2["v2_gate_selected_better_arm_count"]
    v30_cor = sum(r["selected_better_arm"] for r in V30["rows"])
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
    ax.bar(x[:4] - w, sigs, w, color=P["blue_secondary"], zorder=3, **BAR_EDGE)
    ax.bar(x[:4], cors, w, color=P["neutral_mid"], zorder=3, **BAR_EDGE)
    ax.bar(x[:4] + w, sb, w, color=P["blue_main"], zorder=3, **BAR_EDGE)
    ax.bar(x[4] - w, n_dep, w, color=P["green_3"], zorder=3, **BAR_EDGE)
    ax.bar(x[4], n_abs, w, color=P["neutral"], zorder=3, **BAR_EDGE)
    for xi, a, c, b in zip(x[:4], sigs, cors, sb):
        ax.text(xi - w, a + 0.25, str(a), ha="center", fontsize=7, color=INK)
        ax.text(xi, c + 0.25, str(c), ha="center", fontsize=7, color=INK)
        ax.text(xi + w, b + 0.25, str(b), ha="center", fontsize=7, color=INK)
    ax.text(x[4] - w, n_dep + 0.25, str(n_dep), ha="center", fontsize=7,
            color=INK)
    ax.text(x[4], n_abs + 0.25, str(n_abs), ha="center", fontsize=7, color=INK)
    ax.text(x[4] - w, n_dep + 1.35, "12/12\nsig.", ha="center", fontsize=7,
            color=P["blue_main"], linespacing=1.2)
    ax.axhline(V31["S3_target"], color=P["red_strong"], lw=1.0, ls="--",
               zorder=2)
    ax.set_xticks(x)
    ax.set_xticklabels(versions, fontsize=7)
    ax.set_ylabel("surfaces (count)")
    ax.set_ylim(0, 19.5)
    ax.set_xlabel("v3.2 = dev-only abstain gate\n(deploy 12 / abstain 4)",
                  fontsize=7)
    ax.legend(handles=[
        Patch(color=P["blue_secondary"], ec="black", lw=0.8, label="significant"),
        Patch(color=P["neutral_mid"], ec="black", lw=0.8, label="correct arm"),
        Patch(color=P["blue_main"], ec="black", lw=0.8, label="sig. & correct"),
        Patch(color=P["green_3"], ec="black", lw=0.8, label="deployed (v3.2)"),
        Patch(color=P["neutral"], ec="black", lw=0.8, label="abstained (v3.2)"),
        Line2D([], [], color=P["red_strong"], lw=1.0, ls="--",
               label="S3 target $\\geq$7")],
        loc="upper left", fontsize=7, labelspacing=0.35, handlelength=1.2,
        borderaxespad=0.3)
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

    # ---- panel d: NEW alluvial 16 candidates -> decision -> test outcome
    ax = fig.add_subplot(gs[2, :])
    n_null = sum(1 for r in ABSTAINED if r["surface"] not in COST_SURFACES)
    n_cost = len(COST_SURFACES)
    n_sub = n_dep - N_MAT
    assert n_null == 2 and n_cost == 2 and n_sub == 5
    stages = [
        [("candidates", 16, P["blue_secondary"])],
        [("deploy", n_dep, P["green_3"]), ("abstain", n_abs, P["neutral"])],
        [("material ≥10%", N_MAT, P["green_3"]),
         ("significant, <10%", n_sub, P["green_2"]),
         ("intrinsic null", n_null, P["neutral"]),
         ("cost (sig. forgone)", n_cost, P["red_2"])],
    ]
    flows = [(0, 0, 0, n_dep), (0, 0, 1, n_abs),
             (1, 0, 0, N_MAT), (1, 0, 1, n_sub),
             (1, 1, 2, n_null), (1, 1, 3, n_cost)]
    GAP, BAR_W = 1.1, 0.12
    XS = [0.0, 1.25, 2.5]
    total = 16 + GAP * 3

    def tops(sz):
        return total - np.concatenate([[0], np.cumsum(sz[:-1] + GAP)])

    sizes = [np.array([c[1] for c in st], dtype=float) for st in stages]
    u = np.linspace(0, 1, 60)
    ease = 3 * u ** 2 - 2 * u ** 3
    for (s, i, j, n) in flows:
        ta, tb = tops(sizes[s]), tops(sizes[s + 1])
        out_used = sum(f[3] for f in flows if f[0] == s and f[1] == i and f[2] < j)
        in_used = sum(f[3] for f in flows if f[0] == s and f[2] == j and f[1] < i)
        ya, yb = ta[i] - out_used, tb[j] - in_used
        upper = ya + (yb - ya) * ease
        x0 = XS[s] + BAR_W / 2
        x1 = XS[s + 1] - BAR_W / 2
        ax.fill_between(x0 + (x1 - x0) * u, upper - n, upper,
                        color=stages[s][i][2], alpha=0.40, lw=0, zorder=2)
    for s, st in enumerate(stages):
        sz = sizes[s]
        for k, (name, cnt, col) in enumerate(st):
            t = tops(sz)[k]
            ax.add_patch(Rectangle((XS[s] - BAR_W / 2, t - cnt), BAR_W, cnt,
                         fc=col, ec="black", lw=1.5, zorder=4))
            ax.text(XS[s] + BAR_W / 2 + 0.06, t - cnt / 2, f"{name}  {cnt}",
                    va="center", ha="left", fontsize=7.5, color=INK, zorder=5,
                    bbox=dict(fc=WHITE, ec="none", alpha=0.85, pad=0.15))
    for frac in (0.25, 0.5, 0.75, 1.0):
        ax.axhline(total * frac, color=INK, lw=0.6, ls=(0, (4, 3)), zorder=1,
                   alpha=0.5)
    for xx, lab in zip(XS, ["v3.2 candidates", "dev-only gate decision",
                            "frozen test outcome"]):
        ax.text(xx, -1.45, lab, ha="center", va="top", fontsize=7.5,
                fontweight="bold", color=INK)
    ax.set_xlim(-0.35, 4.35)
    ax.set_ylim(-2.4, total + 0.8)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(bottom=False, left=False)
    panel_label(ax, "d", dx=-0.045, dy=1.02)
    record("fig1", "d", "alluvial", {
        "stages": [[{"class": c[0], "n": c[1]} for c in st] for st in stages],
        "flows": [{"from_stage": s, "from_class": stages[s][i][0],
                   "to_class": stages[s + 1][j][0], "n": n}
                  for (s, i, j, n) in flows],
        "n_candidates": ABSTAIN["n_candidates"],
        "n_deployed": n_dep, "n_abstained": n_abs,
        "n_material": N_MAT, "n_sig_below_material": n_sub,
        "n_intrinsic_null": n_null, "n_forgone_cost": n_cost,
        "material_threshold_pct": MATERIAL_THRESHOLD},
        "rgs_v3_2_abstain_summary.json + gate_increment_summary.json",
        "n_candidates / n_deployed / n_abstained ; rows.decision / "
        "test_rel_pct / test_significant ; abstained_significant_costs ; "
        "aggregates (material screen >= 10%)")

    # ---- panel e: deployment / abstain partition, dual-number headline
    ax = fig.add_subplot(gs[3, :])
    entries = partition_entries()
    y = np.arange(len(entries))[::-1]
    for yi, e in zip(y, entries):
        s = e["surface"]
        rel, ci = e["rel_pct"], e["ci_pct"]
        dep = e["decision"] == "deploy"
        col = P["green_3"] if dep else P["neutral"]
        edge = P["red_strong"] if e["cost"] else "black"
        ax.barh(yi, rel, height=0.62, color=col, edgecolor=edge,
                linewidth=2.2 if e["cost"] else 1.5, zorder=3)
        ax.plot([ci[0], ci[1]], [yi, yi], color=INK, lw=1.0, zorder=4)
        for cx in ci:
            ax.plot([cx, cx], [yi - 0.14, yi + 0.14], color=INK, lw=1.0,
                    zorder=4)
        value_label(ax, max(ci[1], rel), yi, f"{rel:.1f}" + ("*" if dep else ""),
                    dx=1.0)
        if not dep:
            mech, mcol = MECH[s]
            ax.text(40, yi, mech, va="center", ha="left", fontsize=7,
                    color=mcol)
        record("fig1", "e", s, e,
               "rgs_v3_2_abstain_summary.json + %s" % (
                   "etis_summary.json" if s == "etis_tie" else
                   "hek_n50_v4_summary.json" if s == "hek_n50_v4" else
                   "rgs_v3_1_%s.json" % s),
               "rows[surface=%s].test_rel_pct / test_ci95 / test_delta / "
               "test_p / test_significant / decision / frozen_selected_arm ; "
               "arms.random.mean_regret (arms.random_n for eTIS; "
               "primary_cluster_bootstrap.arms.random for HEK v4)" % s)
    ax.axvline(0, color=INK, lw=0.9, zorder=2)
    ax.axvline(10, color=P["red_strong"], lw=1.0, ls=":", zorder=2)
    ax.text(10.3, len(entries) - 0.45, "10% material", fontsize=7,
            color=P["red_strong"], va="top")
    ax.set_yticks(y)
    ax.set_yticklabels([LABEL_D[e["surface"]] for e in entries], fontsize=7.5)
    ax.set_ylim(-0.7, len(entries) - 0.3)
    ax.set_xlim(-8.5, 120)
    ax.set_xlabel("gated relative regret reduction vs RandomN (%) · frozen test, read-only")
    title_e = (f"{n_dep_sig}/{n_dep} significant vs RandomN · "
               f"{N_MAT}/{n_dep} material ≥10%")
    ax.set_title(title_e, fontsize=8.5, fontweight="bold", color=INK, pad=4)
    clean(ax)
    panel_label(ax, "e", dx=-0.145, dy=1.03)
    ax.legend(handles=[
        Patch(facecolor=P["green_3"], edgecolor="black", lw=1.0,
              label="deployed (sig., CI excl. 0)"),
        Patch(facecolor=P["neutral"], edgecolor="black", lw=1.0,
              label="abstain: intrinsic null"),
        Patch(facecolor=P["neutral"], edgecolor=P["red_strong"], linewidth=1.6,
              label="abstain: cost (sig. forgone)"),
    ], loc="upper right", fontsize=7, borderaxespad=0.4)
    PLOT["fig1"]["e"]["_order"] = [e["surface"] for e in entries]
    record("fig1", "e", "_summary", {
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
    record("fig1", "e", "_dual_headline", {
        "title": title_e,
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
    record("fig1", "e", "_strong_baseline_pointer", {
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
    fig.text(0.155, 0.004,
             "v3.2 dev-only abstain gate: exact hypergeometric tail recall (dual tie caliber, Bonferroni) + R²/ρ² ≥ 0.05 floor; thresholds\n"
             "frozen pre-registration (protocol 258ce315…). Retrospective gate-design ablation, non-blind; all test numbers read-only frozen.\n"
             "Cao deployed via EDL upgrade; legacy full-pool row excluded (S1: if counted → deployed null, 13/14). HEK row = frozen v4 (K=1000).\n"
             "Sensitivity S3: RBM20-v2 new split dev R²=0.149 → deployed but test null (dev→test composition drift; structural boundary).\n"
             f"{n_dep_sig}/{n_dep} is vs RandomN (weak baseline); sig. = frozen CI excludes 0. 10% material = internal anchor (weakest V10 positive 17.7%),\n"
             f"not an external standard. Strong baselines → Fig. 5 (retrospective): oracle match {len(GC['oracle_match'])}/12; sig. beats always-fallback {len(GC['fb_better'])}/12,\n"
             f"always-proxy {len(GC['px_better'])}/12 (eTIS); sig. worse than always-proxy {len(GC['px_worse'])}/12 (GB1, {GB1_COST_PP:.2f} pp); 4 faces sig. vs RandomN yet n.s. vs fallback.",
             fontsize=7, color=INK, va="bottom", ha="left", linespacing=1.35)
    save(fig, "Figure1_rgs_v3_multisurface", HERE)
    PLOT["fig1"]["_axes"] = axes_bboxes(fig)# ---------------------------------------------------------------- Figure 2
def fig2():
    apply_style()
    fig = plt.figure(figsize=(7.2, 6.0))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.0],
                          width_ratios=[1.15, 2.45],
                          left=0.085, right=0.985, top=0.94, bottom=0.10,
                          hspace=0.60, wspace=0.28)

    # ---- panel a: calibration hygiene negative control
    ax = fig.add_subplot(gs[0, 0])
    flawed = V1F["gate_selected_better_arm_count"]
    fixed = V1["gate_selected_better_arm_count"]
    ax.bar([0, 1], [flawed, fixed], width=0.5, zorder=3,
           color=[P["red_2"], P["blue_main"]], **BAR_EDGE)
    ax.text(0, flawed + 0.15, f"{flawed}/7", ha="center", fontsize=7.5,
            color=INK)
    ax.text(1, fixed + 0.15, f"{fixed}/7", ha="center", fontsize=7.5,
            color=INK)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["v1.0 leak\nfallback trained\non dev",
                        "v1.1 fixed\nfallback train-only"], fontsize=7)
    ax.set_ylabel("selected better arm (/7)")
    ax.set_ylim(0, 6.4)
    clean(ax)
    panel_label(ax, "a", dx=-0.20, dy=1.05)
    record("fig2", "a", "calibration_hygiene", {"flawed": flawed, "fixed": fixed},
           "rgs_v1_flawed_summary.json / rgs_v1_1_summary.json",
           "gate_selected_better_arm_count")

    # ---- panel b: four degeneracy mechanism cases (small multiples)
    gs_b = gs[0, 1].subgridspec(1, 4, wspace=0.30)
    cases = [
        ("rad51d_esm", "RAD51D", "id recall 0.172\n> ESM 0.151"),
        ("scenario_gfp", "GFP", "v3.0 over-conservative\non low-order dev"),
        ("rbm20_splice_esm", "RBM20 splice", "jitter 1e-12:\n12.94% → −2.41%"),
        ("gse304851_gck", "GCK full pool", "primary dev\nmax-tie 0.950"),
    ]
    for j, (s, title, note) in enumerate(cases):
        ax = fig.add_subplot(gs_b[0, j])
        ps = PS31[s]
        r31 = SURF31[s]
        r30 = SURF30.get(s)
        v1_rel = ps["arms"]["rgs_frozen"]["relative_regret_reduction_pct"]
        v1_sig = ps["contrasts"]["rgs_frozen_minus_random"]["significant"]
        v1_trust = AUD31["surfaces"][s]["frozen_gate_trusts"]
        frozen_arm = "blind_proxy" if v1_trust else "fallback"
        other = "fallback" if v1_trust else "blind_proxy"
        v1_better = ps["arms"][frozen_arm]["mean_regret"] < ps["arms"][other]["mean_regret"]
        v31_rel = r31["rgs_v31_rel_pct"]
        v31_sig = r31["significant_benefit"]
        v31_trust = r31["v31_trusts"]
        v31_better = r31["selected_better_arm"]
        artifact_v1 = (s == "rbm20_splice_esm")
        pts = []
        if artifact_v1:
            pts.append((0, v1_rel, False, v1_trust, v1_better, True))
        else:
            pts.append((0, v1_rel, v1_sig, v1_trust, v1_better, False))
        if r30 is not None:
            pts.append((1, r30["rgs_v3_rel_pct"], r30["significant_benefit"],
                        r30["v3_trusts"], r30["selected_better_arm"], False))
        pts.append((2, v31_rel, v31_sig, v31_trust, v31_better, False))
        for (xi, rel, sig, trust, better, art) in pts:
            col = P["blue_main"] if trust else P["blue_secondary"]
            if art:
                ax.plot(xi, rel, marker="X", ms=7, color=INK, zorder=5,
                        markerfacecolor=WHITE, markeredgecolor=P["red_strong"],
                        markeredgewidth=1.4)
            else:
                edge = P["red_strong"] if not better else col
                kw = sig_kwargs(col, sig, edge=edge, lw=1.4)
                ax.plot(xi, rel, marker="o", ms=6, zorder=5, **kw)
        letters = []
        for xi in range(3):
            match = [p for p in pts if p[0] == xi]
            letters.append(("T" if match[0][3] else "R") if match else "–")
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels([f"v1\n{letters[0]}", f"v3.0\n{letters[1]}",
                            f"v3.1\n{letters[2]}"], fontsize=7)
        vals = [p[1] for p in pts]
        lo = min(vals + [0])
        hi = max(vals)
        pad = max(2.0, 0.18 * (hi - lo))
        ax.set_ylim(lo - pad, hi + pad)
        ax.set_xlim(-0.55, 2.55)
        for (xi, rel, sig, trust, better, art) in pts:
            ax.text(xi, rel + pad * 0.10, f"{rel:.1f}", ha="center",
                    va="bottom", fontsize=7, color=INK, zorder=6)
        ax.set_title(title, fontsize=8, fontweight="bold", color=INK, pad=4)
        ax.text(0.5, -0.34, note, transform=ax.transAxes, fontsize=7,
                ha="center", va="top", color=INK, linespacing=1.2)
        if j == 0:
            ax.set_ylabel("gated rel. reduction (%)")
            panel_label(ax, "b", dx=-0.42, dy=1.10)
        clean(ax)
        record("fig2", "b", s, {
            "v1": {"rel_pct": v1_rel, "significant": v1_sig, "trusts": v1_trust,
                   "better_arm": v1_better, "artifact": artifact_v1},
            "v30": ({"rel_pct": r30["rgs_v3_rel_pct"],
                     "significant": r30["significant_benefit"],
                     "trusts": r30["v3_trusts"],
                     "better_arm": r30["selected_better_arm"]}
                    if r30 is not None else None),
            "v31": {"rel_pct": v31_rel, "significant": v31_sig,
                    "trusts": v31_trust, "better_arm": v31_better}},
            "rgs_v3_1_%s.json / rgs_v3_1_summary.json / rgs_v3_0_summary.json / "
            "rgs_v3_1_gate_audit.json" % s,
            "arms.rgs_frozen / rgs_v31 ; rows[surface] ; "
            "surfaces[surface].frozen_gate_trusts")
    s = "rbm20_splice_esm"
    pert = RBM["diagnostics"]["perturbation_table_raw_caliber"]
    record("fig2", "b", "rbm20_perturbation", {
        "jitter_0": pert["0.0"]["relative_regret_reduction_pct"],
        "jitter_1e-12": pert["1e-12"]["relative_regret_reduction_pct"],
        "tie_robust_rgs": RBM["arms"]["rgs"]["relative_regret_reduction_pct"],
        "p": RBM["contrasts"]["rgs_minus_random"]["p"]},
        "rbm20_splice_summary.json",
        "diagnostics.perturbation_table_raw_caliber ; arms.rgs ; "
        "contrasts.rgs_minus_random")
    g = AUD31["surfaces"]["rad51d_esm"]
    record("fig2", "b", "rad51d_dev_recall", {
        "primary": g["frozen_recall_primary"],
        "fallback": g["frozen_recall_fallback"]},
        "rgs_v3_1_gate_audit.json", "surfaces.rad51d_esm.frozen_recall_*")
    record("fig2", "b", "gck_max_tie", {
        "primary": SURF31["gse304851_gck"]["max_tie_frac_primary"]},
        "rgs_v3_1_summary.json", "rows[gse304851_gck].max_tie_frac_primary")

    # ---- panel c: coverage decomposition (stacked, print-safe edges)
    ax = fig.add_subplot(gs[1, 0])
    covs = [16, 32, 48, 64]
    width = 0.36
    cov_rec = {}
    for off, key in zip((-width / 2 - 0.02, width / 2 + 0.02),
                        ("defined_tcell_r1", "defined_tcell_r2")):
        means = COV["contexts"][key]["pool_means"]
        opp = [means[str(c)]["opportunity"] for c in covs]
        wit = [means[str(c)]["within_tail"] for c in covs]
        reg = [means[str(c)]["regret"] for c in covs]
        x = np.arange(4) + off
        ax.bar(x, opp, width, color=P["red_2"], zorder=3, **BAR_EDGE)
        ax.bar(x, wit, width, bottom=opp, color=P["blue_secondary"],
               zorder=3, **BAR_EDGE)
        for xi, rg in zip(x, reg):
            ax.text(xi, rg + 0.10, f"{rg:.2f}", ha="center", fontsize=7,
                    color=INK)
        cov_rec[key] = {"C": covs, "opportunity": opp, "within_tail": wit,
                        "regret": reg}
    c1 = COV["contexts"]["defined_tcell_r1"]["contrasts"]["regret_16_to_64"]
    c2 = COV["contexts"]["defined_tcell_r2"]["contrasts"]["regret_16_to_64"]
    o1 = COV["contexts"]["defined_tcell_r1"]["contrasts"]["opportunity_16_to_64"]
    ax.text(0.02, 1.03,
            f"net 16→64:\nr1 {c1['delta']:.2f} (n.s.)\n"
            f"r2 {c2['delta']:.2f} (p={c2['p_two_sided_sign']:.4f})\n"
            f"opp→0 (p={o1['p_two_sided_sign']:.4f})",
            transform=ax.transAxes, fontsize=7, va="bottom", color=INK,
            linespacing=1.3)
    ax.set_xticks(np.arange(4))
    ax.set_xticklabels([f"C={c}" for c in covs])
    ax.set_ylabel("mean regret (MRL)")
    ax.set_ylim(0, 6.4)
    ax.legend(handles=[Patch(color=P["red_2"], ec="black", lw=0.8,
                             label="opportunity"),
                       Patch(color=P["blue_secondary"], ec="black", lw=0.8,
                             label="within-tail")],
              loc="upper right", fontsize=7)
    clean(ax)
    panel_label(ax, "c", dx=-0.20, dy=1.05)
    record("fig2", "c", "coverage", cov_rec, "p2b_coverage_summary.json",
           "contexts.*.pool_means")
    record("fig2", "c", "contrasts", {
        "r1_net_delta": c1["delta"], "r1_net_p": c1["p_two_sided_sign"],
        "r2_net_delta": c2["delta"], "r2_net_p": c2["p_two_sided_sign"],
        "r1_opp_delta": o1["delta"], "r1_opp_p": o1["p_two_sided_sign"]},
        "p2b_coverage_summary.json",
        "contexts.*.contrasts.regret_16_to_64 / opportunity_16_to_64")

    # ---- panel d: signal ablation tail vs Spearman (v1 seven surfaces)
    ax = fig.add_subplot(gs[1, 1])
    order = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1",
             "ogden", "n50_hek293t_r1", "cao_pc3", "gse349290"]
    sig_rec = {}
    for i, s in enumerate(order):
        v = V1["surfaces"][s]
        t = 1 if v["gate"]["gate_trusts"] else 0
        sp = 1 if v["gate_spearman"]["trusts"] else 0
        dis = v["gate_spearman"]["disagrees_with_tail"]
        ax.plot([i, i], [t, sp], color=P["red_2"] if dis else GRID,
                lw=1.4 if dis else 1.0, zorder=2)
        ax.plot(i, t, marker="o", ms=6, zorder=4,
                **sig_kwargs(P["blue_main"], True))
        ax.plot(i, sp, marker="s", ms=5.5, zorder=5,
                markerfacecolor=WHITE, markeredgecolor=P["green_3"],
                markeredgewidth=1.4)
        sig_rec[s] = {"tail_trusts": bool(t), "spearman_trusts": bool(sp),
                      "disagrees": dis}
    v2_dis = [s for s, v in V2AUD["surfaces"].items()
              if v["gate_trusts"] != v["gate_spearman_trusts"]]
    ax.text(0.98, 0.97,
            f"v1: {V1['gate_signal_disagreements']}/7 disagreements\n"
            f"v2: {len(v2_dis)}/5 new surfaces disagree\n"
            "(" + ", ".join({"gse304851_gck": "GCK full pool",
                             "cao_pc3_upgrade": "Cao EDL",
                             "scenario_gb1": "GB1",
                             "scenario_gfp": "GFP",
                             "scenario_aav9": "AAV9"}[s] for s in v2_dis) + ")",
            transform=ax.transAxes, fontsize=7, va="top", ha="right",
            color=INK, linespacing=1.3)
    ax.set_xticks(range(len(order)))
    short_d = ["T-cell r1", "T-cell r2", "HepG2", "Ogden", "HEK N50",
               "Cao PC3", "GSE349290"]
    ax.set_xticklabels(short_d, fontsize=7, rotation=40, ha="right")
    ax.set_yticks([0, 1])
    ax.set_yticklabels(["reject", "trust"])
    ax.set_ylim(-0.4, 1.5)
    ax.set_ylabel("gate decision")
    ax.legend(handles=[
        Line2D([], [], marker="o", ms=5, ls="", color=P["blue_main"],
               label="tail-recall gate"),
        Line2D([], [], marker="s", ms=5, ls="", markerfacecolor=WHITE,
               markeredgecolor=P["green_3"], markeredgewidth=1.4,
               label="Spearman gate")], loc="lower left", fontsize=7)
    clean(ax)
    panel_label(ax, "d", dx=-0.10, dy=1.05)
    record("fig2", "d", "signal_ablation", sig_rec, "rgs_v1_1_summary.json",
           "surfaces.*.gate.gate_trusts / gate_spearman")
    record("fig2", "d", "v2_disagreements", v2_dis, "rgs_v2_gate_audit.json",
           "surfaces.*.gate_trusts vs gate_spearman_trusts")

    save(fig, "Figure2_ablations_degeneracy", HERE)
    PLOT["fig2"]["_axes"] = axes_bboxes(fig)# ---------------------------------------------------------------- Figure 3
def fig3():
    apply_style()
    fig = plt.figure(figsize=(7.2, 9.9))
    gs = fig.add_gridspec(4, 2, height_ratios=[1.0, 1.0, 0.95, 0.95],
                          left=0.18, right=0.985, top=0.955, bottom=0.10,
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
        draw_ci(ax, rel, ci, yi + 0.22, P["blue_main"], True, ms=6, lw=1.2,
                cap=0.08)
        ax.plot([rel, rel35], [yi + 0.22, yi - 0.06], color=GRID, lw=1.0,
                zorder=3)
        draw_ci(ax, rel35, ci35, yi - 0.06, P["green_3"], False, ms=5.5,
                lw=1.1, cap=0.08)
        ax.plot(fb, yi - 0.28, marker="D", ms=5, zorder=4,
                markerfacecolor=WHITE, markeredgecolor=P["neutral_mid"],
                markeredgewidth=1.2)
        value_label(ax, max(ci[1], rel), yi + 0.22,
                    f"{rel:.2f}%  p={r['rgs_v31_p']:.4f}", dx=0.7)
        value_label(ax, max(ci35[1], rel35), yi - 0.06,
                    f"{rel35:.2f}% (35M)", dx=0.7)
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
    ax.axvline(0, color=INK, lw=0.9, zorder=2)
    ax.axvline(10, color=P["red_strong"], lw=1.0, ls=":", zorder=2)
    ax.set_yticks(y)
    ax.set_yticklabels([LABEL[s] for s in ext], fontsize=7.5)
    ax.set_ylim(-0.6, 3.15)
    ax.set_xlim(-7, 58)
    pps = " / ".join(f"{r['paired_p']:.3f}" for r in SCALE["rows"])
    ax.set_xlabel("relative regret reduction vs RandomN (%)\n"
                  "8M = pre-registered headline; 35M = paired ablation (non-blind)\n"
                  "diamond = one-hot fallback (degenerate); 35M−8M paired Δ n.s. "
                  f"(p={pps})", fontsize=7.5)
    ax.legend(handles=[
        Line2D([], [], marker="o", ms=5, ls="", color=P["blue_main"],
               label="gated ESM2 8M (significant)"),
        Line2D([], [], marker="o", ms=5, ls="", markerfacecolor=WHITE,
               markeredgecolor=P["green_3"], markeredgewidth=1.3,
               label="ESM2 35M paired (hollow)")],
        loc="upper right", ncol=1, fontsize=7, borderaxespad=0.3)
    clean(ax)
    panel_label(ax, "a", dx=-0.24, dy=1.05)

    # ---- panel b: GSE349290 gate correctly declines
    ax = fig.add_subplot(gs[0, 1])
    g = GSE["gate"]
    pr, rr = g["proxy_tail_recall"], g["ridge_tail_recall"]
    ax.bar([0, 1], [pr, rr], width=0.5, zorder=3,
           color=[P["red_2"], P["blue_main"]], **BAR_EDGE)
    ax.text(0, pr + 0.006, f"{pr:.3f}", ha="center", fontsize=7.5, color=INK)
    ax.text(1, rr + 0.006, f"{rr:.3f}", ha="center", fontsize=7.5, color=INK)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["frozen proxy", "additive fallback"], fontsize=7)
    ax.set_ylabel("dev top-decile tail recall")
    ax.set_ylim(0, 0.30)
    blind = GSE["arms"]["blind_frozen_bon"]
    rgs = GSE["arms"]["rgs"]
    pb = GSE["contrasts"]["blind_frozen_minus_random"]["p_two_sided_sign"]
    pg = GSE["contrasts"]["rgs_minus_random"]["p_two_sided_sign"]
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

    # ---- panel c: Cao architecture ladder (dot-interval)
    ax = fig.add_subplot(gs[1, 0])
    rungs = [
        ("frozen proxy\n(independent PC3)", CAOI["primary"], False),
        ("transformer-MSE\n(gene-isolated)", CAO["arms"]["transformer_mse"], None),
        ("transformer-EDL\n(gene-isolated)", CAO["arms"]["transformer_edl"],
         CAO["contrasts"]["transformer_edl_minus_random"]["significant"]),
    ]
    y = np.arange(len(rungs))[::-1]
    for yi, (lab, arm, sig) in zip(y, rungs):
        rel = arm["relative_regret_reduction_pct"]
        if sig is None:
            ax.plot(rel, yi, marker="o", ms=6, zorder=4,
                    markerfacecolor=WHITE, markeredgecolor=P["neutral_mid"],
                    markeredgewidth=1.3)
        else:
            col = P["blue_main"] if sig else P["blue_secondary"]
            ax.plot(rel, yi, marker="o", ms=6, zorder=4,
                    **sig_kwargs(col, sig))
        value_label(ax, rel, yi, f"{rel:.2f}%", dx=0.25)
    p_frozen = CAOI["primary"]["p_two_sided_sign"]
    p_edl = CAO["contrasts"]["transformer_edl_minus_random"]["p_two_sided_sign"]
    ax.text(3.7, 2.0, f"p={p_frozen:.3f}", fontsize=7, color=INK, va="center")
    ax.text(4.6, 0.45, f"p={p_edl:.3f} (significant)", fontsize=7, color=INK,
            va="center")
    ax.axvline(10, color=P["red_strong"], lw=1.0, ls="--", zorder=2)
    ax.text(10.2, 2.55, "10% material\nthreshold", fontsize=7,
            color=P["red_strong"], va="top")
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rungs], fontsize=7)
    ax.set_ylim(-0.85, 2.6)
    ax.set_xlim(-0.6, 13.5)
    ax.set_xlabel("relative regret reduction vs RandomN (%)")
    ax.text(0.99, 0.03,
            "rung 1: independent pool n=14,269; rungs 2–3: gene-isolated n=2,138\n"
            "different estimands; no architecture crosses 10%",
            transform=ax.transAxes, fontsize=7, ha="right", va="bottom",
            color=INK, linespacing=1.25)
    clean(ax)
    panel_label(ax, "c", dx=-0.30, dy=1.05)
    record("fig3", "c", "cao_ladder", {
        "frozen_rel_pct": CAOI["primary"]["relative_regret_reduction_pct"],
        "frozen_p": p_frozen,
        "mse_rel_pct": CAO["arms"]["transformer_mse"]["relative_regret_reduction_pct"],
        "edl_rel_pct": CAO["arms"]["transformer_edl"]["relative_regret_reduction_pct"],
        "edl_p": p_edl,
        "edl_significant": CAO["contrasts"]["transformer_edl_minus_random"]["significant"],
        "threshold": 10.0},
        "independent_cao_pc3_summary.json / p1c_architecture_cao_summary.json",
        "primary / arms.transformer_* / contrasts.transformer_edl_minus_random")

    # ---- panel d: HEK N50 data volume x benefit
    ax = fig.add_subplot(gs[1, 1])
    sizes = [1024, 65536]
    R2 = HEK2["primary_cluster_bootstrap"]["arms"]["random"]["mean_regret"]
    R3 = HEK3["primary_cluster_bootstrap"]["arms"]["random"]["mean_regret"]
    g2 = HEK2["primary_cluster_bootstrap"]["arms"]["rgs_v2"]["relative_regret_reduction_pct"]
    g3 = HEK3["primary_cluster_bootstrap"]["arms"]["rgs_v3"]["relative_regret_reduction_pct"]
    c2 = HEK2["primary_cluster_bootstrap"]["arms"]["cnn_trainonly"]["relative_regret_reduction_pct"]
    c3 = HEK3["primary_cluster_bootstrap"]["arms"]["cnn_trainonly"]["relative_regret_reduction_pct"]
    cg2 = HEK2["primary_cluster_bootstrap"]["contrasts"]["cnn_trainonly_minus_random"]
    cg3 = HEK3["primary_cluster_bootstrap"]["contrasts"]["cnn_trainonly_minus_random"]
    gg2 = HEK2["primary_cluster_bootstrap"]["contrasts"]["rgs_v2_minus_random"]
    gg3 = HEK3["primary_cluster_bootstrap"]["contrasts"]["rgs_v3_minus_random"]
    x = np.log2(sizes)
    ax.plot(x, [g2, g3], color=GRID, lw=1.0, ls="--", zorder=2)
    ax.plot(x, [c2, c3], color=GRID, lw=1.0, ls="--", zorder=2)
    for xi, rel, con, R, col in [
            (x[0], g2, gg2, R2, P["blue_main"]),
            (x[1], g3, gg3, R3, P["blue_main"]),
            (x[0], c2, cg2, R2, P["green_3"]),
            (x[1], c3, cg3, R3, P["green_3"])]:
        ci = rel_ci_pct(con["ci95"], R)
        ms = 7.5 if col == P["blue_main"] else 4.5
        ax.errorbar(xi, rel, yerr=[[rel - ci[0]], [ci[1] - rel]],
                    fmt="o", ms=ms, capsize=2.5, lw=1.1, ecolor=col, zorder=4,
                    **sig_kwargs(col, con["significant"]))
    ax.text(x[0], c2 + 1.6, f"{c2:.2f}% (p={cg2['p']:.3f})",
            fontsize=7, color=INK, ha="center")
    ax.text(x[1] + 0.6, g3 - 2.6, f"{g3:.2f}% (p={gg3['p']:.3f}, n.s.)",
            fontsize=7, color=INK, ha="right")
    w2 = gg2["ci95"][1] - gg2["ci95"][0]
    w3 = gg3["ci95"][1] - gg3["ci95"][0]
    cnn_range = HEKH["between_pool_rel_reduction_range_pct"]["cnn_trainonly"]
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
        Line2D([], [], marker="o", ms=5, ls="", color=P["blue_main"],
               label="gated policy (rgs)"),
        Line2D([], [], marker="o", ms=5, ls="", color=P["green_3"],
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
        "hek_n50_v2_summary.json / hek_n50_v3_summary.json / "
        "hek_n50_v3_pool_heterogeneity.json",
        "primary_cluster_bootstrap.arms / contrasts ; "
        "between_pool_rel_reduction_range_pct")

    # ---- panel e: eTIS quasi-prospective boundary (library1)
    ax = fig.add_subplot(gs[2, :])
    R = ETIS["arms"]["random_n"]["mean_regret"]
    cb = ETIS["contrasts"]["blind_frozen_minus_random"]
    cr = ETIS["contrasts"]["rgs_minus_random"]
    rel_b = ETIS["arms"]["blind_frozen_bon"]["relative_regret_reduction_pct"]
    rel_r = ETIS["arms"]["rgs"]["relative_regret_reduction_pct"]
    ci_b = rel_ci_pct(cb["ci95"], R)
    ci_r = rel_ci_pct(cr["ci95"], R)
    yb, yr = 0.32, -0.32
    draw_ci(ax, rel_b, ci_b, yb, P["red_2"], cb["significant"], ms=6, lw=1.2,
            cap=0.09)
    draw_ci(ax, rel_r, ci_r, yr, P["blue_main"], cr["significant"], ms=6,
            lw=1.2, cap=0.09)
    ax.text(rel_b, yb + 0.17,
            f"{rel_b:.2f}% (p={cb['p_two_sided_sign']:.3f}, n.s.)",
            ha="center", fontsize=7, color=INK)
    ax.text(rel_r, yr - 0.20,
            f"{rel_r:.2f}% (p={cr['p_two_sided_sign']:.4f})",
            ha="center", fontsize=7, color=INK)
    ax.add_patch(FancyArrowPatch((rel_b, yb - 0.13), (rel_r, yr + 0.13),
                 connectionstyle="arc3,rad=-0.12", arrowstyle="-|>",
                 mutation_scale=10, lw=1.2, color=P["red_strong"], zorder=5))
    ax.text(10, 0.62, "RGS v3.1 + CTC v2 reject proxy", fontsize=7,
            color=P["red_strong"], ha="center")
    ax.axvline(0, color=INK, lw=0.9, zorder=2)
    ax.axvline(10, color=P["red_strong"], lw=1.0, ls=":", zorder=2)
    ax.text(20, -0.62, "10% material", fontsize=7, color=P["red_strong"])
    gd = ETIS_GATE["dev_tail_recall"]
    proto_txt = json.dumps(ETIS_PROTO)
    eta2 = float(re.search(r"eta2 suffix30 = ([0-9.]+)", proto_txt).group(1))
    ceil_pct = float(re.search(r"\(([0-9.]+)% of eligible rows",
                               proto_txt).group(1))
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
    ax.set_yticklabels(["MRL CNN (proxy)", "4-mer ridge (fallback)"],
                       fontsize=7.5)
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
        "sub6_spearman": {k: v["spearman"]
                          for k, v in ETIS_SUB6["per_cell"].items()},
        "cnn_pointbiserial_ceiling_test": ETIS_BOUND["test"]["cnn_pointbiserial_ceiling"],
        "jitter_ridge_1e-12": ETIS["jitter_point_sensitivity"]["ridge"]["rel_pct_jitter_1e-12"]},
        "etis_summary.json / etis_gate_audit.json / etis_ctc_audit.json / "
        "etis_frozen_protocol.json / etis_secondary_sub6.json / "
        "etis_boundary_diagnosis.json",
        "arms.blind_frozen_bon / arms.rgs / arms.random_n ; contrasts ; "
        "gate.dev_tail_recall ; ctc.cnn.t / ctc.ridge.t ; "
        "four_question_audit (eta2 suffix30, 62.3% ceiling) ; "
        "jitter_point_sensitivity ; secondary_sub6.shared_n / per_cell.spearman")

    # ---- panel f: NEW analysis-prospective surface (library4-sub1)
    ax = fig.add_subplot(gs[3, :])
    Rp = PROSP["arms"]["random_n"]["mean_regret"]
    cp = PROSP["contrasts"]["cnn_minus_random"]
    cg = PROSP["contrasts"]["gated_minus_random"]
    rel_c = PROSP["arms"]["cnn"]["relative_regret_reduction_pct"]
    rel_g = PROSP["arms"]["gated"]["relative_regret_reduction_pct"]
    ci_c = rel_ci_pct(cp["ci95"], Rp)
    ci_g = rel_ci_pct(cg["ci95"], Rp)
    yb, yr = 0.32, -0.32
    draw_ci(ax, rel_c, ci_c, yb, P["red_2"], cp["significant"], ms=6, lw=1.2,
            cap=0.09)
    draw_ci(ax, rel_g, ci_g, yr, P["blue_main"], cg["significant"], ms=6,
            lw=1.2, cap=0.09)
    ax.text(rel_c, yb + 0.17,
            f"{rel_c:.2f}% (p={cp['p_two_sided_sign']:.3f}, n.s.)",
            ha="center", fontsize=7, color=INK)
    ax.text(rel_g, yr - 0.20,
            f"+{rel_g:.2f}% (p={cg['p_two_sided_sign']:.4f})",
            ha="center", fontsize=7, color=INK)
    ax.add_patch(FancyArrowPatch((rel_c, yb - 0.13), (rel_g, yr + 0.13),
                 connectionstyle="arc3,rad=-0.12", arrowstyle="-|>",
                 mutation_scale=10, lw=1.2, color=P["red_strong"], zorder=5))
    ax.text(0.015, 0.985,
            "NEW analysis-prospective · eTIS HEK library4-sub1",
            transform=ax.transAxes, fontsize=8, fontweight="bold",
            color=INK, ha="left", va="top",
            bbox=dict(boxstyle="round,pad=0.3", fc=WHITE,
                      ec=P["highlight"], lw=1.6))
    ax.text(0.015, 0.46, "gate + CTC v2.1 reject CNN\n"
            f"($t_p$={PROSP['ctc']['cnn']['t']} > $t_f$={PROSP['ctc']['ridge']['t']})",
            transform=ax.transAxes, fontsize=7, color=P["red_strong"],
            ha="left", va="center", linespacing=1.3)
    ax.axvline(0, color=INK, lw=0.9, zorder=2)
    ax.axvline(10, color=P["red_strong"], lw=1.0, ls=":", zorder=2)
    gdp = PROSP["gate"]["dev_tail_recall_guard_caliber"]
    ax.text(0.015, 0.02,
            f"dev recall {gdp['cnn']:.3f} (CNN) < {gdp['ridge']:.3f} (ridge); "
            f"ridge ρ²={PROSP['gate']['arm_dev_stats']['ridge']['rho2']:.3f}; "
            f"n_test={PROSP['n_test']}; selected arm = ridge",
            transform=ax.transAxes, fontsize=7, ha="left", va="bottom",
            color=INK, linespacing=1.3)
    ax.text(0.985, 0.985,
            "analysis-prospective: protocol frozen before label access; first\n"
            "evaluation, test once, no post-test tuning. Same TIE endpoint family\n"
            "(RiboScan GFP), non-blind; labels public 2026-05-13, downloaded\n"
            "2026-12-01 before freeze → NOT publication-prospective.",
            transform=ax.transAxes, fontsize=7, ha="right", va="top",
            color=INK, linespacing=1.3)
    ax.set_yticks([yb, yr])
    ax.set_yticklabels(["MRL CNN (proxy)", "ridge (gated, deployed)"],
                       fontsize=7.5)
    ax.set_ylim(-0.95, 1.12)
    lo = min(ci_c[0], ci_g[0], rel_c) - 6
    hi = max(ci_c[1], ci_g[1], rel_g) + 16
    ax.set_xlim(lo, hi)
    ax.set_xlabel("relative regret reduction vs RandomN (%) · eTIS HEK "
                  "library4-sub1, analysis-prospective (protocol cec621f9…)")
    clean(ax)
    panel_label(ax, "f", dx=-0.045, dy=1.02)
    record("fig3", "f", "prospective_sub1", {
        "surface": PROSP["surface"],
        "cnn_rel_pct": rel_c, "cnn_ci_pct": ci_c,
        "cnn_delta_ci95": cp["ci95"], "cnn_p": cp["p_two_sided_sign"],
        "cnn_significant": cp["significant"],
        "gated_rel_pct": rel_g, "gated_ci_pct": ci_g,
        "gated_delta_ci95": cg["ci95"], "gated_p": cg["p_two_sided_sign"],
        "gated_significant": cg["significant"],
        "random_regret": Rp,
        "gated_equals_ridge": rel_g == PROSP["arms"]["ridge"]["relative_regret_reduction_pct"],
        "dev_recall_cnn": gdp["cnn"], "dev_recall_ridge": gdp["ridge"],
        "ridge_rho2": PROSP["gate"]["arm_dev_stats"]["ridge"]["rho2"],
        "ctc_t_cnn": PROSP["ctc"]["cnn"]["t"],
        "ctc_t_ridge": PROSP["ctc"]["ridge"]["t"],
        "ctc_trusts_primary": PROSP["ctc"]["trusts_primary"],
        "gate_decision": PROSP["gate"]["decision"],
        "selected_arm": PROSP["gate"]["selected_arm"],
        "selected_better_arm": PROSP["selected_better_arm_mechanical"],
        "n_test": PROSP["n_test"],
        "gated_material_S1": PROSP["gated_material_S1"],
        "protocol_sha256": PROSP["protocol_sha256"],
        "prospective_disclosure": PROSP["prospective_disclosure"]},
        ".pool_staging/prospective_firsteval_staging/results/summary.json",
        "arms.cnn / gated / ridge / random_n ; contrasts.cnn_minus_random / "
        "gated_minus_random ; gate.dev_tail_recall_guard_caliber / "
        "arm_dev_stats.ridge.rho2 / decision / selected_arm ; ctc.cnn.t / "
        "ctc.ridge.t / trusts_primary ; n_test ; gated_material_S1 ; "
        "protocol_sha256 ; prospective_disclosure")

    # ---- figure-level footnote: RBM20 splice 35M final boundary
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
    fig.text(0.16, 0.012,
             f"RBM20 splice, final 35M attempt on both frozen splits (non-blind, third evaluation): null both — "
             f"v1 {rel1:.2f}% (p={p1:.3f}), v2 {rel2:.2f}% (p={p2:.3f});\n"
             f"test R² {r21:+.3f} / {r22:+.3f} → intrinsic boundary confirmed; pre-registered stop rule, no further representation attempts.\n"
             "Panel f disclosures: same TIE family / non-blind / labels downloaded before freeze (details in the frozen summary).",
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
    PLOT["fig3"]["_axes"] = axes_bboxes(fig)# ---------------------------------------------------------------- Figure 4
def fig4():
    apply_style()
    fig = plt.figure(figsize=(7.2, 6.4))
    gs = fig.add_gridspec(2, 2, left=0.09, right=0.985, top=0.94, bottom=0.09,
                          hspace=0.55, wspace=0.28)

    # ---- panel a: t_primary vs t_fallback, 20 surfaces (19 + new sub1)
    ax = fig.add_subplot(gs[0, 0])
    pts = []
    for r in CTC2["rows"]:
        s = r["surface"]
        deg = SURF31[s]["deg_primary"] or SURF31[s]["deg_fallback"]
        pts.append({"surface": s, "tp": r["t_primary"], "tf": r["t_fallback"],
                    "trusts": r["ctc_trusts"],
                    "better": r["selected_better_arm"], "deg": deg,
                    "family": "v1_seven"})
    for r in CTCE["rows"]:
        s = r["surface"]
        dp = r["degeneracy"]["primary"]["dev"]["class"]
        df = r["degeneracy"]["fallback"]["dev"]["class"]
        deg = dp in ("degenerate", "layered") or df in ("degenerate", "layered")
        pts.append({"surface": s, "tp": r["t_primary"], "tf": r["t_fallback"],
                    "trusts": r["ctc_v2_trusts"],
                    "better": r["selected_better_arm_mechanical"], "deg": deg,
                    "family": r["family"]})
    etis_ctc_better = (ETIS["mechanical_better_arm"]
                       == ("cnn" if ETIS_CTC["trusts_primary"] else "ridge"))
    pts.append({"surface": "etis", "tp": ETIS_CTC["cnn"]["t"],
                "tf": ETIS_CTC["ridge"]["t"],
                "trusts": ETIS_CTC["trusts_primary"],
                "better": etis_ctc_better,
                "deg": (ETIS_GATE["degeneracy"]["cnn"]["degenerate"]
                        or ETIS_GATE["degeneracy"]["ridge"]["degenerate"]),
                "family": "etis_quasiprospective"})
    prosp_ctc_better = (PROSP["mechanical_better_arm"]
                        == ("cnn" if PROSP["ctc"]["trusts_primary"] else "ridge"))
    pts.append({"surface": "etis_hek_library4_sub1",
                "tp": PROSP["ctc"]["cnn"]["t"],
                "tf": PROSP["ctc"]["ridge"]["t"],
                "trusts": PROSP["ctc"]["trusts_primary"],
                "better": prosp_ctc_better,
                "deg": (PROSP["gate"]["degeneracy"]["cnn"]["degenerate"]
                        or PROSP["gate"]["degeneracy"]["ridge"]["degenerate"]),
                "family": "analysis_prospective"})
    lims = [150, 6200]
    ax.add_patch(Rectangle((lims[0], lims[0]), lims[1] - lims[0],
                 lims[1] - lims[0], fc=P["red_1"], alpha=0.35, zorder=0))
    ax.plot(lims, lims, color=INK, lw=1.0, ls="--", zorder=2)
    ax.fill_between(lims, lims, lims[1], color=P["blue_main"], alpha=0.06,
                    zorder=0)
    for p in pts:
        edge = P["red_2"] if p["deg"] else (
            P["blue_main"] if p["better"] else P["neutral_mid"])
        kw = sig_kwargs(P["blue_main"], p["better"], edge=edge, lw=1.5)
        ax.plot(p["tp"], p["tf"], marker="o", ms=5.5, zorder=4, **kw)
    annotate = {
        "ogden": (1.15, 0.80), "rad51d_esm": (1.12, 0.86),
        "cao_pc3": (1.10, 0.88), "gse349290": (0.62, 1.14),
        "scenario_aav9": (1.10, 0.90), "scenario_gfp": (1.12, 0.88),
        "rbm20_loc": (0.52, 1.0), "etis": (1.16, 0.80),
        "etis_hek_library4_sub1": (1.16, 0.80),
    }
    short = {"ogden": "Ogden", "rad51d_esm": "RAD51D", "cao_pc3": "Cao PC3",
             "gse349290": "GSE349290", "scenario_aav9": "AAV9",
             "scenario_gfp": "GFP", "rbm20_loc": "RBM20 loc", "etis": "eTIS",
             "etis_hek_library4_sub1": "eTIS sub1 (new)"}
    for p in pts:
        if p["surface"] in annotate:
            fx, fy = annotate[p["surface"]]
            ax.text(p["tp"] * fx, p["tf"] * fy, short[p["surface"]],
                    fontsize=7, color=INK, ha="left", va="center")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*lims)
    ax.set_ylim(*lims)
    ax.set_xlabel("$t_{primary}$ (dev elite-rank certificate) · 20 surfaces")
    ax.set_ylabel("$t_{fallback}$")
    ax.text(0.98, 0.02,
            "trust iff $t_p \\leq t_f$ · per-arm α/2=0.05\n"
            "coverage $\\geq$0.9 (union bound)\n"
            "blue tint: trust region · red tint: reject region",
            transform=ax.transAxes, fontsize=7, ha="right", va="bottom",
            color=INK, linespacing=1.3)
    ax.legend(handles=[
        Line2D([], [], marker="o", ms=5, ls="", **sig_kwargs(P["blue_main"], True),
               label="better arm selected (filled)"),
        Line2D([], [], marker="o", ms=5, ls="",
               **sig_kwargs(P["blue_main"], False, edge=P["neutral_mid"]),
               label="not better (hollow)"),
        Line2D([], [], marker="o", ms=5, ls="", markerfacecolor=WHITE,
               markeredgecolor=P["red_2"], markeredgewidth=1.5,
               label="degenerate/layered arm")],
        loc="upper left", fontsize=7)
    clean(ax)
    panel_label(ax, "a", dx=-0.18, dy=1.05)
    record("fig4", "a", "certificates", pts,
           "ctc_gate_v2_summary.json / ctc_v2_extended_summary.json / "
           "rgs_v3_1_summary.json / etis_ctc_audit.json / etis_gate_audit.json / "
           "etis_summary.json / prospective_firsteval_staging/results/summary.json",
           "rows.t_primary / t_fallback / trusts / selected_better_arm ; "
           "degeneracy ; etis ctc.cnn.t / ctc.ridge.t / trusts_primary ; "
           "mechanical_better_arm ; prospective ctc.cnn.t / ctc.ridge.t / "
           "trusts_primary / gate.degeneracy / mechanical_better_arm")

    # ---- panel b: correct-arm counts, 13 shared surfaces (12 + eTIS)
    ax = fig.add_subplot(gs[0, 1])
    rgs12 = V1["gate_selected_better_arm_count"] + V2["v2_gate_selected_better_arm_count"]
    ctcv1_7 = CTC2["v1_selected_better_arm_count"]
    ctcv1_v2five = 0
    for r in CTCE["rows"]:
        if r["family"] != "v2_multisurface":
            continue
        trust_v1 = r["t_primary_v1_recomputed"] <= r["t_fallback_v1_recomputed"]
        sel = "primary" if trust_v1 else "fallback"
        if sel == r["mechanical_better_arm"]:
            ctcv1_v2five += 1
    ctcv1_12 = ctcv1_7 + ctcv1_v2five
    ctcv2_7 = CTC2["selected_better_arm_count"]
    ctcv2_v2five = sum(r["selected_better_arm_mechanical"] for r in CTCE["rows"]
                       if r["family"] == "v2_multisurface")
    ctcv2_12 = ctcv2_7 + ctcv2_v2five
    rgs13 = rgs12 + int(ETIS_ROW["selected_better_arm"])
    ctcv2_13 = ctcv2_12 + int(etis_ctc_better)
    methods = ["RGS\n(v1+v2+eTIS)", "CTC v1\n(α=0.1/arm)", "CTC v2\n(α/2/arm)"]
    counts = [rgs13, ctcv1_12, ctcv2_13]
    dens = [13, 12, 13]
    cols = [P["blue_secondary"], P["neutral"], P["blue_main"]]
    ax.bar(range(3), counts, width=0.5, color=cols, zorder=3, **BAR_EDGE)
    for i, (c, d) in enumerate(zip(counts, dens)):
        ax.text(i, c + 0.3, f"{c}/{d}", ha="center", fontsize=7.5, color=INK)
    ax.axhline(13, color=GRID, lw=0.9, ls=":", zorder=2)
    ax.set_xticks(range(3))
    ax.set_xticklabels(methods, fontsize=7)
    ax.set_ylabel("selected better arm (count)")
    ax.set_ylim(0, 20.5)
    esm_rows = [r for r in CTCE["rows"] if r["family"] != "v2_multisurface"]
    esm_trust_esm = sum(r["ctc_v2_trusts"] for r in esm_rows)
    esm_sound = sum(r["decision_quality_class"] == "structurally_sound"
                    for r in esm_rows)
    p5 = CTCE["predictions"]["P5_mc_immunity"]["observed"]
    v31_sig, v31_cor, v31_sigbetter = v31_17_counts()
    ax.text(0.02, 0.97,
            "13 shared surfaces (12 frozen + eTIS);\n"
            "CTC v1 not run on eTIS (denominator 12)\n"
            f"6 ESM surfaces: CTC v2 trusts ESM {esm_trust_esm}/6,\n"
            f"structurally sound {esm_sound}/6\n"
            f"RGS v3.1 (17): {v31_sig} significant, "
            f"{v31_sigbetter} significant & correct\n"
            "P5 absolute immunity falsified:\n"
            f"MC P = {p5['rad51d_esm']:.2f} / {p5['rbm20_splice']:.4f} / {p5['rbm20_loc']:.2f}",
            transform=ax.transAxes, fontsize=7, va="top", color=INK,
            linespacing=1.2)
    clean(ax)
    panel_label(ax, "b", dx=-0.20, dy=1.05)
    record("fig4", "b", "counts", {
        "rgs13": rgs13, "ctcv1_12": ctcv1_12, "ctcv2_13": ctcv2_13,
        "denominators": dens,
        "ctcv1_7": ctcv1_7, "ctcv1_v2five": ctcv1_v2five,
        "ctcv2_7": ctcv2_7, "ctcv2_v2five": ctcv2_v2five,
        "etis_ctc_better": etis_ctc_better,
        "esm_trust_esm": esm_trust_esm, "esm_sound": esm_sound,
        "p5_observed": p5,
        "v31_sig": v31_sig, "v31_sigbetter": v31_sigbetter},
        "rgs_v1_1_summary.json / rgs_v2_summary.json / ctc_gate_v2_summary.json / "
        "ctc_v2_extended_summary.json / rgs_v3_1_summary.json / "
        "etis_ctc_audit.json / etis_summary.json",
        "gate_selected_better_arm_count ; v1_selected_better_arm_count ; rows ; "
        "predictions.P5 ; etis trusts_primary + mechanical_better_arm")

    # ---- panel c: study-level association (semantic colors + dashed fit)
    ax = fig.add_subplot(gs[1, 0])
    rows = STUDY["study_rows"]
    xs = [r["tail_recall_decile"] for r in rows]
    ys = [r["relative_regret_reduction_pct"] for r in rows]
    for r in rows:
        rel = r["relative_regret_reduction_pct"]
        col = (P["blue_main"] if rel >= 10 else
               P["red_strong"] if rel < 0 else P["neutral_mid"])
        ax.plot(r["tail_recall_decile"], rel, marker="o", ms=6, ls="",
                zorder=4, color=col, markeredgecolor="black",
                markeredgewidth=0.8)
    coef = np.polyfit(xs, ys, 1)
    xf = np.linspace(min(xs) - 0.02, max(xs) + 0.02, 50)
    ax.plot(xf, np.polyval(coef, xf), color=INK, lw=1.0, ls="--", zorder=3)
    ax.axhline(0, color=GRID, lw=0.9, ls=":", zorder=2)
    ax.text(0.03, 0.97,
            f"ρ = {STUDY['rho_tail']:.3f}, p = {STUDY['p_tail']:.5f}\n"
            f"n = {STUDY['n_studies']} studies (pseudo-replication removed)",
            transform=ax.transAxes, fontsize=7, va="top", color=INK,
            linespacing=1.3)
    lab = {"GFP": "GFP", "AAV9 production": "AAV9",
           "mRNA stability": "mRNA stability", "Ogden AAV2 tropism": "Ogden"}
    for r in rows:
        if r["study"] in lab:
            ax.text(r["tail_recall_decile"] + 0.012,
                    r["relative_regret_reduction_pct"] + 2.0, lab[r["study"]],
                    fontsize=7, color=INK)
    ax.set_xlabel("study-level tail recall (top decile)")
    ax.set_ylabel("relative regret reduction (%)")
    ax.set_xlim(-0.05, 0.78)
    ax.set_ylim(-48, 100)
    clean(ax)
    panel_label(ax, "c", dx=-0.18, dy=1.05)
    record("fig4", "c", "study_association", {
        "rows": rows, "rho_tail": STUDY["rho_tail"],
        "p_tail": STUDY["p_tail"],
        "n_studies": STUDY["n_studies"], "ols_coef": list(coef)},
        "study_level_summary.json", "study_rows / rho_tail / p_tail / n_studies")

    # ---- panel d: certificate semantics schematic (protocol illustration)
    ax = fig.add_subplot(gs[1, 1])
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")
    n = 20
    t = 8
    x0, x1 = 0.6, 9.4
    ybar = 7.6
    w = (x1 - x0) / n
    ax.add_patch(Rectangle((x0, ybar - 0.35), t * w, 0.7,
                 fc=P["blue_main"], alpha=0.15, ec="none", zorder=1))
    for i in range(n):
        ax.add_patch(Rectangle((x0 + i * w, ybar - 0.35), w, 0.7,
                     fc="none", ec=GRID, lw=0.6, zorder=2))
    elite_ranks = [2, 5, 9, 14]
    for er in elite_ranks:
        ax.plot(x0 + (er - 0.5) * w, ybar, marker="o", ms=5,
                color=P["green_3"], zorder=3, markeredgecolor="black",
                markeredgewidth=0.6)
    ax.plot(x0 + (11 - 0.5) * w, ybar + 0.85, marker="v", ms=6,
            color=P["red_strong"], zorder=3)
    ax.annotate("", xy=(x0 + (11 - 0.5) * w, ybar + 0.4),
                xytext=(x0 + (11 - 0.5) * w, ybar + 0.8),
                arrowprops=dict(arrowstyle="-|>", color=P["red_strong"],
                                lw=1.1))
    ax.text(x0 + t * w / 2, ybar + 0.62, "top-$t$ prefix (certified)",
            ha="center", fontsize=7, color=P["blue_main"])
    ax.text(x1, ybar + 0.62, "score rank →", ha="right", fontsize=7,
            color=INK)
    ax.text(x0 + (11 - 0.5) * w, ybar + 1.75, "new elite member",
            ha="center", fontsize=7, color=P["red_strong"])
    ax.text(x0, ybar - 0.75, "green: true elite (top-$k$ labels)",
            fontsize=7, color=INK)
    ax.text(0.6, 5.9,
            "dev: $t$ = $q$-th smallest elite rank, "
            "$q=\\lceil(m+1)(1-\\alpha/2)\\rceil$",
            fontsize=7, color=INK)
    ax.text(0.6, 5.0,
            "per arm: $P(V_{m+1} \\leq t) \\geq 1-\\alpha/2$ "
            "(split conformal, exchangeability)", fontsize=7, color=INK)
    ax.text(0.6, 4.1,
            "gate selects by $t$ → union bound (any dev-measurable rule):",
            fontsize=7, color=INK)
    ax.text(0.9, 3.35,
            "selected-arm coverage $\\geq 1-\\alpha = 0.9$",
            fontsize=7.5, color=P["blue_main"], fontweight="bold")
    ax.text(0.9, 2.55,
            "$E[L_{opp}] \\leq \\alpha\\,\\Delta_{max} = 0.1\\,\\Delta_{max}$ ; "
            "$P(L_{opp}=0) \\geq 0.9$", fontsize=7.5, color=P["blue_main"],
            fontweight="bold")
    ax.text(0.6, 0.70,
            "scope: top-$t$ prefix opportunity loss ($t \\gg B=16$),\n"
            "marginal over dev/test; not a BoN-16 regret bound;\n"
            "prefix-best semantics add $E[\\Delta_k]$; $t=\\infty$ if $q>m$ (cap fix)",
            fontsize=7, color=INK, linespacing=1.3)
    panel_label(ax, "d", dx=-0.06, dy=1.02)
    record("fig4", "d", "semantics", {
        "alpha_total": CTC2["alpha_total"],
        "alpha_per_arm": CTC2["alpha_per_arm"],
        "coverage_selected": 0.9, "loss_bound_coeff": 0.1,
        "n_schematic": n, "t_schematic": t},
        "ctc_gate_v2_summary.json", "alpha_total / alpha_per_arm / theorem")

    save(fig, "Figure4_ctc_certificates", HERE)
    PLOT["fig4"]["_axes"] = axes_bboxes(fig)# ---------------------------------------------------------------- Figure 5
def fig5():
    apply_style()
    fig = plt.figure(figsize=(7.2, 7.9))
    ax = fig.add_axes([0.205, 0.315, 0.78, 0.585])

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

    def cls_color(cls):
        return (P["green_3"] if cls == "better" else
                P["red_strong"] if cls == "worse" else P["neutral_mid"])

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
            col = cls_color(cf["class"])
            sig = cf["class"] in ("better", "worse")
            ci = cf["ci95"]
            draw_ci(ax, cf["delta"], ci, ya, col, sig, ms=5.5, lw=1.2,
                    cap=0.10, edge=P["neutral_dark"] if sig else None)
            value_label(ax, max(ci[1], cf["delta"]), ya, e["label_a"],
                        dx=0.07, fontsize=7,
                        color=P["red_strong"] if cf["class"] == "worse" else INK)
        # series B: gated - oracle gap (diamond)
        if e["oracle_match"]:
            ax.plot(0, yb, marker="D", ms=3.6, color=P["green_3"], zorder=4,
                    markeredgecolor=P["neutral_dark"], markeredgewidth=0.6)
        else:
            col = cls_color(co["class"])
            sig = co["class"] in ("better", "worse")
            ci = co["ci95"]
            draw_ci(ax, co["delta"], ci, yb, col, sig, marker="D", ms=5.2,
                    lw=1.2, cap=0.10,
                    edge=P["neutral_dark"] if sig else None)
            value_label(ax, max(ci[1], co["delta"]), yb, e["label_b"],
                        dx=0.07, fontsize=7,
                        color=P["red_strong"] if co["class"] == "worse" else INK)
        record("fig5", "a", s, e,
               "gate_increment_per_surface.json (staging byte-identical copy "
               "of .pool_staging/gate_increment_staging/results/per_surface.json)",
               "deployed ; gated_arm / oracle_arm ; arms.gated / "
               "always_fallback.arm / always_proxy ; contrasts.gated_minus_"
               "always_fallback / gated_minus_oracle / gated_minus_always_proxy "
               "(delta / ci95 / p / sig_improve_a_over_b / sig_worse_a_vs_b)")

    ax.axvline(0, color=INK, lw=0.9, zorder=2)
    ax.set_yticks(y)
    ax.set_yticklabels([LABEL_D[e["surface"]] for e in entries], fontsize=7.5)
    for lab in ax.get_yticklabels():
        if lab.get_text() == LABEL_D["scenario_gb1"]:
            lab.set_color(P["red_strong"])
            lab.set_fontweight("bold")
    ax.set_ylim(-0.7, len(entries) - 0.3)
    ax.set_xlim(-2.95, 2.15)
    ax.set_xlabel("delta BoN-16 regret (gated - baseline) · negative = gated better\n"
                  "frozen cluster-bootstrap 95% CI (percentile, verbatim) · 12 deployed surfaces")
    clean(ax)
    fig.text(0.5, 0.985, "gate vs strong baselines", ha="center", va="top",
             fontsize=9, fontweight="bold", color=INK)
    handles = [
        Line2D([], [], marker="o", ms=5, ls="",
               **sig_kwargs(P["green_3"], True, edge=P["neutral_dark"]),
               label=f"gated - always-fallback: sig. better ({len(GC['fb_better'])}/12)"),
        Line2D([], [], marker="o", ms=5, ls="",
               **sig_kwargs(P["neutral_mid"], False),
               label="gated - always-fallback: n.s. (hollow)"),
        Line2D([], [], marker="_", ms=7, ls="", color=INK,
               label="coincident: gated = fallback arm (=0)"),
        Line2D([], [], marker="D", ms=3.6, ls="", color=P["green_3"],
               markeredgecolor=P["neutral_dark"], markeredgewidth=0.6,
               label=f"gated - oracle: match (=0, {len(GC['oracle_match'])}/12)"),
        Line2D([], [], marker="D", ms=5, ls="",
               **sig_kwargs(P["red_strong"], True, edge=P["neutral_dark"]),
               label="gated - oracle: sig. gap (GB1)"),
        Line2D([], [], marker="D", ms=5, ls="",
               **sig_kwargs(P["neutral_mid"], False),
               label="gated - oracle: n.s. gap (Cao)"),
    ]
    fig.legend(handles=handles, loc="upper center",
               bbox_to_anchor=(0.5, 0.962), ncol=3, fontsize=7, frameon=False)

    # ---- eTIS callout: the only significant win vs always-proxy
    ec = ETIS_CON
    etis_txt = (
        f"eTIS: only sig. win vs always-proxy (gated - always-proxy = {ec['delta']:.3f} "
        f"[{ec['ci95'][0]:.3f}, {ec['ci95'][1]:.3f}], p={ec['p']:.4f});\n"
        f"harmful CNN proxy {ETIS_GI['arms']['always_proxy']['relative_regret_reduction_pct']:.2f}% "
        f"(n.s., p={ETIS_GI['contrasts']['always_proxy_minus_random']['p']:.3f}) rejected; "
        f"train-only ridge +{ETIS_GI['arms']['gated']['relative_regret_reduction_pct']:.2f}% deployed (Fig. 3e).")
    fig.text(0.205, 0.185, etis_txt, fontsize=7, color=INK,
             va="bottom", ha="left", linespacing=1.3,
             bbox=dict(boxstyle="round,pad=0.35", fc=GREEN_TINT,
                       ec=P["green_3"], lw=1.2))
    record("fig5", "a", "_etis_callout", {
        "text": etis_txt,
        "gated_minus_always_proxy_delta": ec["delta"],
        "gated_minus_always_proxy_ci95": ec["ci95"],
        "gated_minus_always_proxy_p": ec["p"],
        "proxy_rel_pct": ETIS_GI["arms"]["always_proxy"]["relative_regret_reduction_pct"],
        "proxy_minus_random_p": ETIS_GI["contrasts"]["always_proxy_minus_random"]["p"],
        "proxy_significant": ETIS_GI["contrasts"]["always_proxy_minus_random"]["sig_improve_a_over_b"],
        "gated_rel_pct": ETIS_GI["arms"]["gated"]["relative_regret_reduction_pct"]},
        "gate_increment_per_surface.json",
        "etis_tie.contrasts.gated_minus_always_proxy / always_proxy_minus_random ; "
        "arms.always_proxy / gated.relative_regret_reduction_pct")

    # ---- GB1 callout: real wrong-arm cost + repeated-split robustness
    gc = GB1_CON
    gb1_txt = (
        f"GB1 (red row): sig. WORSE than always-proxy (gated - always-proxy = +{gc['delta']:.3f} "
        f"[{gc['ci95'][0]:+.3f}, {gc['ci95'][1]:+.3f}], p={gc['p']:.4f});\n"
        f"real wrong-arm cost {GB1_COST_PP:.2f} pp (proxy "
        f"{GB1['arms']['always_proxy']['relative_regret_reduction_pct']:.2f}% vs gated fallback "
        f"{GB1['arms']['gated']['relative_regret_reduction_pct']:.2f}%); jitter-stable 1e-10/1e-12.\n"
        f"Repeated 20-split calibration (frozen, non-blind): {GB1REP['gb1']['n_trust_votes']}/20 trust votes; "
        f"{GB1REP['gb1_diagnosis']['n_positions_favor_fallback_both_conditions']}/5 dev positions favor fallback on both conditions;\n"
        f"leave-one-cluster-out flips {GB1REP['gb1_diagnosis']['leave_one_cluster_out_flip_count']}/25 → intrinsic dev composition, not split noise.")
    fig.text(0.205, 0.112, gb1_txt, fontsize=7, color=INK,
             va="bottom", ha="left", linespacing=1.3,
             bbox=dict(boxstyle="round,pad=0.35", fc=RED_TINT,
                       ec=P["red_strong"], lw=1.2))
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
        "jitter_1e-12_oracle_flip": GB1["jitter_guard"]["jitter_1e-12"]["oracle_flip"],
        "repeated_n_trust_votes": GB1REP["gb1"]["n_trust_votes"],
        "repeated_n_reject_votes": GB1REP["gb1"]["n_reject_votes"],
        "repeated_positions_favor_fallback": GB1REP["gb1_diagnosis"]["n_positions_favor_fallback_both_conditions"],
        "repeated_loco_flip_count": GB1REP["gb1_diagnosis"]["leave_one_cluster_out_flip_count"],
        "repeated_protocol_sha256": GB1REP["protocol_sha256"]},
        "gate_increment_per_surface.json + "
        ".pool_staging/gb1_repeated_split_staging/results/summary.json",
        "scenario_gb1.contrasts.gated_minus_always_proxy ; arms.always_proxy / "
        "gated.relative_regret_reduction_pct ; jitter_guard.jitter_1e-10/1e-12."
        "oracle_flip ; gb1.n_trust_votes / n_reject_votes ; gb1_diagnosis."
        "n_positions_favor_fallback_both_conditions / leave_one_cluster_out_flip_count")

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
    fig.text(0.03, 0.012, foot, fontsize=7, color=INK, va="bottom", ha="left",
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
    PLOT["fig5"]["_axes"] = axes_bboxes(fig)


# ---------------------------------------------------------------- manifests
def write_manifests():
    files = {}
    for path, b in sorted(SOURCE_FILES.items()):
        files[Path(path).name] = {
            "sha256": hashlib.sha256(b).hexdigest(), "bytes": len(b),
            "path": path,
            "origin": ("read-only frozen copy in deliverables/figures/v13/"
                       "source_data" if path.startswith(str(SRC)) else
                       "read-only frozen staging result"),
        }
    man = {"created": "2026-12-03",
           "note": "v14 house-style redo of Figure1-5. All numbers read from "
                   "the frozen v13 source_data copies (themselves byte-identical "
                   "staging copies) plus two frozen staging summaries "
                   "(prospective_firsteval, gb1_repeated_split). No source file "
                   "was modified; v13 deliverables untouched.",
           "files": files}
    (HERE / "source_manifest_v14.json").write_text(
        json.dumps(man, indent=1, ensure_ascii=False, sort_keys=True) + "\n")


def write_figure_manifest():
    out = {}
    for base in ["Figure1_rgs_v3_multisurface", "Figure2_ablations_degeneracy",
                 "Figure3_external", "Figure4_ctc_certificates",
                 "Figure5_gate_increment"]:
        rec = {}
        for name in [f"{base}.pdf", f"{base}.svg", f"{base}.png",
                     f"{base}_600dpi.png"]:
            b = (HERE / name).read_bytes()
            rec[name] = {"sha256": hashlib.sha256(b).hexdigest(),
                         "bytes": len(b)}
        out[base] = rec
    man = {"created": "2026-12-03",
           "style": "figure_style_v14 (house palette, dot-interval forests, "
                    "black-edged bars, filled=significant, >=7pt, vector text)",
           "dpi": {"png": 300, "png_600dpi": 600},
           "figures": out}
    (HERE / "figure_manifest_v14.json").write_text(
        json.dumps(man, indent=1, ensure_ascii=False, sort_keys=True) + "\n")


def main():
    fig1()
    fig2()
    fig3()
    fig4()
    fig5()
    (HERE / "v14_plot_data.json").write_text(
        json.dumps(PLOT, indent=1, ensure_ascii=False, sort_keys=True) + "\n")
    write_manifests()
    write_figure_manifest()
    print("built v14 figures 1-5 (PDF+SVG+PNG300+PNG600) + v14_plot_data.json "
          "+ source_manifest_v14.json + figure_manifest_v14.json")


if __name__ == "__main__":
    main()