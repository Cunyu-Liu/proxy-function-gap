#!/usr/bin/env python3
"""V13 main figures (2026-12-01): four journal-style multi-panel figures.

All numbers are read from frozen result JSONs in source_data/ (read-only).
Every plotted datum is also dumped to v13_plot_data.json with its source
file + JSON path so that independent verification rounds can re-derive
each point against the frozen sources.

Figures:
  Figure1_rgs_v3_multisurface   (a gate flow, b 16-surface forest, c counts)
  Figure2_ablations_degeneracy  (a calibration hygiene, b 4 degeneracy cases,
                                 c coverage decomposition, d signal ablation)
  Figure3_external              (a 3 external benefit surfaces, b GSE349290
                                 rejection, c Cao architecture ladder,
                                 d HEK data-volume x benefit)
  Figure4_ctc_certificates      (a t_p vs t_f scatter, b correct-arm counts,
                                 c study-level association, d certificate
                                 semantics schematic)

Style: Okabe-Ito palette, significant filled / non-significant hollow,
text gray #4D4D4D, >=7 pt text, editable vector fonts, deterministic rebuild.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle

from figure_style_v13 import (OI, INK, GRID, WHITE, apply_style, panel_label,
                              clean, sig_kwargs, save)

HERE = Path(__file__).resolve().parent
SRC = HERE / "source_data"


def load(name):
    return json.loads((SRC / name).read_text())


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
}

PLOT = {}


def record(fig, panel, key, value, source, path):
    PLOT.setdefault(fig, {}).setdefault(panel, {})[key] = {
        "value": value, "source": source, "path": path}


def rel_ci_pct(delta_ci, random_regret):
    """Descriptive rescaling of a frozen delta CI onto the relative (%) scale.

    rel% = -100 * delta / R_random. Significance is always judged on the
    frozen delta CI / p, never on the rescaled interval.
    """
    lo, hi = delta_ci
    return [-100.0 * hi / random_regret, -100.0 * lo / random_regret]


# ---------------------------------------------------------------- Figure 1
def fig1():
    apply_style()
    fig = plt.figure(figsize=(7.2, 5.7))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 3.3],
                          width_ratios=[2.55, 1.0],
                          left=0.155, right=0.985, top=0.965, bottom=0.075,
                          hspace=0.42, wspace=0.30)

    # ---- panel a: gate flow schematic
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
    panel_label(ax, "a", dx=-0.045, dy=1.02)

    # ---- panel b: 16-surface forest, sorted by gated benefit
    ax = fig.add_subplot(gs[1, 0])
    rows = sorted(V31["rows"], key=lambda r: r["rgs_v31_rel_pct"], reverse=True)
    y = np.arange(len(rows))[::-1]
    forest = []
    for yi, r in zip(y, rows):
        s = r["surface"]
        ps = PS31[s]
        R = ps["arms"]["random"]["mean_regret"]
        rel = r["rgs_v31_rel_pct"]
        ci = rel_ci_pct(r["rgs_v31_ci95"], R)
        sig = r["significant_benefit"]
        trusts = r["v31_trusts"]
        deg = r["deg_primary"] or r["deg_fallback"]
        col = OI["blue"] if trusts else OI["orange"]
        kw = sig_kwargs(col, sig)
        # frozen percentile cluster-bootstrap CI drawn as a segment: for
        # scenario_gb1 the frozen CI does not contain the point estimate
        # (small-cluster percentile bootstrap property); plotted verbatim.
        ax.plot([ci[0], ci[1]], [yi, yi], color=col, lw=1.1, zorder=3)
        for cx in ci:
            ax.plot([cx, cx], [yi - 0.12, yi + 0.12], color=col, lw=1.1,
                    zorder=3)
        ax.plot(rel, yi, marker="o", ms=5.5, zorder=4, **kw)
        if deg:
            ax.plot(-6.6, yi, marker="D", ms=4.2, color=OI["purple"],
                    zorder=5, clip_on=False)
        ax.text(ci[1] + 1.0, yi, f"{rel:.1f}" + ("*" if sig else ""),
                va="center", ha="left", fontsize=7, color=INK)
        forest.append({"surface": s, "rel_pct": rel, "ci_pct": ci,
                       "delta": r["rgs_v31_delta"], "delta_ci95": r["rgs_v31_ci95"],
                       "p": r["rgs_v31_p"], "random_regret": R,
                       "significant": sig, "trusts": trusts,
                       "degenerate": deg,
                       "selected_better_arm": r["selected_better_arm"]})
        record("fig1", "b", s, {
            "rel_pct": rel, "ci_pct": ci, "delta": r["rgs_v31_delta"],
            "delta_ci95": r["rgs_v31_ci95"], "p": r["rgs_v31_p"],
            "random_regret": R, "significant": sig, "trusts": trusts,
            "degenerate": deg, "selected_better_arm": r["selected_better_arm"]},
            "rgs_v3_1_summary.json + rgs_v3_1_%s.json" % s,
            "rows[surface=%s].rgs_v31_* ; arms.random.mean_regret" % s)
    ax.axvline(0, color=INK, lw=0.8, zorder=2)
    ax.axvline(10, color=OI["vermillion"], lw=0.9, ls=":", zorder=2)
    ax.text(10.3, len(rows) - 0.35, "10% material\nthreshold", fontsize=7,
            color=OI["vermillion"], va="top")
    ax.set_yticks(y)
    ax.set_yticklabels([LABEL[r["surface"]] for r in rows], fontsize=7)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.set_xlim(-8.5, 82)
    ax.set_xlabel("gated relative regret reduction vs RandomN (%)")
    clean(ax)
    panel_label(ax, "b", dx=-0.21, dy=1.03)
    from matplotlib.lines import Line2D
    handles = [
        Line2D([], [], marker="o", ms=5, ls="", **sig_kwargs(OI["blue"], True),
               label="trust proxy (significant: filled)"),
        Line2D([], [], marker="o", ms=5, ls="", **sig_kwargs(OI["orange"], False),
               label="reject / fallback (hollow: n.s.)"),
        Line2D([], [], marker="D", ms=4, ls="", color=OI["purple"],
               label="degenerate arm present"),
    ]
    ax.legend(handles=handles, loc="lower right", fontsize=7,
              borderaxespad=0.4)
    PLOT["fig1"]["b"]["_order"] = [r["surface"] for r in rows]

    # ---- panel c: counts v1 -> v3.1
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
    v31_sig = sum(r["significant_benefit"] for r in V31["rows"])
    v31_sigbetter = V31["S3_significant_and_better_count"]
    versions = ["v1\n(n=7)", "v1+v2\n(n=12)", "v3.0\n(n=14)", "v3.1\n(n=16)"]
    sigs = [v1_sig, v2_sig, v30_sig, v31_sig]
    sb = [v1_sigbetter, v2_sigbetter, v30_sigbetter, v31_sigbetter]
    x = np.arange(4)
    w = 0.38
    ax.bar(x - w / 2, sigs, w, color=OI["sky"], zorder=3,
           label="significant benefit")
    ax.bar(x + w / 2, sb, w, color=OI["blue"], zorder=3,
           label="sig. & correct arm")
    for xi, a, b in zip(x, sigs, sb):
        ax.text(xi - w / 2, a + 0.25, str(a), ha="center", fontsize=7, color=INK)
        ax.text(xi + w / 2, b + 0.25, str(b), ha="center", fontsize=7, color=INK)
    ax.axhline(V31["S3_target"], color=OI["vermillion"], lw=0.9, ls="--",
               zorder=2)
    ax.text(3.45, V31["S3_target"] + 0.25, "S3 target $\\geq$7", fontsize=7,
            color=OI["vermillion"], ha="right")
    ax.set_xticks(x)
    ax.set_xticklabels(versions, fontsize=7)
    ax.set_ylabel("surfaces (count)")
    ax.set_ylim(0, 14.5)
    ax.legend(loc="upper left", fontsize=7)
    clean(ax)
    panel_label(ax, "c", dx=-0.22, dy=1.03)
    record("fig1", "c", "counts", {
        "versions_n": [7, 12, 14, 16], "significant": sigs,
        "significant_and_correct": sb, "s3_target": V31["S3_target"]},
        "rgs_v1_1_summary.json / rgs_v2_summary.json / rgs_v3_0_summary.json / rgs_v3_1_summary.json",
        "contrasts.rgs_minus_random + gate_selected_better_arm; all_rgs_significant_benefit_count; rows; S3_*")

    save(fig, "Figure1_rgs_v3_multisurface", HERE)
    PLOT["fig1"]["_axes"] = axes_bboxes(fig)


# ---------------------------------------------------------------- Figure 2
def fig2():
    apply_style()
    fig = plt.figure(figsize=(7.2, 5.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.0],
                          width_ratios=[1.15, 2.45],
                          left=0.085, right=0.985, top=0.94, bottom=0.09,
                          hspace=0.55, wspace=0.28)

    # ---- panel a: calibration hygiene negative control
    ax = fig.add_subplot(gs[0, 0])
    flawed = V1F["gate_selected_better_arm_count"]
    fixed = V1["gate_selected_better_arm_count"]
    ax.bar([0, 1], [flawed, fixed], width=0.5, zorder=3,
           color=[OI["vermillion"], OI["blue"]])
    ax.text(0, flawed + 0.15, f"{flawed}/7", ha="center", fontsize=7, color=INK)
    ax.text(1, fixed + 0.15, f"{fixed}/7", ha="center", fontsize=7, color=INK)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["v1.0 leak\nfallback trained\non dev",
                        "v1.1 fixed\nfallback train-only"], fontsize=7)
    ax.set_ylabel("selected better arm (/7)")
    ax.set_ylim(0, 7.6)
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
    case_data = {}
    for j, (s, title, note) in enumerate(cases):
        ax = fig.add_subplot(gs_b[0, j])
        ps = PS31[s]
        r31 = SURF31[s]
        r30 = SURF30.get(s)
        v1_rel = ps["arms"]["rgs_frozen"]["relative_regret_reduction_pct"]
        v1_sig = ps["contrasts"]["rgs_frozen_minus_random"]["significant"]
        v1_trust = AUD31["surfaces"][s]["frozen_gate_trusts"]
        # mechanical better-arm of the frozen decision, from frozen arm means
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
            col = OI["blue"] if trust else OI["orange"]
            if art:
                ax.plot(xi, rel, marker="X", ms=7, color=INK, zorder=5,
                        markerfacecolor=WHITE, markeredgecolor=OI["vermillion"],
                        markeredgewidth=1.3)
            else:
                edge = OI["vermillion"] if not better else col
                kw = sig_kwargs(col, sig, edge=edge, lw=1.3)
                ax.plot(xi, rel, marker="o", ms=6, zorder=5, **kw)
        # decision letters under the axis via xtick labels
        letters = []
        for xi in range(3):
            match = [p for p in pts if p[0] == xi]
            if match:
                letters.append("T" if match[0][3] else "R")
            else:
                letters.append("–")
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels([f"v1\n{letters[0]}", f"v3.0\n{letters[1]}",
                            f"v3.1\n{letters[2]}"], fontsize=7)
        vals = [p[1] for p in pts]
        lo = min(vals + [0])
        hi = max(vals)
        pad = max(2.0, 0.18 * (hi - lo))
        ax.set_ylim(lo - pad, hi + pad)
        ax.set_xlim(-0.55, 2.55)
        ax.set_title(title, fontsize=8, fontweight="bold", color=INK, pad=4)
        ax.text(0.5, -0.34, note, transform=ax.transAxes, fontsize=7,
                ha="center", va="top", color=INK, linespacing=1.2)
        if j == 0:
            ax.set_ylabel("gated rel. reduction (%)")
            panel_label(ax, "b", dx=-0.42, dy=1.10)
        clean(ax)
        case_data[s] = {
            "v1": {"rel_pct": v1_rel, "significant": v1_sig, "trusts": v1_trust,
                   "better_arm": v1_better, "artifact": artifact_v1},
            "v30": ({"rel_pct": r30["rgs_v3_rel_pct"],
                     "significant": r30["significant_benefit"],
                     "trusts": r30["v3_trusts"],
                     "better_arm": r30["selected_better_arm"]}
                    if r30 is not None else None),
            "v31": {"rel_pct": v31_rel, "significant": v31_sig,
                    "trusts": v31_trust, "better_arm": v31_better},
        }
        record("fig2", "b", s, case_data[s],
               "rgs_v3_1_%s.json / rgs_v3_1_summary.json / rgs_v3_0_summary.json / rgs_v3_1_gate_audit.json" % s,
               "arms.rgs_frozen / rgs_v31 ; rows[surface] ; surfaces[surface].frozen_gate_trusts")
    if True:  # provenance records for panel-b annotations
        s = "rbm20_splice_esm"
        pert = RBM["diagnostics"]["perturbation_table_raw_caliber"]
        record("fig2", "b", "rbm20_perturbation", {
            "jitter_0": pert["0.0"]["relative_regret_reduction_pct"],
            "jitter_1e-12": pert["1e-12"]["relative_regret_reduction_pct"],
            "tie_robust_rgs": RBM["arms"]["rgs"]["relative_regret_reduction_pct"],
            "p": RBM["contrasts"]["rgs_minus_random"]["p"]},
            "rbm20_splice_summary.json",
            "diagnostics.perturbation_table_raw_caliber ; arms.rgs ; contrasts.rgs_minus_random")
        g = AUD31["surfaces"]["rad51d_esm"]
        record("fig2", "b", "rad51d_dev_recall", {
            "primary": g["frozen_recall_primary"],
            "fallback": g["frozen_recall_fallback"]},
            "rgs_v3_1_gate_audit.json", "surfaces.rad51d_esm.frozen_recall_*")
        record("fig2", "b", "gck_max_tie", {
            "primary": SURF31["gse304851_gck"]["max_tie_frac_primary"]},
            "rgs_v3_1_summary.json", "rows[gse304851_gck].max_tie_frac_primary")

    # ---- panel c: coverage decomposition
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
        ax.bar(x, opp, width, color=OI["orange"], zorder=3)
        ax.bar(x, wit, width, bottom=opp, color=OI["sky"], zorder=3)
        cov_rec[key] = {"C": covs, "opportunity": opp, "within_tail": wit,
                        "regret": reg}
    c1 = COV["contexts"]["defined_tcell_r1"]["contrasts"]["regret_16_to_64"]
    c2 = COV["contexts"]["defined_tcell_r2"]["contrasts"]["regret_16_to_64"]
    o1 = COV["contexts"]["defined_tcell_r1"]["contrasts"]["opportunity_16_to_64"]
    ax.text(0.02, 0.97,
            f"net 16→64:\nr1 {c1['delta']:.2f} (n.s.)\n"
            f"r2 {c2['delta']:.2f} (p={c2['p_two_sided_sign']:.4f})\n"
            f"opp→0 (p={o1['p_two_sided_sign']:.4f})",
            transform=ax.transAxes, fontsize=7, va="top", color=INK,
            linespacing=1.3)
    ax.set_xticks(np.arange(4))
    ax.set_xticklabels([f"C={c}" for c in covs])
    ax.set_ylabel("mean regret (MRL)")
    ax.set_ylim(0, 6.4)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=OI["orange"], label="opportunity"),
                       Patch(color=OI["sky"], label="within-tail")],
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
        ax.plot([i, i], [t, sp], color=GRID, lw=1.0, zorder=2)
        ax.plot(i, t, marker="o", ms=6, zorder=4,
                **sig_kwargs(OI["blue"], True))
        ax.plot(i, sp, marker="s", ms=5.5, zorder=5,
                markerfacecolor=WHITE, markeredgecolor=OI["green"],
                markeredgewidth=1.3)
        sig_rec[s] = {"tail_trusts": bool(t), "spearman_trusts": bool(sp),
                      "disagrees": v["gate_spearman"]["disagrees_with_tail"]}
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
    from matplotlib.lines import Line2D
    ax.legend(handles=[
        Line2D([], [], marker="o", ms=5, ls="", color=OI["blue"],
               label="tail-recall gate"),
        Line2D([], [], marker="s", ms=5, ls="", markerfacecolor=WHITE,
               markeredgecolor=OI["green"], markeredgewidth=1.3,
               label="Spearman gate")], loc="lower left", fontsize=7)
    clean(ax)
    panel_label(ax, "d", dx=-0.10, dy=1.05)
    record("fig2", "d", "signal_ablation", sig_rec, "rgs_v1_1_summary.json",
           "surfaces.*.gate.gate_trusts / gate_spearman")
    record("fig2", "d", "v2_disagreements", v2_dis, "rgs_v2_gate_audit.json",
           "surfaces.*.gate_trusts vs gate_spearman_trusts")

    save(fig, "Figure2_ablations_degeneracy", HERE)
    PLOT["fig2"]["_axes"] = axes_bboxes(fig)


def axes_bboxes(fig):
    out = []
    for ax in fig.axes:
        b = ax.get_position()
        out.append([b.x0, b.y0, b.x1, b.y1])
    return out


# ---------------------------------------------------------------- Figure 3
def fig3():
    apply_style()
    fig = plt.figure(figsize=(7.2, 5.5))
    gs = fig.add_gridspec(2, 2, left=0.09, right=0.985, top=0.94, bottom=0.10,
                          hspace=0.62, wspace=0.30)

    # ---- panel a: three external benefit surfaces (ESM2), forest
    ax = fig.add_subplot(gs[0, 0])
    ext = ["gba1_esm", "rad51d_esm", "gck_missense_esm"]
    y = np.arange(len(ext))[::-1]
    for yi, s in zip(y, ext):
        ps = PS31[s]
        r = SURF31[s]
        R = ps["arms"]["random"]["mean_regret"]
        rel = r["rgs_v31_rel_pct"]
        ci = rel_ci_pct(r["rgs_v31_ci95"], R)
        fb = ps["arms"]["fallback"]["relative_regret_reduction_pct"]
        ax.errorbar(rel, yi + 0.12, xerr=[[rel - ci[0]], [ci[1] - rel]],
                    fmt="o", ms=6, capsize=2.5, lw=1.2, ecolor=OI["blue"],
                    zorder=4, **sig_kwargs(OI["blue"], True))
        ax.plot(fb, yi - 0.16, marker="D", ms=5, zorder=4,
                markerfacecolor=WHITE, markeredgecolor=INK,
                markeredgewidth=1.1)
        ax.text(ci[1] + 0.7, yi + 0.12,
                f"{rel:.2f}%  p={r['rgs_v31_p']:.4f}",
                va="center", fontsize=7, color=INK)
        record("fig3", "a", s, {
            "rel_pct": rel, "ci_pct": ci, "delta_ci95": r["rgs_v31_ci95"],
            "p": r["rgs_v31_p"], "random_regret": R, "fallback_rel_pct": fb},
            "rgs_v3_1_summary.json + rgs_v3_1_%s.json" % s,
            "rows[surface].rgs_v31_* ; arms.random / arms.fallback")
    ax.axvline(0, color=INK, lw=0.8, zorder=2)
    ax.axvline(10, color=OI["vermillion"], lw=0.9, ls=":", zorder=2)
    ax.set_yticks(y)
    ax.set_yticklabels([LABEL[s] for s in ext], fontsize=7)
    ax.set_ylim(-0.6, 2.75)
    ax.set_xlim(-7, 58)
    ax.set_xlabel("relative regret reduction vs RandomN (%)")
    ax.text(0.99, 0.03,
            "ESM2 t6_8M frozen embeddings + ridge\n"
            "non-blind: test seen by earlier additive runs",
            transform=ax.transAxes, fontsize=7, ha="right", va="bottom",
            color=INK, linespacing=1.25)
    from matplotlib.lines import Line2D
    ax.legend(handles=[
        Line2D([], [], marker="o", ms=5, ls="", color=OI["blue"],
               label="gated ESM2 (significant)"),
        Line2D([], [], marker="D", ms=4.5, ls="", markerfacecolor=WHITE,
               markeredgecolor=INK, markeredgewidth=1.1,
               label="one-hot fallback (degenerate)")],
        loc="lower right", fontsize=7, bbox_to_anchor=(1.0, 0.22))
    clean(ax)
    panel_label(ax, "a", dx=-0.24, dy=1.05)

    # ---- panel b: GSE349290 gate correctly declines
    ax = fig.add_subplot(gs[0, 1])
    g = GSE["gate"]
    pr, rr = g["proxy_tail_recall"], g["ridge_tail_recall"]
    ax.bar([0, 1], [pr, rr], width=0.5, zorder=3,
           color=[OI["sky"], OI["green"]])
    ax.text(0, pr + 0.006, f"{pr:.3f}", ha="center", fontsize=7, color=INK)
    ax.text(1, rr + 0.006, f"{rr:.3f}", ha="center", fontsize=7, color=INK)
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
        "gse349290_quasiprospective_summary.json",
        "gate / arms / contrasts")

    # ---- panel c: Cao architecture ladder vs 10% material threshold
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
                    markerfacecolor=WHITE, markeredgecolor=OI["sky"],
                    markeredgewidth=1.3)
        else:
            ax.plot(rel, yi, marker="o", ms=6, zorder=4,
                    **sig_kwargs(OI["blue"], sig))
        ax.text(rel + 0.25, yi, f"{rel:.2f}%", va="center", fontsize=7,
                color=INK)
    p_frozen = CAOI["primary"]["p_two_sided_sign"]
    p_edl = CAO["contrasts"]["transformer_edl_minus_random"]["p_two_sided_sign"]
    ax.text(3.7, 2.0, f"p={p_frozen:.3f}", fontsize=7, color=INK, va="center")
    ax.text(3.7, 0.0, f"p={p_edl:.3f} (significant)", fontsize=7, color=INK,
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
        "frozen_rel_pct": CAOI["primary"]["relative_regret_reduction_pct"],
        "frozen_p": p_frozen,
        "mse_rel_pct": CAO["arms"]["transformer_mse"]["relative_regret_reduction_pct"],
        "edl_rel_pct": CAO["arms"]["transformer_edl"]["relative_regret_reduction_pct"],
        "edl_p": p_edl, "edl_significant": CAO["contrasts"]["transformer_edl_minus_random"]["significant"],
        "threshold": 10.0},
        "independent_cao_pc3_summary.json / p1c_architecture_cao_summary.json",
        "primary / arms.transformer_* / contrasts.transformer_edl_minus_random")

    # ---- panel d: HEK N50 data volume x benefit (proposal-seed noise floor)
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
    from matplotlib.lines import Line2D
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

    save(fig, "Figure3_external", HERE)
    PLOT["fig3"]["_axes"] = axes_bboxes(fig)


# ---------------------------------------------------------------- Figure 4
def fig4():
    apply_style()
    fig = plt.figure(figsize=(7.2, 5.6))
    gs = fig.add_gridspec(2, 2, left=0.09, right=0.985, top=0.94, bottom=0.09,
                          hspace=0.55, wspace=0.28)

    # ---- panel a: t_primary vs t_fallback, 18 surfaces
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
    lims = [150, 6200]
    ax.add_patch(Rectangle((lims[0], lims[0]), lims[1] - lims[0],
                 lims[1] - lims[0], fc=OI["vermillion"], alpha=0.04, zorder=0))
    ax.plot(lims, lims, color=INK, lw=0.9, ls="--", zorder=2)
    ax.fill_between(lims, lims, lims[1], color=OI["blue"], alpha=0.06,
                    zorder=0)
    for p in pts:
        edge = OI["purple"] if p["deg"] else (OI["blue"] if p["better"] else INK)
        kw = sig_kwargs(OI["blue"], p["better"], edge=edge, lw=1.4)
        ax.plot(p["tp"], p["tf"], marker="o", ms=5.5, zorder=4, **kw)
    annotate = {
        "ogden": (1.15, 0.80), "rad51d_esm": (1.12, 0.86),
        "cao_pc3": (1.10, 0.88), "gse349290": (0.62, 1.14),
        "scenario_aav9": (1.10, 0.90), "scenario_gfp": (1.12, 0.88),
        "rbm20_loc": (1.12, 0.90),
    }
    short = {"ogden": "Ogden", "rad51d_esm": "RAD51D", "cao_pc3": "Cao PC3",
             "gse349290": "GSE349290", "scenario_aav9": "AAV9",
             "scenario_gfp": "GFP", "rbm20_loc": "RBM20 loc"}
    for p in pts:
        if p["surface"] in annotate:
            fx, fy = annotate[p["surface"]]
            ax.text(p["tp"] * fx, p["tf"] * fy, short[p["surface"]],
                    fontsize=7, color=INK, ha="left", va="center")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*lims)
    ax.set_ylim(*lims)
    ax.set_xlabel("$t_{primary}$ (dev elite-rank certificate)")
    ax.set_ylabel("$t_{fallback}$")
    ax.text(0.98, 0.04,
            "trust iff $t_p \\leq t_f$ · per-arm α/2=0.05\n"
            "selected-arm coverage $\\geq$0.9 (union bound)",
            transform=ax.transAxes, fontsize=7, ha="right", va="bottom",
            color=INK, linespacing=1.3)
    from matplotlib.lines import Line2D
    ax.legend(handles=[
        Line2D([], [], marker="o", ms=5, ls="", **sig_kwargs(OI["blue"], True),
               label="better arm selected (filled)"),
        Line2D([], [], marker="o", ms=5, ls="",
               **sig_kwargs(OI["blue"], False, edge=INK),
               label="not better (hollow)"),
        Line2D([], [], marker="o", ms=5, ls="", markerfacecolor=WHITE,
               markeredgecolor=OI["purple"], markeredgewidth=1.4,
               label="degenerate/layered arm")],
        loc="upper left", fontsize=7)
    clean(ax)
    panel_label(ax, "a", dx=-0.18, dy=1.05)
    record("fig4", "a", "certificates", pts,
           "ctc_gate_v2_summary.json / ctc_v2_extended_summary.json / rgs_v3_1_summary.json",
           "rows.t_primary / t_fallback / trusts / selected_better_arm ; degeneracy")

    # ---- panel b: correct-arm counts, CTC v2 vs RGS (12 shared surfaces)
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
    methods = ["RGS\n(v1+v2)", "CTC v1\n(α=0.1/arm)", "CTC v2\n(α/2/arm)"]
    counts = [rgs12, ctcv1_12, ctcv2_12]
    cols = [OI["orange"], OI["sky"], OI["blue"]]
    ax.bar(range(3), counts, width=0.5, color=cols, zorder=3)
    for i, c in enumerate(counts):
        ax.text(i, c + 0.2, f"{c}/12", ha="center", fontsize=7, color=INK)
    ax.axhline(12, color=GRID, lw=0.9, ls=":", zorder=2)
    ax.set_xticks(range(3))
    ax.set_xticklabels(methods, fontsize=7)
    ax.set_ylabel("selected better arm (/12)")
    ax.set_ylim(0, 16.5)
    esm_rows = [r for r in CTCE["rows"] if r["family"] != "v2_multisurface"]
    esm_trust_esm = sum(r["ctc_v2_trusts"] for r in esm_rows)
    esm_sound = sum(r["decision_quality_class"] == "structurally_sound"
                    for r in esm_rows)
    p5 = CTCE["predictions"]["P5_mc_immunity"]["observed"]
    ax.text(0.02, 0.97,
            f"6 ESM surfaces: CTC v2 trusts ESM {esm_trust_esm}/6,\n"
            f"structurally sound {esm_sound}/6\n"
            f"RGS v3.1 (16): {sum(r['significant_benefit'] for r in V31['rows'])} significant, "
            f"{V31['S3_significant_and_better_count']} significant & correct\n"
            "P5 absolute immunity falsified:\n"
            f"MC P = {p5['rad51d_esm']:.2f} / {p5['rbm20_splice']:.4f} / {p5['rbm20_loc']:.2f}",
            transform=ax.transAxes, fontsize=7, va="top", color=INK,
            linespacing=1.3)
    clean(ax)
    panel_label(ax, "b", dx=-0.20, dy=1.05)
    record("fig4", "b", "counts", {
        "rgs12": rgs12, "ctcv1_12": ctcv1_12, "ctcv2_12": ctcv2_12,
        "ctcv1_7": ctcv1_7, "ctcv1_v2five": ctcv1_v2five,
        "ctcv2_7": ctcv2_7, "ctcv2_v2five": ctcv2_v2five,
        "esm_trust_esm": esm_trust_esm, "esm_sound": esm_sound,
        "p5_observed": p5,
        "v31_sig": sum(r["significant_benefit"] for r in V31["rows"]),
        "v31_sigbetter": V31["S3_significant_and_better_count"]},
        "rgs_v1_1_summary.json / rgs_v2_summary.json / ctc_gate_v2_summary.json / ctc_v2_extended_summary.json / rgs_v3_1_summary.json",
        "gate_selected_better_arm_count ; v1_selected_better_arm_count ; rows ; predictions.P5")

    # ---- panel c: study-level association rho=0.927
    ax = fig.add_subplot(gs[1, 0])
    fam_color = {"T-cell": OI["blue"], "Cao endogenous TE": OI["blue"],
                 "Ogden AAV2 tropism": OI["purple"], "GB1": OI["green"],
                 "GFP": OI["green"], "AAV9 production": OI["purple"],
                 "HEK293T N50": OI["blue"], "HepG2 defined": OI["blue"],
                 "mRNA stability": OI["sky"], "TEM-1": OI["orange"]}
    rows = STUDY["study_rows"]
    xs = [r["tail_recall_decile"] for r in rows]
    ys = [r["relative_regret_reduction_pct"] for r in rows]
    for r in rows:
        ax.plot(r["tail_recall_decile"], r["relative_regret_reduction_pct"],
                marker="o", ms=5.5, ls="", zorder=4,
                color=fam_color.get(r["study"], INK))
    coef = np.polyfit(xs, ys, 1)
    xf = np.linspace(min(xs) - 0.02, max(xs) + 0.02, 50)
    ax.plot(xf, np.polyval(coef, xf), color=INK, lw=1.0, ls="--", zorder=3)
    ax.text(0.03, 0.97,
            f"ρ = {STUDY['rho_tail']:.3f}, p = {STUDY['p_tail']:.5f}\n"
            f"n = {STUDY['n_studies']} studies (pseudo-replication removed)",
            transform=ax.transAxes, fontsize=7, va="top", color=INK,
            linespacing=1.3)
    lab = {"GFP": (0.54625, 88.27, "GFP"), "AAV9 production": (0.6089, 65.50, "AAV9"),
           "mRNA stability": (0.0, -36.85, "mRNA stability"),
           "Ogden AAV2 tropism": (0.70, 39.51, "Ogden")}
    for r in rows:
        if r["study"] in lab:
            lx, ly, t = lab[r["study"]]
            ax.text(r["tail_recall_decile"] + 0.012,
                    r["relative_regret_reduction_pct"] + 2.0, t,
                    fontsize=7, color=INK)
    ax.set_xlabel("study-level tail recall (top decile)")
    ax.set_ylabel("relative regret reduction (%)")
    ax.set_xlim(-0.05, 0.78)
    ax.set_ylim(-48, 100)
    clean(ax)
    panel_label(ax, "c", dx=-0.18, dy=1.05)
    record("fig4", "c", "study_association", {
        "rows": rows, "rho_tail": STUDY["rho_tail"], "p_tail": STUDY["p_tail"],
        "n_studies": STUDY["n_studies"], "ols_coef": list(coef)},
        "study_level_summary.json", "study_rows / rho_tail / p_tail / n_studies")

    # ---- panel d: certificate semantics schematic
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
                 fc=OI["blue"], alpha=0.18, ec="none", zorder=1))
    for i in range(n):
        ax.add_patch(Rectangle((x0 + i * w, ybar - 0.35), w, 0.7,
                     fc="none", ec=GRID, lw=0.6, zorder=2))
    elite_ranks = [2, 5, 9, 14]
    for er in elite_ranks:
        ax.plot(x0 + (er - 0.5) * w, ybar, marker="o", ms=5,
                color=OI["green"], zorder=3)
    ax.plot(x0 + (11 - 0.5) * w, ybar + 0.85, marker="v", ms=6,
            color=OI["vermillion"], zorder=3)
    ax.annotate("", xy=(x0 + (11 - 0.5) * w, ybar + 0.4),
                xytext=(x0 + (11 - 0.5) * w, ybar + 0.8),
                arrowprops=dict(arrowstyle="-|>", color=OI["vermillion"],
                                lw=1.0))
    ax.text(x0 + t * w / 2, ybar + 0.62, "top-$t$ prefix (certified)",
            ha="center", fontsize=7, color=OI["blue"])
    ax.text(x1, ybar + 0.62, "score rank →", ha="right", fontsize=7,
            color=INK)
    ax.text(x0 + (11 - 0.5) * w, ybar + 1.05, "new elite member",
            ha="center", fontsize=7, color=OI["vermillion"])
    ax.text(x0, ybar - 0.75, "green: true elite (top-$k$ labels)",
            fontsize=7, color=OI["green"])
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
    ax.text(0.9, 3.2,
            "selected-arm coverage $\\geq 1-\\alpha = 0.9$",
            fontsize=7.5, color=OI["blue"], fontweight="bold")
    ax.text(0.9, 2.3,
            "$E[L_{opp}] \\leq \\alpha\\,\\Delta_{max} = 0.1\\,\\Delta_{max}$ ; "
            "$P(L_{opp}=0) \\geq 0.9$", fontsize=7.5, color=OI["blue"],
            fontweight="bold")
    ax.text(0.6, 1.15,
            "scope: top-$t$ prefix opportunity loss ($t \\gg B=16$), marginal "
            "over dev/test;\nnot a BoN-16 regret bound; prefix-best semantics "
            "add $E[\\Delta_k]$; $t=\\infty$ if $q>m$ (cap fix)",
            fontsize=7, color=INK, linespacing=1.3)
    panel_label(ax, "d", dx=-0.06, dy=1.02)
    record("fig4", "d", "semantics", {
        "alpha_total": CTC2["alpha_total"], "alpha_per_arm": CTC2["alpha_per_arm"],
        "coverage_selected": 0.9, "loss_bound_coeff": 0.1,
        "n_schematic": n, "t_schematic": t},
        "ctc_gate_v2_summary.json", "alpha_total / alpha_per_arm / theorem")

    save(fig, "Figure4_ctc_certificates", HERE)
    PLOT["fig4"]["_axes"] = axes_bboxes(fig)


def main():
    fig1()
    fig2()
    fig3()
    fig4()
    (HERE / "v13_plot_data.json").write_text(
        json.dumps(PLOT, indent=1, ensure_ascii=False, sort_keys=True) + "\n")
    print("built v13 figures 1-4 + v13_plot_data.json")


if __name__ == "__main__":
    main()
