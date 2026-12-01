#!/usr/bin/env python3
"""V13.1 main figures (2026-12-01): v13 four figures + two new frozen results.

Independent successor of build_v13_figures.py (which is kept untouched).
Overwrites the same-named Figure1/3/4 deliverables; Figure2 is rebuilt by
calling the untouched v13 builder so its bytes stay identical to v13.

Updates vs v13:
  Figure1  b: 17-surface forest (+ eTIS GSE324577, gated = train-only 4-mer
              ridge fallback, 73.75%, p=0.0004, significant filled);
           c: v3.1 counts recomputed from frozen JSONs over 17 surfaces
              (16 frozen v3.1 rows + eTIS): 13 significant / 11 correct /
              10 significant-and-correct.
  Figure3  a: 35M paired ablation points (hollow, connected) on the three
              external benefit surfaces; 8M remains the headline;
           e: NEW eTIS panel (proxy -24.06% n.s. vs fallback 73.75%
              p=0.0004, gate-rejection arrow, 50 nt window blind spot).
  Figure4  a: + eTIS certificate point (t_p=1500, t_f=1348, reject region);
           b: 13 shared surfaces, CTC v2 11/13 (CTC v1 not run on eTIS).
  Figure2  unchanged (deterministic v13 rebuild).

All numbers read from frozen JSONs in source_data/ (read-only). Every plotted
datum dumped to v13_1_plot_data.json with source file + JSON path; source
hashes in source_manifest_v13_1.json. Style inherited from figure_style_v13
(Okabe-Ito, >=7 pt, filled=significant / hollow=n.s., vector fonts,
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
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
from matplotlib.lines import Line2D

import build_v13_figures as v13
from figure_style_v13 import (OI, INK, GRID, WHITE, apply_style, panel_label,
                              clean, sig_kwargs, save)

HERE = Path(__file__).resolve().parent
SRC = HERE / "source_data"


def load(name):
    return json.loads((SRC / name).read_text())


ETIS = load("etis_summary.json")
ETIS_GATE = load("etis_gate_audit.json")
ETIS_CTC = load("etis_ctc_audit.json")
ETIS_BOUND = load("etis_boundary_diagnosis.json")
ETIS_SUB6 = load("etis_secondary_sub6.json")
ETIS_PROTO = load("etis_frozen_protocol.json")
SCALE = load("esm_scale_summary.json")
SCALE_PS = {r["surface"]: load(f"esm_scale_{r['surface']}.json")
            for r in SCALE["rows"]}

V31 = v13.V31
SURF31 = v13.SURF31
PS31 = v13.PS31
LABEL = dict(v13.LABEL)
LABEL["etis"] = "eTIS TIE (fallback ridge)"

PLOT = {}


def record(fig, panel, key, value, source, path):
    PLOT.setdefault(fig, {}).setdefault(panel, {})[key] = {
        "value": value, "source": source, "path": path}


def rel_ci_pct(delta_ci, random_regret):
    lo, hi = delta_ci
    return [-100.0 * hi / random_regret, -100.0 * lo / random_regret]


def etis_row():
    """eTIS as a 17th forest row, derived only from frozen eTIS JSONs."""
    R = ETIS["arms"]["random_n"]["mean_regret"]
    con = ETIS["contrasts"]["rgs_minus_random"]
    rel = ETIS["arms"]["rgs"]["relative_regret_reduction_pct"]
    deg = (ETIS_GATE["degeneracy"]["cnn"]["degenerate"]
           or ETIS_GATE["degeneracy"]["ridge"]["degenerate"])
    return {
        "surface": "etis",
        "rel_pct": rel,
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
    """Recompute 17-surface counts from frozen rows (never hard-coded)."""
    sig = sum(r["significant_benefit"] for r in V31["rows"])
    cor = sum(r["selected_better_arm"] for r in V31["rows"])
    sb = sum(r["significant_benefit"] and r["selected_better_arm"]
             for r in V31["rows"])
    assert sig == 12 and cor == 10 and sb == V31["S3_significant_and_better_count"] == 9
    e = ETIS_ROW
    return (sig + int(e["significant"]), cor + int(e["selected_better_arm"]),
            sb + int(e["significant"] and e["selected_better_arm"]))


# ---------------------------------------------------------------- Figure 1
def fig1():
    apply_style()
    fig = plt.figure(figsize=(7.2, 6.0))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 3.45],
                          width_ratios=[2.55, 1.0],
                          left=0.155, right=0.985, top=0.965, bottom=0.07,
                          hspace=0.40, wspace=0.30)

    # ---- panel a: gate flow schematic (unchanged from v13)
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

    # ---- panel b: 17-surface forest (16 frozen v3.1 + eTIS), sorted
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
        # frozen percentile cluster-bootstrap CI drawn verbatim: for
        # scenario_gb1 and eTIS the frozen CI does not contain the point
        # estimate (small-cluster percentile bootstrap skew); disclosed.
        ax.plot([ci[0], ci[1]], [yi, yi], color=col, lw=1.1, zorder=3)
        for cx in ci:
            ax.plot([cx, cx], [yi - 0.12, yi + 0.12], color=col, lw=1.1,
                    zorder=3)
        ax.plot(rel, yi, marker="o", ms=5.5, zorder=4, **kw)
        if deg:
            ax.plot(-6.6, yi, marker="D", ms=4.2, color=OI["purple"],
                    zorder=5, clip_on=False)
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
    ax.set_xlabel("gated relative regret reduction vs RandomN (%)")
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
    ]
    ax.legend(handles=handles, loc="lower right", fontsize=7,
              borderaxespad=0.4)
    PLOT["fig1"]["b"]["_order"] = [e["surface"] for e in entries]

    # ---- panel c: counts v1 -> v3.1 (17 surfaces, recomputed)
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
    v31_sig, v31_cor, v31_sigbetter = v31_17_counts()
    v1_cor = v13.V1["gate_selected_better_arm_count"]
    v2_cor = v1_cor + v13.V2["v2_gate_selected_better_arm_count"]
    v30_cor = sum(r["selected_better_arm"] for r in v13.V30["rows"])
    versions = ["v1\n(n=7)", "v1+v2\n(n=12)", "v3.0\n(n=14)", "v3.1\n(n=17)"]
    sigs = [v1_sig, v2_sig, v30_sig, v31_sig]
    cors = [v1_cor, v2_cor, v30_cor, v31_cor]
    sb = [v1_sigbetter, v2_sigbetter, v30_sigbetter, v31_sigbetter]
    x = np.arange(4)
    w = 0.26
    ax.bar(x - w, sigs, w, color=OI["sky"], zorder=3,
           label="significant benefit")
    ax.bar(x, cors, w, color=OI["green"], zorder=3, label="correct arm")
    ax.bar(x + w, sb, w, color=OI["blue"], zorder=3,
           label="sig. & correct arm")
    for xi, a, c, b in zip(x, sigs, cors, sb):
        ax.text(xi - w, a + 0.25, str(a), ha="center", fontsize=7, color=INK)
        ax.text(xi, c + 0.25, str(c), ha="center", fontsize=7, color=INK)
        ax.text(xi + w, b + 0.25, str(b), ha="center", fontsize=7, color=INK)
    ax.axhline(V31["S3_target"], color=OI["vermillion"], lw=0.9, ls="--",
               zorder=2)
    ax.set_xticks(x)
    ax.set_xticklabels(versions, fontsize=7)
    ax.set_ylabel("surfaces (count)")
    ax.set_ylim(0, 15.5)
    ax.set_xlabel("v3.1 = 16 frozen + eTIS", fontsize=7)
    from matplotlib.patches import Patch
    ax.legend(handles=[
        Patch(color=OI["sky"], label="significant"),
        Patch(color=OI["green"], label="correct arm"),
        Patch(color=OI["blue"], label="sig. & correct"),
        Line2D([], [], color=OI["vermillion"], lw=0.9, ls="--",
               label="S3 target $\\geq$7")],
        loc="upper left", fontsize=7)
    clean(ax)
    panel_label(ax, "c", dx=-0.22, dy=1.03)
    record("fig1", "c", "counts", {
        "versions_n": [7, 12, 14, 17], "significant": sigs,
        "correct_arm": cors,
        "significant_and_correct": sb, "correct_arm_17": v31_cor,
        "s3_target": V31["S3_target"]},
        "rgs_v1_1_summary.json / rgs_v2_summary.json / rgs_v3_0_summary.json / "
        "rgs_v3_1_summary.json / etis_summary.json / etis_gate_audit.json",
        "contrasts.rgs_minus_random + gate_selected_better_arm; "
        "all_rgs_significant_benefit_count; rows; S3_*; eTIS contrasts + "
        "selected_better_arm_mechanical")

    save(fig, "Figure1_rgs_v3_multisurface", HERE)
    PLOT["fig1"]["_axes"] = v13.axes_bboxes(fig)


# ---------------------------------------------------------------- Figure 3
def fig3():
    apply_style()
    fig = plt.figure(figsize=(7.2, 7.5))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.0, 0.95],
                          left=0.09, right=0.985, top=0.955, bottom=0.075,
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
        R35 = sps["arms"]["random"]["mean_regret"]
        rel35 = sr["rel_pct_35m"]
        ci35 = rel_ci_pct(sr["ci95_35m"], R35)
        # 8M headline (filled, significant) with frozen CI
        ax.errorbar(rel, yi + 0.22, xerr=[[rel - ci[0]], [ci[1] - rel]],
                    fmt="o", ms=6, capsize=2.5, lw=1.2, ecolor=OI["blue"],
                    zorder=4, **sig_kwargs(OI["blue"], True))
        # 35M paired ablation: hollow point + connector (paired delta n.s.)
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
            "random_regret_35m": R35,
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

    # ---- panel b: GSE349290 gate correctly declines (unchanged from v13)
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

    # ---- panel c: Cao architecture ladder (unchanged from v13)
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

    # ---- panel d: HEK N50 data volume x benefit (unchanged from v13)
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

    # ---- panel e: NEW eTIS quasi-prospective boundary (gate rejects proxy)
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

    save(fig, "Figure3_external", HERE)
    PLOT["fig3"]["_axes"] = v13.axes_bboxes(fig)


# ---------------------------------------------------------------- Figure 4
def fig4():
    apply_style()
    fig = plt.figure(figsize=(7.2, 5.6))
    gs = fig.add_gridspec(2, 2, left=0.09, right=0.985, top=0.94, bottom=0.09,
                          hspace=0.55, wspace=0.28)

    # ---- panel a: t_primary vs t_fallback, 19 surfaces (18 + eTIS)
    ax = fig.add_subplot(gs[0, 0])
    pts = []
    for r in v13.CTC2["rows"]:
        s = r["surface"]
        deg = SURF31[s]["deg_primary"] or SURF31[s]["deg_fallback"]
        pts.append({"surface": s, "tp": r["t_primary"], "tf": r["t_fallback"],
                    "trusts": r["ctc_trusts"],
                    "better": r["selected_better_arm"], "deg": deg,
                    "family": "v1_seven"})
    for r in v13.CTCE["rows"]:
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
        "rbm20_loc": (1.12, 0.90), "etis": (1.16, 0.80),
    }
    short = {"ogden": "Ogden", "rad51d_esm": "RAD51D", "cao_pc3": "Cao PC3",
             "gse349290": "GSE349290", "scenario_aav9": "AAV9",
             "scenario_gfp": "GFP", "rbm20_loc": "RBM20 loc", "etis": "eTIS"}
    for p in pts:
        if p["surface"] in annotate:
            fx, fy = annotate[p["surface"]]
            ax.text(p["tp"] * fx, p["tf"] * fy, short[p["surface"]],
                    fontsize=7, color=INK, ha="left", va="center")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*lims)
    ax.set_ylim(*lims)
    ax.set_xlabel("$t_{primary}$ (dev elite-rank certificate) · 19 surfaces")
    ax.set_ylabel("$t_{fallback}$")
    ax.text(0.98, 0.02,
            "trust iff $t_p \\leq t_f$ · per-arm α/2=0.05\n"
            "coverage $\\geq$0.9 (union bound)",
            transform=ax.transAxes, fontsize=7, ha="right", va="bottom",
            color=INK, linespacing=1.3)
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
           "ctc_gate_v2_summary.json / ctc_v2_extended_summary.json / "
           "rgs_v3_1_summary.json / etis_ctc_audit.json / etis_gate_audit.json / "
           "etis_summary.json",
           "rows.t_primary / t_fallback / trusts / selected_better_arm ; "
           "degeneracy ; etis ctc.cnn.t / ctc.ridge.t / trusts_primary ; "
           "mechanical_better_arm")

    # ---- panel b: correct-arm counts, 13 shared surfaces (12 + eTIS)
    ax = fig.add_subplot(gs[0, 1])
    rgs12 = v13.V1["gate_selected_better_arm_count"] + v13.V2["v2_gate_selected_better_arm_count"]
    ctcv1_7 = v13.CTC2["v1_selected_better_arm_count"]
    ctcv1_v2five = 0
    for r in v13.CTCE["rows"]:
        if r["family"] != "v2_multisurface":
            continue
        trust_v1 = r["t_primary_v1_recomputed"] <= r["t_fallback_v1_recomputed"]
        sel = "primary" if trust_v1 else "fallback"
        if sel == r["mechanical_better_arm"]:
            ctcv1_v2five += 1
    ctcv1_12 = ctcv1_7 + ctcv1_v2five
    ctcv2_7 = v13.CTC2["selected_better_arm_count"]
    ctcv2_v2five = sum(r["selected_better_arm_mechanical"] for r in v13.CTCE["rows"]
                       if r["family"] == "v2_multisurface")
    ctcv2_12 = ctcv2_7 + ctcv2_v2five
    rgs13 = rgs12 + int(ETIS_ROW["selected_better_arm"])
    ctcv2_13 = ctcv2_12 + int(etis_ctc_better)
    methods = ["RGS\n(v1+v2+eTIS)", "CTC v1\n(α=0.1/arm)", "CTC v2\n(α/2/arm)"]
    counts = [rgs13, ctcv1_12, ctcv2_13]
    dens = [13, 12, 13]
    cols = [OI["orange"], OI["sky"], OI["blue"]]
    ax.bar(range(3), counts, width=0.5, color=cols, zorder=3)
    for i, (c, d) in enumerate(zip(counts, dens)):
        ax.text(i, c + 0.3, f"{c}/{d}", ha="center", fontsize=7, color=INK)
    ax.axhline(13, color=GRID, lw=0.9, ls=":", zorder=2)
    ax.set_xticks(range(3))
    ax.set_xticklabels(methods, fontsize=7)
    ax.set_ylabel("selected better arm (count)")
    ax.set_ylim(0, 18.5)
    esm_rows = [r for r in v13.CTCE["rows"] if r["family"] != "v2_multisurface"]
    esm_trust_esm = sum(r["ctc_v2_trusts"] for r in esm_rows)
    esm_sound = sum(r["decision_quality_class"] == "structurally_sound"
                    for r in esm_rows)
    p5 = v13.CTCE["predictions"]["P5_mc_immunity"]["observed"]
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
            linespacing=1.3)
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

    # ---- panel c: study-level association (unchanged from v13)
    ax = fig.add_subplot(gs[1, 0])
    fam_color = {"T-cell": OI["blue"], "Cao endogenous TE": OI["blue"],
                 "Ogden AAV2 tropism": OI["purple"], "GB1": OI["green"],
                 "GFP": OI["green"], "AAV9 production": OI["purple"],
                 "HEK293T N50": OI["blue"], "HepG2 defined": OI["blue"],
                 "mRNA stability": OI["sky"], "TEM-1": OI["orange"]}
    rows = v13.STUDY["study_rows"]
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
            f"ρ = {v13.STUDY['rho_tail']:.3f}, p = {v13.STUDY['p_tail']:.5f}\n"
            f"n = {v13.STUDY['n_studies']} studies (pseudo-replication removed)",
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
        "rows": rows, "rho_tail": v13.STUDY["rho_tail"],
        "p_tail": v13.STUDY["p_tail"],
        "n_studies": v13.STUDY["n_studies"], "ols_coef": list(coef)},
        "study_level_summary.json", "study_rows / rho_tail / p_tail / n_studies")

    # ---- panel d: certificate semantics schematic (unchanged from v13)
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
    ax.text(x0 + (11 - 0.5) * w, ybar + 1.75, "new elite member",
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
    ax.text(0.6, 0.70,
            "scope: top-$t$ prefix opportunity loss ($t \\gg B=16$), marginal "
            "over dev/test;\nnot a BoN-16 regret bound; prefix-best semantics "
            "add $E[\\Delta_k]$; $t=\\infty$ if $q>m$ (cap fix)",
            fontsize=7, color=INK, linespacing=1.3)
    panel_label(ax, "d", dx=-0.06, dy=1.02)
    record("fig4", "d", "semantics", {
        "alpha_total": v13.CTC2["alpha_total"],
        "alpha_per_arm": v13.CTC2["alpha_per_arm"],
        "coverage_selected": 0.9, "loss_bound_coeff": 0.1,
        "n_schematic": n, "t_schematic": t},
        "ctc_gate_v2_summary.json", "alpha_total / alpha_per_arm / theorem")

    save(fig, "Figure4_ctc_certificates", HERE)
    PLOT["fig4"]["_axes"] = v13.axes_bboxes(fig)


NEW_SOURCES = {
    "etis_summary.json": "paper1_etis_quasiprospective_v1/results/summary.json "
                         "(local copy .pool_staging/etis_staging/round3/summary.json)",
    "etis_gate_audit.json": "paper1_etis_quasiprospective_v1/results/gate_audit.json "
                            "(local copy .pool_staging/etis_staging/round3/gate_audit.json)",
    "etis_ctc_audit.json": "paper1_etis_quasiprospective_v1/results/ctc_audit.json "
                           "(local copy .pool_staging/etis_staging/round3/ctc_audit.json)",
    "etis_boundary_diagnosis.json": "paper1_etis_quasiprospective_v1/results/"
                                    "boundary_diagnosis.json (local copy "
                                    ".pool_staging/etis_staging/round3/boundary_diagnosis.json)",
    "etis_frozen_protocol.json": "paper1_etis_quasiprospective_v1/protocol/"
                                 "etis_frozen_protocol.json (SHA-256 212fb242...c5973; "
                                 "local copy .pool_staging/etis_staging/etis_frozen_protocol.json)",
    "etis_secondary_sub6.json": "paper1_etis_quasiprospective_v1/results/secondary_sub6.json "
                                "(local copy .pool_staging/etis_staging/round3/secondary_sub6.json)",
    "esm_scale_summary.json": "paper1_esm_scale_ablation_v1/results/summary.json "
                              "(local copy .pool_staging/esm_scale_staging/results/summary.json)",
    "esm_scale_gba1.json": "paper1_esm_scale_ablation_v1/results/gba1.json "
                           "(local copy .pool_staging/esm_scale_staging/results/gba1.json)",
    "esm_scale_rad51d.json": "paper1_esm_scale_ablation_v1/results/rad51d.json "
                             "(local copy .pool_staging/esm_scale_staging/results/rad51d.json)",
    "esm_scale_gck_missense.json": "paper1_esm_scale_ablation_v1/results/gck_missense.json "
                                   "(local copy .pool_staging/esm_scale_staging/results/"
                                   "gck_missense.json)",
}


def write_manifest():
    old = json.loads((HERE / "source_manifest.json").read_text())
    files = dict(old["files"])
    for name, origin in NEW_SOURCES.items():
        b = (SRC / name).read_bytes()
        files[name] = {"sha256": hashlib.sha256(b).hexdigest(),
                       "bytes": len(b), "origin": origin}
    man = {"created": "2026-12-01",
           "remote_base": old["remote_base"],
           "note": "v13.1 superset of the v13 manifest: all v13 frozen sources "
                   "plus eTIS quasi-prospective and ESM2 scale-ablation frozen "
                   "JSONs (byte-identical local staging copies). No source file "
                   "was modified.",
           "files": files}
    (HERE / "source_manifest_v13_1.json").write_text(
        json.dumps(man, indent=1, ensure_ascii=False, sort_keys=True) + "\n")


def main():
    fig1()
    v13.fig2()                      # untouched v13 builder -> identical bytes
    PLOT["fig2"] = v13.PLOT["fig2"]
    fig3()
    fig4()
    (HERE / "v13_1_plot_data.json").write_text(
        json.dumps(PLOT, indent=1, ensure_ascii=False, sort_keys=True) + "\n")
    write_manifest()
    print("built v13.1 figures 1-4 + v13_1_plot_data.json + source_manifest_v13_1.json")


if __name__ == "__main__":
    main()