#!/usr/bin/env python3
"""Paper 1 V11 deck (2026-11-29): seven-question chain extended with independent studies
(Q7) and pre-registered mechanism interventions (Q8). DRAFT_NOT_SUBMITTED."""
from __future__ import annotations
from pathlib import Path
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE
from pptx.util import Inches, Pt

ROOT = Path(__file__).resolve().parents[2]
FIG8 = ROOT / "deliverables" / "figures" / "v8"
FIG11 = ROOT / "deliverables" / "figures" / "v11"
OUT = ROOT / "deliverables" / "ppt" / "proxy_function_gap_paper1_v11_20261129.pptx"
W, H = 13.333, 7.5
FONT = "Arial Unicode MS"
C = {"ink": "1A1A1A", "sub": "5D687A", "muted": "8B95A7", "line": "D9DEE6",
     "blue": "0F4D92", "blue2": "3775BA", "green": "009E73", "red": "D55E00",
     "gray": "767676", "violet": "725A9C", "gold": "E69F00", "bg": "FFFFFF", "soft": "F4F7FA",
     "blue_l": "EAF1F8", "green_l": "DDF3DE", "red_l": "F6CFCB", "violet_l": "F0EDF6", "gold_l": "FBF4E7"}


def rgb(k): return RGBColor.from_string(C[k])


def txt(slide, x, y, w, h, text, size=14, color="ink", bold=False, align=PP_ALIGN.LEFT, anchor=MSO_ANCHOR.TOP, ls=1.08):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame; tf.word_wrap = True; tf.vertical_anchor = anchor
    for i, ln in enumerate(text.split("\n")):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = align; p.line_spacing = ls
        r = p.add_run(); r.text = ln
        r.font.name = FONT; r.font.size = Pt(size); r.font.bold = bold; r.font.color.rgb = rgb(color)
    return tb


def bar(slide, x, y, w, h, color):
    sp = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    sp.fill.solid(); sp.fill.fore_color.rgb = rgb(color); sp.line.fill.background()
    return sp


def slide(prs):
    s = prs.slides.add_slide(prs.slide_layouts[6]); bar(s, 0, 0, W, H, "bg"); return s


def header(s, kicker, title):
    bar(s, 0.55, 0.5, 0.12, 0.62, "blue")
    txt(s, 0.8, 0.46, 11.8, 0.35, kicker, size=12, color="sub", bold=True)
    txt(s, 0.8, 0.78, 11.9, 0.7, title, size=24, color="ink", bold=True)
    bar(s, 0.8, 1.5, 11.73, 0.018, "line")


def chip(s, x, y, text, color):
    w = 0.42 + 0.085 * len(text)
    bar(s, x, y, w, 0.34, color + "_l")
    txt(s, x + 0.12, y + 0.03, w - 0.2, 0.28, text, size=11, color=color, bold=True)
    return x + w + 0.18


def picture(s, path, x, y, w):
    img = Image.open(path); ar = img.height / img.width
    s.shapes.add_picture(str(path), Inches(x), Inches(y), width=Inches(w), height=Inches(w * ar))


def main():
    prs = Presentation(); prs.slide_width = Inches(W); prs.slide_height = Inches(H)

    s = slide(prs); bar(s, 0, 0, W, 0.18, "blue")
    txt(s, 0.9, 1.75, 11.5, 1.4, "Decision value of sequence proxies tracks\nhigh-score tail reliability", size=33, color="ink", bold=True, ls=1.05)
    txt(s, 0.9, 3.25, 11.3, 0.8, "A connected question-to-evidence chain across biological design tasks — now tested on independent studies and pre-registered interventions", size=16, color="sub", ls=1.15)
    txt(s, 0.9, 4.25, 11.0, 0.5, "Paper 1 · V11 · evaluation/position · 2026-11-30 (round 3)", size=14, color="blue", bold=True)
    x = 0.9; x = chip(s, x, 5.0, "retrospective", "violet"); x = chip(s, x, 5.0, "independent studies", "gold"); chip(s, x, 5.0, "DRAFT_NOT_SUBMITTED", "red")
    txt(s, 0.9, 6.2, 11.5, 0.6, "T-cell · GB1 · GFP · AAV9 production · TEM-1 · mRNA · Cao endogenous TE · Ogden AAV2 liver tropism", size=13, color="sub")

    s = slide(prs); header(s, "PRINCIPLE", "Prediction accuracy ≠ selection correctness")
    txt(s, 0.8, 1.85, 11.7, 1.0, "A proxy is trained to minimize average error but deployed to choose a few candidates. The acceptance endpoint must be measured functional regret under an equal-budget control.", size=16, color="ink")
    bar(s, 0.8, 3.0, 11.73, 1.5, "soft")
    txt(s, 1.0, 3.2, 11.3, 1.1, "Regret  R = max Y(pool) − Y(selected)\nBoN(N) vs RandomN on the identical nested proposal prefix → isolates ranking value from candidate opportunity.", size=15, color="blue", bold=True, ls=1.2)
    txt(s, 0.8, 4.9, 11.7, 1.6, "Eight questions: equal-budget value → tail bottleneck → regression repair? → selection repair? → cross-task value → unifying diagnostic → independent study? → acting on the diagnostic?\nMAE and global Spearman are diagnostics, not substitutes.", size=14.5, color="sub", ls=1.25)

    s = slide(prs); header(s, "Q1–Q2 · POSITIVE + BOTTLENECK", "Equal-budget value coexists with a tail bottleneck")
    picture(s, FIG8 / "Figure1_v8_equal_budget_value.png", 0.8, 1.75, 6.0)
    picture(s, FIG8 / "Figure2_v8_tail_bottleneck.png", 6.9, 1.75, 5.6)
    txt(s, 0.8, 4.5, 11.7, 2.2, "T-cell r1 cap16 −1.705760 [−2.163445, −1.211914], all-20 Holm; r2 only cap4 Holm-robust.\nGlobal Spearman 0.591/0.529 falls to 0.206/0.144 in the predicted top16; winner flips in 15/16 pools.\nWithin-tail ranking loss = 2.480 of 3.316 (r1); 2.117 of 4.071 (r2) → the bottleneck is tail ordering.", size=13.5, color="ink", ls=1.25)

    s = slide(prs); header(s, "Q3–Q4 · FALSIFICATION", "Neither regression nor selection reweighting repairs the tail")
    picture(s, FIG8 / "Figure3_v8_regression_decision_dissociation.png", 0.8, 1.75, 6.0)
    picture(s, FIG8 / "Figure4_v8_upts_falsification.png", 6.9, 1.75, 5.6)
    txt(s, 0.8, 4.5, 11.7, 2.2, "50k adaptation: MAE 1.352→0.915 but cap16 regret +0.038929; ListNet gate-failing; HepG2 anchor +0.428897 worse.\nUPTS (mean − κ·std), fixed pool/scores/prefix: dual-direction auxiliary gate FAILED (HepG2→N50 −0.029558); T-cell labels never read.\nDisagreement ρ≈0.004–0.017 → 8th pre-registered falsification; residual tail loss needs information outside the frozen proxy.", size=13, color="ink", ls=1.22)

    s = slide(prs); header(s, "Q5 · CROSS-TASK", "When proxy ranking has value — and where it fails")
    picture(s, FIG8 / "Figure5_v8_cross_scenario_forest.png", 0.8, 1.7, 7.4)
    txt(s, 8.5, 1.85, 4.0, 4.8, "Positive: GB1 lnW −0.160894; GFP additive −0.2800 (beats CNN); AAV9 production −4.206431 (top1% recall only 18.75%).\nBoundary: TEM-1 Amp→cef 15/15 cross zero; stability +0.2838 harmful; indel 0/4; HEK null.\nFaceted by endpoint unit — no cross-unit pooling. lnW≠Kd; production≠tropism; brightness≠expression.", size=12.5, color="ink", ls=1.25)

    s = slide(prs); header(s, "Q6 · QUANTITATIVE DIAGNOSTIC", "Unified tail reliability tracks decision benefit")
    picture(s, FIG8 / "Figure6_v8_unified_tail_diagnostic.png", 0.8, 1.75, 8.6)
    txt(s, 9.6, 1.85, 2.95, 4.6, "Single top-decile recall metric recomputed on every frozen evaluation population (AAV top1% recall 0.1875 reproduced).\nρ = 0.879, permutation p = 0.00076; LOO ρ 0.83–0.95.\nGlobal ρ = 0.770; difference CI [0.00, 0.46] touches 0 → superiority suggestive, not confirmed.\nAssociational, n=10; independent rows now in Fig. 7c.", size=12, color="ink", ls=1.2)
    chip(s, 9.6, 6.5, "associational", "violet")

    s = slide(prs); header(s, "Q7 · NEW IN V11 · INDEPENDENT STUDIES", "The diagnostic survives contact with independent data — the proxy's value does not")
    picture(s, FIG11 / "Figure7_v11_independent_studies.png", 0.8, 1.7, 8.3)
    txt(s, 9.3, 1.8, 3.25, 5.4, "Cao endogenous TE (frozen 4-mer MLP, zero-shot; zero leakage vs 16.79M training sequences): PC3 −0.252 [−0.749, +0.063] (0.38%); HEK −0.118 (0.03%); muscle −0.084 (0.17%). All fail the pre-registered 10% magnitude.\nTail recall 0.166/0.131/0.067 — in the low-reliability cluster where the V10 map predicts weak benefit. The diagnostic anticipated the transfer failure.\nPrescription test: retraining on Cao's own gene-isolated train split lifts recall only 0.093→0.154; every arm null — an intrinsic endpoint limit.\nArchitecture ladder (panel d): transformer + evidential head is the first arm significant over random (2.20%, p=0.023) — 10× the frozen proxy, still far below the 10% threshold; recall stays 0.14.\nOgden: cap16 −3.685, 39.5%; tail recall 0.70 = evidence-map maximum; transformer-EDL 40.28% ≈ CNN 39.51%.\nExtended association n=18: ρ_tail = 0.818 (p=0.00004); ρ_global = 0.831 — superiority NOT established (reported honestly).", size=10, color="ink", ls=1.14)

    s = slide(prs); header(s, "Q8 · NEW IN V11 · PRE-REGISTERED INTERVENTIONS", "Acting on the decomposition changes decisions — with a quantified boundary")
    picture(s, FIG11 / "Figure8_v11_opportunity_coverage_decomposition.png", 0.8, 1.7, 7.6)
    txt(s, 8.6, 1.8, 3.95, 5.2, "Coverage (frozen T-cell scores, new estimand): opportunity loss falls monotonically to zero (−1.42 / −1.74 MRL, 16→64, CI excludes 0, p=0.0002) while within-tail loss grows by a comparable amount.\nNet: significant in repeat 2 (−0.996, p=0.0002), null in repeat 1 (−0.212, p=0.33) → coverage expansion pays off only when tail discrimination suffices.\nTRGS gate, two branches: Cao PC3 — dev calibration rejected the frozen proxy (ridge more reliable on dev: 0.272 vs 0.153); chosen fallback delivered the only significant test-half benefit (−0.585, p=0.0028); the gate's own increment directional (−0.467, p=0.17).\nOgden replication — gate TRUSTED the CNN (dev 0.713 vs 0.475) and the trusted arm beat the fallback on test (−0.534, p=0.001): dev calibration chose the winning arm in both directions.", size=10.5, color="ink", ls=1.16)

    s = slide(prs); header(s, "BOUNDARIES", "What this paper does not claim")
    txt(s, 0.8, 1.8, 11.7, 2.9, "• All retrospective; independent studies are retrospective independent studies, not prospective blind tests; no clinical or wet-lab efficacy.\n• Endpoint semantics frozen: Cao TE ≠ protein production ≠ MRL; Ogden tropism ≠ production ≠ clinical efficacy; the Ogden proxy is newly trained (new-task extension), not a frozen-proxy transfer.\n• The cross-scenario diagnostic is associational, not causal; the P2b 64-vs-16 comparison is not equal-budget in proposal cost; the P2a gate increment is directional, not confirmed.\n• No official COM / generative MBO equivalence on the fixed-pool measured-regret surface (disclosed).", size=13.5, color="ink", ls=1.28)
    bar(s, 0.8, 4.95, 11.73, 1.65, "soft")
    txt(s, 1.0, 5.1, 11.3, 1.4, "Pre-submission manual items: authors · affiliations · COI · licenses · target journal · data/code DOI · T3PO reference verification.\nContribution: an evaluation principle + a quantitatively supported cross-task tail diagnostic with an external test + an evidence map with explicit boundaries — not a universal design algorithm.", size=13, color="sub", ls=1.25)

    prs.save(OUT)
    print(f"saved {OUT} ({len(prs.slides._sldIdLst)} slides)")


if __name__ == "__main__":
    main()
