#!/usr/bin/env python3
"""RGS methods-paper deck (2026-11-30). DRAFT_NOT_SUBMITTED."""
from __future__ import annotations
from pathlib import Path
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE
from pptx.util import Inches, Pt

ROOT = Path(__file__).resolve().parents[2]
FIG = ROOT / "deliverables" / "figures" / "v12"
OUT = ROOT / "deliverables" / "ppt" / "proxy_function_gap_rgs_methods_v1_20261130.pptx"
W, H = 13.333, 7.5
FONT = "Arial Unicode MS"
C = {"ink": "1A1A1A", "sub": "5D687A", "line": "D9DEE6", "blue": "0F4D92", "teal": "238A7A",
     "green": "009E73", "red": "D55E00", "gray": "767676", "violet": "725A9C", "gold": "E69F00",
     "bg": "FFFFFF", "soft": "F4F7FA", "blue_l": "EAF1F8", "red_l": "F6CFCB", "gold_l": "FBF4E7"}


def rgb(k): return RGBColor.from_string(C[k])


def txt(s, x, y, w, h, text, size=14, color="ink", bold=False, align=PP_ALIGN.LEFT, ls=1.1):
    tb = s.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame; tf.word_wrap = True
    for i, ln in enumerate(text.split("\n")):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = align; p.line_spacing = ls
        r = p.add_run(); r.text = ln
        r.font.name = FONT; r.font.size = Pt(size); r.font.bold = bold; r.font.color.rgb = rgb(color)
    return tb


def bar(s, x, y, w, h, color):
    sp = s.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    sp.fill.solid(); sp.fill.fore_color.rgb = rgb(color); sp.line.fill.background()
    return sp


def slide(prs):
    s = prs.slides.add_slide(prs.slide_layouts[6]); bar(s, 0, 0, W, H, "bg"); return s


def header(s, kicker, title):
    bar(s, 0.55, 0.5, 0.12, 0.62, "blue")
    txt(s, 0.8, 0.46, 11.8, 0.35, kicker, size=12, color="sub", bold=True)
    txt(s, 0.8, 0.78, 11.9, 0.7, title, size=24, color="ink", bold=True)
    bar(s, 0.8, 1.5, 11.73, 0.018, "line")


def picture(s, path, x, y, w):
    img = Image.open(path); ar = img.height / img.width
    s.shapes.add_picture(str(path), Inches(x), Inches(y), width=Inches(w), height=Inches(w * ar))


def main():
    prs = Presentation(); prs.slide_width = Inches(W); prs.slide_height = Inches(H)
    s = slide(prs); bar(s, 0, 0, W, 0.18, "blue")
    txt(s, 0.9, 1.8, 11.5, 1.4, "Reliability-Gated Selection (RGS)", size=34, color="ink", bold=True)
    txt(s, 0.9, 3.2, 11.3, 0.9, "Deploy sequence proxies only where their high-score tail is trustworthy:\na pre-registered, held-out-calibrated gate that selects the better selector and delivers equal-budget functional benefit", size=16, color="sub", ls=1.2)
    txt(s, 0.9, 4.5, 11.0, 0.5, "Methods paper · V1 · 2026-11-30 · DRAFT_NOT_SUBMITTED", size=14, color="blue", bold=True)
    txt(s, 0.9, 5.4, 11.5, 0.8, "7 surfaces · 5/7 better-arm selection · 4 surfaces significant over random\nquasi-prospective anchor (GSE349290) · calibration-hygiene negative control · coverage ablation", size=13, color="sub", ls=1.25)

    s = slide(prs); header(s, "METHOD", "RGS: calibrate trust on held-out data, then deploy once")
    txt(s, 0.8, 1.8, 11.7, 3.6, "1  Split surface by biological cluster: train / dev / test = 50/25/25 (deterministic hash).\n2  Train simple additive fallback on TRAIN only; frozen proxy trained elsewhere.\n3  On DEV (unseen by both): tail recall r and equal-budget regret R for proxy and fallback.\n4  GATE: trust proxy iff r_proxy > r_fallback AND R_proxy < R_fallback; else fall back.\n5  Deploy selected selector with BoN-16 on frozen TEST; cluster-bootstrap intervals.\n6  Optional coverage lever: expand proposals only where tail discrimination suffices.", size=15, color="ink", ls=1.35)
    bar(s, 0.8, 5.6, 11.73, 1.2, "soft")
    txt(s, 1.0, 5.75, 11.3, 0.9, "Pre-registration discipline: hashed protocol before computation; success/failure rules honored both ways; flawed runs retained as negative controls. The discipline is a reusable methodological artifact.", size=13, color="sub", ls=1.25)

    s = slide(prs); header(s, "RESULT 1", "RGS selects the better selector on 5/7 surfaces; benefit where the tail is reliable")
    picture(s, FIG / "Figure1_rgs_multisurface.png", 0.8, 1.7, 8.6)
    txt(s, 9.6, 1.8, 2.95, 4.8, "Significant over random:\nT-cell r1 22.8% (p=0.0004)\nT-cell r2 6.8% (p=0.043)\nHepG2 20.5% (p=0.008)\nOgden 47.4% (p=0.0004)\n\nMisses (Cao, GSE349290) lie on surfaces where no selector is significant — gate errors cost nothing there.", size=11.5, color="ink", ls=1.25)

    s = slide(prs); header(s, "RESULT 2 · ABLATIONS", "The active ingredient is calibration hygiene, not the signal")
    picture(s, FIG / "Figure2_rgs_ablations.png", 0.8, 1.7, 8.6)
    txt(s, 9.6, 1.8, 2.95, 4.8, "Signal ablation: tail-recall and Spearman gates agree on all 7 surfaces (0 disagreements).\n\nCalibration negative control: training the fallback on dev itself collapses better-arm selection to 3/7; fixing the leakage restores 5/7.\n\nCoverage: opportunity falls to 0 (p=0.0002), within-tail rises; net benefit only where discrimination suffices.", size=11.5, color="ink", ls=1.25)

    s = slide(prs); header(s, "RESULT 3 · EXTERNAL BOUNDS", "The gate declines where the tail is intrinsically unreliable")
    picture(s, FIG / "Figure3_external_bounds.png", 0.8, 1.7, 8.6)
    txt(s, 9.6, 1.8, 2.95, 4.8, "GSE349290 (public 2026-11-13, same-endpoint polysome MRL): gate correctly declines (dev recall 0.060 vs 0.217); no selector significant.\n\nCao architecture ladder: transformer+EDL first significant-over-random arm (2.2%, p=0.023) but far below the 10% threshold — architecture cannot cross an intrinsic tail limit.\n\nStudy-level association ρ=0.927 (p=0.00013).", size=11, color="ink", ls=1.22)

    s = slide(prs); header(s, "BASELINES & SCOPE", "Conservatism buys no selection value; claims are bounded")
    txt(s, 0.8, 1.8, 11.7, 3.4, "COM-style conservative objective and pure one-hot ridge, identical training data and protocol: indistinguishable from or inferior to the plain proxy on the fixed-pool surface; both beat random. Training-objective conservatism buys no selection value.\n\nScope: retrospective analyses; GSE349290 is a retrospective external test, not a prospective blind test. The gate is a study-level decision bounded by fallback quality and endpoint tail reliability. Coverage comparison is not equal-budget in proposal cost. Generative pool-external MBO remains uncomparated.\n\nRelease: gate + hashed protocols + equal-budget harness as a reusable acceptance standard.", size=14, color="ink", ls=1.3)
    bar(s, 0.8, 5.5, 11.73, 1.3, "soft")
    txt(s, 1.0, 5.65, 11.3, 1.0, "Take-home: measure functional regret under equal-budget controls — and make the trust decision a calibrated, pre-registered, held-out comparison. RGS turns the acceptance standard into a deployable policy.", size=13.5, color="blue", bold=True, ls=1.25)

    prs.save(OUT)
    print(f"saved {OUT} ({len(prs.slides._sldIdLst)} slides)")


if __name__ == "__main__":
    main()
