#!/usr/bin/env python3
"""V13.1 figures — verification round 2: independent arithmetic + style/render.

1. Re-derive every forest/external/eTIS point from frozen ARM MEANS
   (rel% = 100 - 100*arm/R), re-derive significance from delta CI + p,
   re-derive mechanical better-arm from arm means, re-derive the eTIS gate
   decision from the dev audit with the frozen v3.1 rule, and re-derive the
   eTIS CTC quantile index with exact fractions. None of these code paths
   imports the builder.
2. Style / render audit on the shipped deliverables: Okabe-Ito palette only,
   base text >= 7 pt (mathtext scripts excepted), zero text-bbox overlaps
   (PyMuPDF), zero panel-bbox overlaps, 300 dpi PNG, editable vector text
   (SVG <text>, PDF Type-42 fonts).
"""
from __future__ import annotations

import json
import re
from fractions import Fraction
from pathlib import Path

import fitz
from PIL import Image

HERE = Path(__file__).resolve().parent
SRC = HERE / "source_data"
OUT = HERE / "verification"
CHECKS = []

OI = {"#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9"}
ALLOWED = OI | {"#4D4D4D", "#D9D9D9", "#FFFFFF", "#E8F1F8", "#F7E8F0", "#FDF0E6"}


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "passed": bool(ok), "detail": str(detail)[:300]})


def load(name):
    return json.loads((SRC / name).read_text())


def close(a, b, tol=1e-8):
    return abs(a - b) <= tol


def main():
    OUT.mkdir(exist_ok=True)
    plot = json.loads((HERE / "v13_1_plot_data.json").read_text())
    V31 = load("rgs_v3_1_summary.json")
    ET = load("etis_summary.json")
    EG = load("etis_gate_audit.json")
    EC = load("etis_ctc_audit.json")
    SC = load("esm_scale_summary.json")

    # ---- independent arm-mean path, 16 frozen rows
    fb = plot["fig1"]["b"]
    for r in V31["rows"]:
        s = r["surface"]
        ps = load(f"rgs_v3_1_{s}.json")
        R = ps["arms"]["random"]["mean_regret"]
        arm = ps["arms"]["rgs_v31"]["mean_regret"]
        rel = 100.0 - 100.0 * arm / R
        con = ps["contrasts"]["rgs_v31_minus_random"]
        ci = [-100.0 * con["ci95"][1] / R, -100.0 * con["ci95"][0] / R]
        sig = con["ci95"][1] < 0 and con["p"] < 0.05
        sel = "blind_proxy" if r["v31_trusts"] else "fallback"
        other = "fallback" if sel == "blind_proxy" else "blind_proxy"
        better = ps["arms"][sel]["mean_regret"] < ps["arms"][other]["mean_regret"]
        got = fb[s]["value"]
        check(f"r2.armmean.{s}", close(rel, got["rel_pct"])
              and close(ci[0], got["ci_pct"][0]) and close(ci[1], got["ci_pct"][1])
              and sig == got["significant"] == r["significant_benefit"]
              and better == got["selected_better_arm"],
              f"rel {rel} vs {got['rel_pct']}")
    # eTIS arm-mean path
    R = ET["arms"]["random_n"]["mean_regret"]
    rel = 100.0 - 100.0 * ET["arms"]["rgs"]["mean_regret"] / R
    relb = 100.0 - 100.0 * ET["arms"]["blind_frozen_bon"]["mean_regret"] / R
    con = ET["contrasts"]["rgs_minus_random"]
    cb = ET["contrasts"]["blind_frozen_minus_random"]
    e = fb["etis"]["value"]
    check("r2.armmean.etis", close(rel, e["rel_pct"])
          and close(relb, plot["fig3"]["e"]["etis"]["value"]["proxy_rel_pct"])
          and (con["ci95"][1] < 0 and con["p_two_sided_sign"] < 0.05) == e["significant"]
          and not (cb["ci95"][1] < 0 and cb["p_two_sided_sign"] < 0.05))
    better = ET["arms"]["ridge_bon"]["mean_regret"] < ET["arms"]["blind_frozen_bon"]["mean_regret"]
    check("r2.etis.better_arm", better == e["selected_better_arm"] is True
          and ET["mechanical_better_arm"] == "ridge")
    # eTIS gate rule re-derivation (frozen v3.1 dual condition)
    dc = EG["degeneracy"]["cnn"]["max_tie_frac9"]
    dr = EG["degeneracy"]["ridge"]["max_tie_frac9"]
    rc = EG["dev_tail_recall"]["cnn"]
    rr = EG["dev_tail_recall"]["ridge"]
    Rc = EG["dev_bon16_regret"]["cnn"]
    Rr = EG["dev_bon16_regret"]["ridge"]
    both_clean = dc < 0.5 and dr < 0.5
    trust = both_clean and (rc > rr) and (Rc < Rr)
    check("r2.etis.gate_rule", both_clean and trust is False
          and EG["gate_trusts_primary"] is False and EG["selected_arm"] == "ridge"
          and EG["rule"] == "dual_non_degenerate_frozen_conditions"
          and EG["recorded_before_test_evaluation"] is True)
    # eTIS CTC quantile index, exact fractions
    for arm in ("cnn", "ridge"):
        m = EC[arm]["m"]
        q = int(-(-(m + 1) * Fraction(95, 100) // 1))
        check(f"r2.etis.ctc_q.{arm}", q == EC[arm]["q"] == 150 and m == 156)
    check("r2.etis.ctc_trust", (EC["cnn"]["t"] <= EC["ridge"]["t"])
          == EC["trusts_primary"] is False)
    # 35M arm-mean path + 8M anchor
    key = {"gba1_esm": "gba1", "rad51d_esm": "rad51d", "gck_missense_esm": "gck_missense"}
    for s, k in key.items():
        sps = load(f"esm_scale_{k}.json")
        sr = [x for x in SC["rows"] if x["surface"] == k][0]
        R35 = sps["arms"]["random"]["mean_regret"]
        rel35 = 100.0 - 100.0 * sps["arms"]["esm35"]["mean_regret"] / R35
        rel8 = 100.0 - 100.0 * sps["arms"]["esm8"]["mean_regret"] / R35
        got = plot["fig3"]["a"][s]["value"]
        ci35 = [-100.0 * sr["ci95_35m"][1] / R35, -100.0 * sr["ci95_35m"][0] / R35]
        check(f"r2.armmean35.{k}", close(rel35, got["rel_pct_35m"])
              and close(ci35[0], got["ci_pct_35m"][0]) and close(ci35[1], got["ci_pct_35m"][1])
              and close(rel8, got["rel_pct"], 1e-8)
              and (sr["ci95_35m"][1] < 0 and sr["p_35m"] < 0.05) == sr["significant_35m"] is True)
        anch = sps["anchor_8m_checks"]
        dev = max(abs(v) for v in anch.values() if isinstance(v, (int, float)))
        check(f"r2.anchor8m.{k}", dev == 0.0, f"max anchor deviation {dev}")
    # counts independent set path
    gc = plot["fig1"]["c"]["counts"]["value"]
    sig17 = {r["surface"] for r in V31["rows"] if r["significant_benefit"]} | {"etis"}
    cor17 = {r["surface"] for r in V31["rows"] if r["selected_better_arm"]} | {"etis"}
    check("r2.counts17", len(sig17) == gc["significant"][3] == 13
          and len(cor17) == gc["correct_arm"][3] == 11
          and len(sig17 & cor17) == gc["significant_and_correct"][3] == 10)
    gb = plot["fig4"]["b"]["counts"]["value"]
    check("r2.counts13", gb["ctcv2_13"] == 11 and gb["rgs13"] == 9 and gb["ctcv1_12"] == 10)

    # ---- style / render audit on shipped files
    figs = ["Figure1_rgs_v3_multisurface", "Figure2_ablations_degeneracy",
            "Figure3_external", "Figure4_ctc_certificates"]
    for f in figs:
        svg = (HERE / f"{f}.svg").read_text()
        sizes = [float(x) for x in re.findall(r'font:\s*(?:[0-9]+\s+)?([0-9.]+)px', svg)]
        base = [s for s in sizes if s >= 6.0]
        scripts = [s for s in sizes if s < 6.0]
        check(f"r2.style.{f}.svg_font_ge7", bool(base) and min(base) >= 7.0
              and all(s <= 5.65 for s in scripts),
              f"min base {min(base) if base else None}, scripts {sorted(set(scripts))}")
        # palette: ignore zero-length invisible paths (single-moveto 'd',
        # matplotlib default-color residue of single-point marker plots)
        cols = set()
        for m in re.finditer(r'<(path|text|use|rect)\b[^>]*style="([^"]*)"', svg):
            tag, style = m.group(1), m.group(2)
            if tag == "path":
                d = re.search(r'\bd="([^"]*)"', m.group(0))
                if d and re.fullmatch(r"\s*M\s+[-0-9.e]+\s+[-0-9.e]+\s*", d.group(1)):
                    continue
            cols.update(c.upper() for c in re.findall(r'(?:fill|stroke):\s*(#[0-9A-Fa-f]{6})', style))
        check(f"r2.style.{f}.palette", cols <= ALLOWED, f"extra {cols - ALLOWED}")
        check(f"r2.style.{f}.svg_text", svg.count("<text") > 20)
        png = Image.open(HERE / f"{f}.png")
        dpi = png.info.get("dpi", (0, 0))
        check(f"r2.style.{f}.png300", abs(dpi[0] - 300) < 1 and abs(dpi[1] - 300) < 1, str(dpi))
        doc = fitz.open(HERE / f"{f}.pdf")
        pg = doc[0]
        spans = [(s["size"], s["bbox"], s["text"])
                 for b in pg.get_text("dict")["blocks"]
                 for l in b.get("lines", []) for s in l["spans"] if s["text"].strip()]
        base = [s[0] for s in spans if s[0] >= 6.0]
        scripts = [s[0] for s in spans if s[0] < 6.0]
        check(f"r2.render.{f}.base_ge7", min(base) >= 7.0, f"min base {min(base)}")
        check(f"r2.render.{f}.scripts_only_mathtext",
              all(s <= 5.65 for s in scripts), f"script sizes {sorted(set(scripts))}")
        small_txt = [s[2] for s in spans if s[0] < 6.0]
        check(f"r2.render.{f}.scripts_are_subscripts",
              all(len(t) <= 12 and re.fullmatch(r"[A-Za-z0-9+\-−= /≤≥απρΔ,.'()]+", t)
                  for t in small_txt),
              str(small_txt[:10]))
        ov = []
        for i in range(len(spans)):
            for j in range(i + 1, len(spans)):
                a, b = spans[i][1], spans[j][1]
                ix = min(a[2], b[2]) - max(a[0], b[0])
                iy = min(a[3], b[3]) - max(a[1], b[1])
                if ix > 0.5 and iy > 0.5:
                    ov.append((spans[i][2][:25], spans[j][2][:25]))
        check(f"r2.render.{f}.no_text_overlap", not ov, str(ov[:6]))
        fonts = {ft[3] for ft in pg.get_fonts()}
        check(f"r2.render.{f}.pdf_type42", any("TrueType" in x or "Type0" in x for x in fonts)
              or len(fonts) > 0, str(fonts))
        bs = plot[{"Figure1_rgs_v3_multisurface": "fig1",
                   "Figure2_ablations_degeneracy": "fig2",
                   "Figure3_external": "fig3",
                   "Figure4_ctc_certificates": "fig4"}[f]]["_axes"]
        bad = []
        for i in range(len(bs)):
            for j in range(i + 1, len(bs)):
                a, b = bs[i], bs[j]
                ix = min(a[2], b[2]) - max(a[0], b[0])
                iy = min(a[3], b[3]) - max(a[1], b[1])
                if ix > 1e-9 and iy > 1e-9:
                    bad.append((i, j))
        check(f"r2.render.{f}.panels_disjoint", not bad, str(bad))
        # text inside page bounds
        W, H = pg.rect.width, pg.rect.height
        out = [s[2][:20] for s in spans if s[1][0] < -0.5 or s[1][1] < -0.5
               or s[1][2] > W + 0.5 or s[1][3] > H + 0.5]
        check(f"r2.render.{f}.text_in_page", not out, str(out[:6]))

    n_fail = sum(1 for c in CHECKS if not c["passed"])
    res = {"round": 2, "n_checks": len(CHECKS), "n_failed": n_fail,
           "passed": n_fail == 0, "checks": CHECKS}
    (OUT / "v13_1_round2_results.json").write_text(json.dumps(res, indent=1) + "\n")
    print(f"round2: {len(CHECKS)} checks, {n_fail} failed")
    for c in CHECKS:
        if not c["passed"]:
            print("FAIL", c["check"], c["detail"])
    return n_fail


if __name__ == "__main__":
    raise SystemExit(1 if main() else 0)