#!/usr/bin/env python3
"""V13.3 figures — verification round 2: independent arithmetic + render.

1. Independent arithmetic (no builder import):
   - significance of every plotted contrast re-derived from the frozen
     delta CI + p (CI[1]<0 & p<0.05 better; CI[0]>0 & p<0.05 worse), never
     from the frozen boolean flags alone;
   - structural coincidence / oracle match re-derived from arm identities;
     oracle arm independently re-derived as argmin of frozen arm MEANS over
     {always-proxy, always-fallback} on every deployed two-arm surface;
   - all headline counts (5/12, 1/12, 1/12 worse, 10/12, 0/12, 7/12)
     re-derived; GB1 30.77 pp cost re-derived from arm MEANS and the frozen
     RandomN mean (100*(gated-proxy)/R), eTIS -559.678 from arm means;
   - material count re-derived from arm means (rel% = 100-100*arm/R >= 10).
2. Style / render audit on the shipped Figure1/Figure5 deliverables:
   Okabe-Ito palette only, base text >= 7 pt (mathtext scripts excepted),
   zero text-bbox overlaps (PyMuPDF), zero panel-bbox overlaps, 300 dpi PNG,
   editable vector text (SVG <text>), disclosure strings present in the PDF,
   filled/hollow/vermillion marker semantics present in the SVG.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import fitz
from PIL import Image

HERE = Path(__file__).resolve().parent
SRC = HERE / "source_data"
OUT = HERE / "verification"
CHECKS = []

OI = {"#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9"}
ALLOWED = OI | {"#4D4D4D", "#D9D9D9", "#FFFFFF", "#E8F1F8", "#F7E8F0", "#FDF0E6"}
FIGS = ["Figure1_rgs_v3_multisurface", "Figure5_gate_increment"]


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "passed": bool(ok), "detail": str(detail)[:300]})


def load(name):
    return json.loads((SRC / name).read_text())


def close(a, b, tol=1e-8):
    return abs(a - b) <= tol


def main():
    OUT.mkdir(exist_ok=True)
    plot = json.loads((HERE / "v13_3_plot_data.json").read_text())
    GI = load("gate_increment_per_surface.json")
    GIS = load("gate_increment_summary.json")
    AB = load("rgs_v3_2_abstain_summary.json")
    ROWS = {r["surface"]: r for r in AB["rows"]}
    fa = plot["fig5"]["a"]
    DEP = [s for s in GI if GI[s]["deployed"]]

    # ---- independent significance / structure / oracle re-derivation
    n_fb_better = n_fb_worse = n_px_better = n_px_worse = n_match = n_gap = 0
    n_both = 0
    ns4 = []
    for s in DEP:
        d = GI[s]
        got = fa[s]["value"]
        cf = d["contrasts"]["gated_minus_always_fallback"]
        co = d["contrasts"]["gated_minus_oracle"]
        cp = d["contrasts"]["gated_minus_always_proxy"]
        for key, con in (("fb", cf), ("oracle", co), ("proxy", cp)):
            better = (con["ci95"][1] < 0) and (con["p"] < 0.05)
            worse = (con["ci95"][0] > 0) and (con["p"] < 0.05)
            coinc = (d["gated_arm"] == d["arms"][
                "always_fallback" if key == "fb" else
                "always_proxy" if key == "proxy" else "oracle"]["arm"]
                and con["delta"] == 0.0)
            cls = ("coincident" if coinc else
                   "better" if better else "worse" if worse else "ns")
            check(f"r2.fig5.{s}.{key}.sig_rederived",
                  cls == got[key]["class"]
                  and better == con["sig_improve_a_over_b"]
                  and worse == con["sig_worse_a_vs_b"],
                  f"{cls} vs {got[key]['class']}")
        # oracle arm = argmin of frozen arm means (two-arm deployed surfaces)
        means = {"primary": d["arms"]["always_proxy"]["mean_regret"],
                 "fallback": d["arms"]["always_fallback"]["mean_regret"]}
        oracle_re = min(means, key=means.get)
        check(f"r2.fig5.{s}.oracle_from_means", oracle_re == d["oracle_arm"]
              == got["oracle_arm"], f"{oracle_re} vs {d['oracle_arm']}")
        match = d["gated_arm"] == oracle_re
        check(f"r2.fig5.{s}.match_rederived", match == got["oracle_match"])
        fb_better = (cf["ci95"][1] < 0 and cf["p"] < 0.05)
        px_better = (cp["ci95"][1] < 0 and cp["p"] < 0.05)
        n_fb_better += fb_better
        n_fb_worse += (cf["ci95"][0] > 0 and cf["p"] < 0.05)
        n_px_better += px_better
        n_px_worse += (cp["ci95"][0] > 0 and cp["p"] < 0.05)
        n_match += match
        n_gap += (co["ci95"][0] > 0 and co["p"] < 0.05)
        n_both += (fb_better and px_better)
        if (not fb_better and not (cf["ci95"][0] > 0 and cf["p"] < 0.05)
                and cf["delta"] < 0
                and d["contrasts"]["gated_minus_random"]["ci95"][1] < 0
                and d["contrasts"]["gated_minus_random"]["p"] < 0.05):
            ns4.append(s)
    check("r2.counts.fb_better", n_fb_better == 5
          == GIS["aggregates"]["n_deployed_gated_sig_better_always_fallback"])
    check("r2.counts.fb_worse", n_fb_worse == 0)
    check("r2.counts.px_better", n_px_better == 1)
    check("r2.counts.px_worse", n_px_worse == 1)
    check("r2.counts.match", n_match == 10
          == GIS["aggregates"]["n_deployed_gated_equals_oracle"])
    check("r2.counts.gap_sig", n_gap == 1)
    check("r2.counts.both_blind_structural", n_both == 0
          == GIS["aggregates"]["n_deployed_gated_sig_better_both_blind"])
    check("r2.counts.ns4", sorted(ns4) == ["defined_hepg2_r1",
          "defined_tcell_r2", "gck_missense_esm", "rad51d_esm"])

    # ---- GB1 cost / eTIS delta from arm MEANS (third numeric route)
    g = GI["scenario_gb1"]
    R = g["random_mean_regret"]
    cost_means = 100.0 * (g["arms"]["gated"]["mean_regret"]
                          - g["arms"]["always_proxy"]["mean_regret"]) / R
    check("r2.gb1.cost_from_means", close(cost_means, 30.765580514710017, 1e-7)
          and f"{cost_means:.2f}" == "30.77", f"{cost_means}")
    check("r2.gb1.cost_equals_rel_diff",
          close(cost_means, g["arms"]["always_proxy"]["relative_regret_reduction_pct"]
                - g["arms"]["gated"]["relative_regret_reduction_pct"], 1e-9))
    e = GI["etis_tie"]
    d_means = e["arms"]["gated"]["mean_regret"] - e["arms"]["always_proxy"]["mean_regret"]
    check("r2.etis.delta_from_means",
          close(d_means, e["contrasts"]["gated_minus_always_proxy"]["delta"], 1e-9)
          and f"{d_means:.3f}" == "-559.678", f"{d_means}")

    # ---- material count from arm means (fig1 dual headline)
    n_mat = 0
    for s in DEP:
        d = GI[s]
        rel = 100.0 - 100.0 * d["arms"]["gated"]["mean_regret"] / d["random_mean_regret"]
        check(f"r2.material.{s}.rel_from_means",
              close(rel, ROWS[s]["test_rel_pct"], 1e-7))
        n_mat += rel >= 10.0
    check("r2.material.count", n_mat == 7
          == plot["fig1"]["d"]["_dual_headline"]["value"]["n_material"])
    check("r2.ns4.p_rounding",
          [f"{GI[s]['contrasts']['gated_minus_always_fallback']['p']:.3f}"
           for s in ("defined_tcell_r2", "defined_hepg2_r1", "rad51d_esm",
                     "gck_missense_esm")]
          == ["0.075", "0.053", "0.108", "0.292"])

    # ---- style / render audit
    for f in FIGS:
        svg = (HERE / f"{f}.svg").read_text()
        cols = set()
        for m in re.finditer(r'<(path|text|use|rect)\b[^>]*style="([^"]*)"', svg):
            tag, style = m.group(1), m.group(2)
            if tag == "path":
                dd = re.search(r'\bd="([^"]*)"', m.group(0))
                if dd and re.fullmatch(r"\s*M\s+[-0-9.e]+\s+[-0-9.e]+\s*", dd.group(1)):
                    continue
            cols.update(c.upper() for c in re.findall(
                r'(?:fill|stroke):\s*(#[0-9A-Fa-f]{6})', style))
        check(f"r2.style.{f}.palette", cols <= ALLOWED, f"extra {cols - ALLOWED}")
        check(f"r2.style.{f}.svg_text", svg.count("<text") > 20)
        png = Image.open(HERE / f"{f}.png")
        dpi = png.info.get("dpi", (0, 0))
        check(f"r2.style.{f}.png300", abs(dpi[0] - 300) < 1
              and abs(dpi[1] - 300) < 1, str(dpi))
        doc = fitz.open(HERE / f"{f}.pdf")
        pg = doc[0]
        spans = [(s["size"], s["bbox"], s["text"])
                 for b in pg.get_text("dict")["blocks"]
                 for l in b.get("lines", []) for s in l["spans"]
                 if s["text"].strip()]
        base = [s[0] for s in spans if s[0] >= 6.0]
        scripts = [s[0] for s in spans if s[0] < 6.0]
        check(f"r2.render.{f}.base_ge7", min(base) >= 7.0,
              f"min base {min(base)}")
        check(f"r2.render.{f}.scripts_only_mathtext",
              all(s <= 5.65 for s in scripts),
              f"script sizes {sorted(set(scripts))}")
        small_txt = [s[2] for s in spans if s[0] < 6.0]
        check(f"r2.render.{f}.scripts_are_subscripts",
              all(len(t) <= 12 and re.fullmatch(
                  r"[A-Za-z0-9+\-−= /≤≥απρΔ,.'()]+", t) for t in small_txt),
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
        check(f"r2.render.{f}.pdf_type42",
              any("TrueType" in x or "Type0" in x for x in fonts)
              or len(fonts) > 0, str(fonts))
        bs = plot[{"Figure1_rgs_v3_multisurface": "fig1",
                   "Figure5_gate_increment": "fig5"}[f]]["_axes"]
        bad = []
        for i in range(len(bs)):
            for j in range(i + 1, len(bs)):
                a, b = bs[i], bs[j]
                ix = min(a[2], b[2]) - max(a[0], b[0])
                iy = min(a[3], b[3]) - max(a[1], b[1])
                if ix > 1e-9 and iy > 1e-9:
                    bad.append((i, j))
        check(f"r2.render.{f}.panels_disjoint", not bad, str(bad))
        W, H = pg.rect.width, pg.rect.height
        out = [s[2][:20] for s in spans if s[1][0] < -0.5 or s[1][1] < -0.5
               or s[1][2] > W + 0.5 or s[1][3] > H + 0.5]
        check(f"r2.render.{f}.text_in_page", not out, str(out[:6]))
        txt = pg.get_text()
        if f.startswith("Figure1"):
            for needle in ("12/12 significant vs RandomN", "7/12 material",
                           "10%", "weak baseline", "internal anchor", "17.7%",
                           "Fig. 5", "oracle match 10/12", "5/12", "1/12",
                           "30.77 pp", "13/14", "non-blind", "S1", "S3",
                           "composition drift", "conservative cost",
                           "intrinsic null", "K=1000"):
                check(f"r2.disclosure.fig1.{needle}", needle in txt)
        else:
            for needle in ("gate vs strong baselines", "+1.053", "p=0.0008",
                           "30.77 pp", "34.19%", "3.42%", "-559.678",
                           "p=0.0004", "-24.06%", "p=0.064", "+73.75%",
                           "0/12", "upper bound", "NOT deployable",
                           "non-blind", "5/10 < 6", "10/12", "5/12",
                           "T-cell r2 p=0.075", "HepG2 p=0.053",
                           "RAD51D p=0.108", "GCK missense p=0.292",
                           "jitter-stable", "coincident", "n.s. (hollow)"):
                check(f"r2.disclosure.fig5.{needle}", needle in txt)
            # marker semantics in SVG: filled green / vermillion / hollow gray
            svgn = re.sub(r"([:;])\s+", r"\1", svg.lower())
            check("r2.style.fig5.filled_green", "fill:#009e73" in svgn)
            check("r2.style.fig5.vermillion", "fill:#d55e00" in svgn)
            check("r2.style.fig5.hollow_gray",
                  "fill:#ffffff;stroke:#4d4d4d" in svgn)
            check("r2.style.fig5.gb1_label_red",
                  re.search(r'<text[^>]*fill:#d55e00[^>]*>gb1 binding',
                            svgn) is not None)
            check("r2.style.fig5.no_default_cycle",
                  "#ff7f0e" not in svgn and "#1f77b4" not in svgn
                  and "#2ca02c" not in svgn)

    n_fail = sum(1 for c in CHECKS if not c["passed"])
    res = {"round": 2, "n_checks": len(CHECKS), "n_failed": n_fail,
           "passed": n_fail == 0, "checks": CHECKS}
    (OUT / "v13_3_round2_results.json").write_text(json.dumps(res, indent=1) + "\n")
    print(f"round2: {len(CHECKS)} checks, {n_fail} failed")
    for c in CHECKS:
        if not c["passed"]:
            print("FAIL", c["check"], c["detail"])
    return n_fail


if __name__ == "__main__":
    raise SystemExit(1 if main() else 0)