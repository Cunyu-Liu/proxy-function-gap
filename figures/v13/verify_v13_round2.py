#!/usr/bin/env python3
"""V13 figures — verification round 2 (alternative implementation + artifact audit).

Data path: pandas aggregation + scipy statistics + fractions.Fraction exact
rescaling (different from round 1's pure-python formulas). Cross-source
three-way consistency (v3.1 summary vs per-surface JSON vs gate audit; CTC
effects vs frozen v1 arms; CTC-extended recomputed vs frozen test means).

Artifact audit: 12 deliverable files exist; PNG pHYs = 300 dpi; PDF embeds
TrueType (fonttype 42, /FontFile2); SVG keeps editable <text> (fonttype
none); every non-script SVG font >= 7 pt; SVG text boxes do not overlap
each other and stay inside the canvas; axes bounding boxes do not overlap;
key frozen numbers appear as rendered SVG text.
"""
from __future__ import annotations

import json
import math
import re
import struct
import xml.etree.ElementTree as ET
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
SRC = HERE / "source_data"
OUT = HERE / "verification"
CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "passed": bool(ok), "detail": str(detail)[:300]})


def load(name):
    return json.loads((SRC / name).read_text())


def close(a, b, tol=1e-8):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


FIGS = ["Figure1_rgs_v3_multisurface", "Figure2_ablations_degeneracy",
        "Figure3_external", "Figure4_ctc_certificates"]


def data_checks(plot):
    v31 = load("rgs_v3_1_summary.json")
    aud = load("rgs_v3_1_gate_audit.json")
    v1 = load("rgs_v1_1_summary.json")
    ctc2 = load("ctc_gate_v2_summary.json")
    ctce = load("ctc_v2_extended_summary.json")
    study = load("study_level_summary.json")

    # ---- pandas frame over per-surface v3.1 JSONs: rel% = 100*(1-arm/random)
    recs = []
    for r in v31["rows"]:
        s = r["surface"]
        p = load(f"rgs_v3_1_{s}.json")
        R = p["arms"]["random"]["mean_regret"]
        arm = p["arms"]["rgs_v31"]["mean_regret"]
        con = p["contrasts"]["rgs_v31_minus_random"]
        ci_lo = float(Fraction(-100) * Fraction(con["ci95"][1]) / Fraction(R))
        ci_hi = float(Fraction(-100) * Fraction(con["ci95"][0]) / Fraction(R))
        recs.append({"surface": s, "rel": 100.0 * (1.0 - arm / R),
                     "ci_lo": ci_lo, "ci_hi": ci_hi,
                     "sig": bool(con["ci95"][1] < 0 and con["p"] < 0.05),
                     "trusts": aud["surfaces"][s]["gate_v31_trusts"],
                     "deg": aud["surfaces"][s]["degeneracy_primary"]["degenerate"]
                            or aud["surfaces"][s]["degeneracy_fallback"]["degenerate"]})
    df = pd.DataFrame(recs).set_index("surface")
    fb = plot["fig1"]["b"]
    for s, row in df.iterrows():
        got = fb[s]["value"]
        check(f"r2.fig1b.{s}.rel", close(row["rel"], got["rel_pct"]))
        check(f"r2.fig1b.{s}.ci", close(row["ci_lo"], got["ci_pct"][0])
              and close(row["ci_hi"], got["ci_pct"][1]))
        check(f"r2.fig1b.{s}.flags", (row["sig"], row["trusts"], row["deg"])
              == (got["significant"], got["trusts"], got["degenerate"]))
    check("r2.fig1b.counts", int(df["sig"].sum()) == 12
          and int(df["trusts"].sum()) == sum(r["v31_trusts"] for r in v31["rows"]))

    # ---- three-way consistency: summary vs per-surface vs audit (16 faces)
    for r in v31["rows"]:
        s = r["surface"]
        p = load(f"rgs_v3_1_{s}.json")
        con = p["contrasts"]["rgs_v31_minus_random"]
        check(f"r2.3way.{s}.delta", r["rgs_v31_delta"] == con["delta"])
        check(f"r2.3way.{s}.ci", r["rgs_v31_ci95"] == con["ci95"])
        check(f"r2.3way.{s}.p", r["rgs_v31_p"] == con["p"])
        check(f"r2.3way.{s}.trust", r["v31_trusts"] == aud["surfaces"][s]["gate_v31_trusts"])
        check(f"r2.3way.{s}.deg", (r["deg_primary"], r["deg_fallback"])
              == (aud["surfaces"][s]["degeneracy_primary"]["degenerate"],
                  aud["surfaces"][s]["degeneracy_fallback"]["degenerate"]))

    # ---- CTC v2 effects equal frozen CTC v1 effects (7 faces; the CTC
    # pipeline's dev-selected ridge differs from RGS v1.1's train-only ridge,
    # so CTC v1 -- not RGS v1 -- is the correct frozen anchor)
    ctc1 = load("ctc_gate_v1_summary.json")
    c1by = {r["surface"]: r for r in ctc1["rows"]}
    for r in ctc2["rows"]:
        r1 = c1by[r["surface"]]
        check(f"r2.ctc2.{r['surface']}.blind",
              close(r["blind_minus_random"], r1["blind_minus_random"], 1e-12))
        check(f"r2.ctc2.{r['surface']}.ridge",
              close(r["ridge_minus_random"], r1["ridge_minus_random"], 1e-12))
        sel = r["blind_minus_random"] if r["ctc_trusts"] else r["ridge_minus_random"]
        check(f"r2.ctc2.{r['surface']}.selected",
              close(r["ctc_minus_random"], sel, 1e-12))
        check(f"r2.ctc2.{r['surface']}.v1t",
              (r["t_primary_v1_recomputed"], r["t_fallback_v1_recomputed"])
              == (r1["t_primary"], r1["t_fallback"]))

    # ---- CTC extended recomputed test means equal frozen upstream means
    for r in ctce["rows"]:
        rec, fro = r["test_mean_regret_recomputed"], r["test_mean_regret_frozen"]
        check(f"r2.ctce.{r['surface']}.primary", rec["primary"] == fro["blind_proxy"])
        check(f"r2.ctce.{r['surface']}.fallback", rec["fallback"] == fro["ridge"])
        check(f"r2.ctce.{r['surface']}.random", rec["random"] == fro["random"])

    # ---- study association via scipy (independent of frozen rho computation)
    rows = study["study_rows"]
    xs = [r["tail_recall_decile"] for r in rows]
    ys = [r["relative_regret_reduction_pct"] for r in rows]
    rho = stats.spearmanr(xs, ys).statistic
    check("r2.study.rho", close(rho, study["rho_tail"], 1e-12), f"{rho}")
    lr = stats.linregress(xs, ys)
    gc = plot["fig4"]["c"]["study_association"]["value"]
    check("r2.study.ols", close(lr.slope, gc["ols_coef"][0], 1e-7)
          and close(lr.intercept, gc["ols_coef"][1], 1e-7))

    # ---- fig4b counts via pandas boolean sums on the extended frame
    ef = pd.DataFrame(ctce["rows"])
    v2five = ef[ef["family"] == "v2_multisurface"]
    esm = ef[ef["family"] != "v2_multisurface"]
    trust_v1 = v2five["t_primary_v1_recomputed"] <= v2five["t_fallback_v1_recomputed"]
    sel_v1 = np.where(trust_v1, "primary", "fallback")
    c1v2 = int((sel_v1 == v2five["mechanical_better_arm"].to_numpy()).sum())
    gb = plot["fig4"]["b"]["counts"]["value"]
    check("r2.fig4b.ctcv1", gb["ctcv1_12"] == ctc2["v1_selected_better_arm_count"] + c1v2)
    check("r2.fig4b.ctcv2", gb["ctcv2_12"] == ctc2["selected_better_arm_count"]
          + int(v2five["selected_better_arm_mechanical"].sum()))
    check("r2.fig4b.esm", gb["esm_trust_esm"] == int(esm["ctc_v2_trusts"].sum()) == 6
          and gb["esm_sound"] == int((esm["decision_quality_class"] == "structurally_sound").sum()) == 6)


# ---------------------------------------------------------------- artifact audit
def png_dpi(path):
    d = path.read_bytes()
    i = 8
    while i < len(d):
        ln = struct.unpack(">I", d[i:i + 4])[0]
        typ = d[i + 4:i + 8]
        if typ == b"pHYs":
            x, y, u = struct.unpack(">IIB", d[i + 8:i + 17])
            return x * 0.0254, y * 0.0254, u
        i += 12 + ln
    return None


def svg_font_sizes(svg_text):
    return [float(m) for m in re.findall(r"font:\s*(?:\d+\s+)?([0-9.]+)px", svg_text)]


SCRIPT_SIZES = {4.9, 5.6, 5.25}  # 0.7x mathtext scripts of 7 / 8 / 7.5 pt


def parse_transform(s):
    """Return (dx, dy, angle, cx, cy) accumulated from translate/rotate."""
    dx = dy = ang = 0.0
    cx = cy = None
    for m in re.finditer(r"(translate|rotate|scale)\(([^)]*)\)", s or ""):
        kind, args = m.group(1), [float(v) for v in re.split(r"[\s,]+", m.group(2).strip())]
        if kind == "translate":
            dx += args[0]
            dy += args[1] if len(args) > 1 else 0.0
        elif kind == "rotate":
            ang += args[0]
            if len(args) == 3:
                cx, cy = args[1], args[2]
    return dx, dy, ang, cx, cy


def text_boxes(svg_path):
    ns = {"svg": "http://www.w3.org/2000/svg"}
    root = ET.parse(svg_path).getroot()
    W = float(re.match(r"([0-9.]+)", root.get("width")).group(1))
    H = float(re.match(r"([0-9.]+)", root.get("height")).group(1))
    boxes = []

    def emit(content, f, x0, y0, x1, y1, dx, dy, ang, cx, cy, anchor="start"):
        if anchor == "middle":
            w = x1 - x0
            x0, x1 = x0 - w / 2, x1 - w / 2
        elif anchor == "end":
            w = x1 - x0
            x0, x1 = x0 - w, x1 - w
        a = math.radians(ang)
        ox, oy = (cx if cx is not None else 0.0), (cy if cy is not None else 0.0)
        corners = [(x0, y0), (x1, y0), (x0, y1), (x1, y1)]
        rot = [(ox + (x - ox) * math.cos(a) - (y - oy) * math.sin(a),
                oy + (x - ox) * math.sin(a) + (y - oy) * math.cos(a))
               for x, y in corners]
        boxes.append({"text": content.replace("\xa0", " ")[:60],
                      "x0": dx + min(p[0] for p in rot),
                      "x1": dx + max(p[0] for p in rot),
                      "y0": dy + min(p[1] for p in rot),
                      "y1": dy + max(p[1] for p in rot), "f": f})

    def walk(el, dx, dy, ang, cx, cy):
        t = el.get("transform")
        if t:
            ddx, ddy, aang, acx, acy = parse_transform(t)
            dx += ddx
            dy += ddy
            ang += aang
            if acx is not None:
                cx, cy = acx, acy
        if el.tag == f"{{{ns['svg']}}}text":
            style = el.get("style", "")
            fm = re.search(r"font:\s*(?:\d+\s+)?([0-9.]+)px", style)
            anchor = "start"
            am = re.search(r"text-anchor:\s*(\w+)", style)
            if am:
                anchor = am.group(1)
            tx = float(el.get("x", 0.0))
            ty = float(el.get("y", 0.0))
            spans = el.findall(f"{{{ns['svg']}}}tspan")
            if spans:
                for sp in spans:
                    sm = re.search(r"font:\s*(?:\d+\s+)?([0-9.]+)px", sp.get("style", ""))
                    f = float(sm.group(1)) if sm else (float(fm.group(1)) if fm else 7.0)
                    xs = [float(v) for v in (sp.get("x") or "0").split()]
                    ys = [float(v) for v in (sp.get("y") or "0").split()]
                    content = (sp.text or "").replace("\xa0", " ")
                    if not content.strip():
                        continue
                    for yy in set(ys):
                        row_xs = [x for x, y in zip(xs, ys) if y == yy] or xs
                        x0, x1 = min(row_xs), max(row_xs) + 0.5 * f
                        emit(content, f, tx + x0, ty + yy - 0.75 * f,
                             tx + x1, ty + yy + 0.25 * f,
                             dx, dy, ang, cx, cy, anchor)
            else:
                f = float(fm.group(1)) if fm else 7.0
                content = (el.text or "").replace("\xa0", " ")
                if content.strip():
                    w = 0.50 * f * len(content)
                    emit(content, f, tx, ty - 0.75 * f, tx + w, ty + 0.25 * f,
                         dx, dy, ang, cx, cy, anchor)
            return
        for ch in el:
            walk(ch, dx, dy, ang, cx, cy)

    walk(root, 0.0, 0.0, 0.0, None, None)
    return boxes, W, H


def overlap_area(a, b):
    w = min(a["x1"], b["x1"]) - max(a["x0"], b["x0"])
    h = min(a["y1"], b["y1"]) - max(a["y0"], b["y0"])
    return w * h if w > 0 and h > 0 else 0.0


def artifact_checks(plot):
    for fig in FIGS:
        for ext in ("pdf", "png", "svg"):
            p = HERE / f"{fig}.{ext}"
            check(f"r2.file.{fig}.{ext}", p.exists() and p.stat().st_size > 5000)
        dx, dy, u = png_dpi(HERE / f"{fig}.png")
        check(f"r2.png300.{fig}", abs(dx - 300) < 0.01 and abs(dy - 300) < 0.01 and u == 1,
              f"{dx:.4f} dpi")
        pdf = (HERE / f"{fig}.pdf").read_bytes()
        check(f"r2.pdf_truetype.{fig}", b"/FontFile2" in pdf and b"/Type1" not in pdf)
        svg = (HERE / f"{fig}.svg").read_text()
        check(f"r2.svg_editable.{fig}", svg.count("<text") > 40)
        sizes = svg_font_sizes(svg)
        bad = [s for s in sizes if s < 7.0 and s not in SCRIPT_SIZES]
        check(f"r2.svg_font_ge7.{fig}", not bad, f"min={min(sizes)}, bad={bad[:5]}")
        boxes, W, H = text_boxes(HERE / f"{fig}.svg")
        out = [b for b in boxes if b["x0"] < -2 or b["y0"] < -2
               or b["x1"] > W + 2 or b["y1"] > H + 2]
        check(f"r2.svg_text_in_canvas.{fig}", not out,
              "; ".join(f"{b['text']}@({b['x0']:.0f},{b['y0']:.0f},{b['x1']:.0f},{b['y1']:.0f})" for b in out[:6]))
        ov = []
        nb = [b for b in boxes if b["f"] not in SCRIPT_SIZES]
        for i in range(len(nb)):
            for j in range(i + 1, len(nb)):
                a = overlap_area(nb[i], nb[j])
                if a > 6.0:
                    ov.append((round(a, 1), nb[i]["text"], nb[j]["text"]))
        check(f"r2.svg_text_no_overlap.{fig}", not ov, str(ov[:8]))
    # axes bounding boxes must not overlap
    for fk in ("fig1", "fig2", "fig3", "fig4"):
        axb = plot[fk]["_axes"]
        bad = []
        for i in range(len(axb)):
            for j in range(i + 1, len(axb)):
                a, b = axb[i], axb[j]
                w = min(a[2], b[2]) - max(a[0], b[0])
                h = min(a[3], b[3]) - max(a[1], b[1])
                if w > 1e-6 and h > 1e-6:
                    bad.append((i, j, w * h))
        check(f"r2.axes_no_overlap.{fk}", not bad, str(bad))
    # key frozen numbers must appear as rendered text
    expect = {
        "Figure1_rgs_v3_multisurface": ["58.9*", "47.4*", "29.8*", "24.7*", "22.8*",
                                         "20.5*", "9.8*", "S3 target", "12", "9"],
        "Figure2_ablations_degeneracy": ["3/7", "5/7", "RAD51D", "GFP", "RBM20 splice",
                                          "GCK full pool", "C=16", "C=64", "0/7 disagreements"],
        "Figure3_external": ["29.78%", "24.67%", "9.79%", "p=0.0004", "p=0.0088",
                              "0.060", "0.217", "0.38%", "1.60%", "2.20%",
                              "10.54%", "5.84%", "10% material"],
        "Figure4_ctc_certificates": ["8/12", "10/12", "0.927", "0.00013", "0.9",
                                      "Ogden", "RAD51D", "GSE349290"],
    }
    for fig, keys in expect.items():
        svg = (HERE / f"{fig}.svg").read_text()
        content = " ".join(re.findall(r">([^<>]+)<", svg)).replace("\xa0", " ")
        missing = [k for k in keys if k not in content]
        check(f"r2.svg_annotations.{fig}", not missing, f"missing={missing}")


def main():
    plot = json.loads((HERE / "v13_plot_data.json").read_text())
    data_checks(plot)
    artifact_checks(plot)
    OUT.mkdir(exist_ok=True)
    n_fail = sum(1 for c in CHECKS if not c["passed"])
    res = {"round": 2, "n_checks": len(CHECKS), "n_failed": n_fail,
           "passed": n_fail == 0, "checks": CHECKS}
    (OUT / "round2_results.json").write_text(json.dumps(res, indent=1) + "\n")
    print(f"round2: {len(CHECKS)} checks, {n_fail} failed")
    for c in CHECKS:
        if not c["passed"]:
            print("FAIL", c["check"], c["detail"])
    return n_fail


if __name__ == "__main__":
    raise SystemExit(1 if main() else 0)
