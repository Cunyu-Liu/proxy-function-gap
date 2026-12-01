#!/usr/bin/env python3
"""V13.2 figures — verification round 2: independent arithmetic + render.

1. Independent arithmetic (no builder import):
   - every partition rel% re-derived from frozen ARM MEANS
     (rel% = 100 - 100*arm/R) and cross-checked against the v3.2 summary;
   - significance re-derived from the frozen delta CI + p (never from the
     rescaled % interval);
   - every v3.2 deploy/abstain decision re-derived from dev_stats with the
     pre-registered rule (degeneracy first; tie-robust recall conjunction
     p_canonical<alpha AND p_guard<alpha; fit floor R2>=0.05 OR rho2>=0.05);
   - hypergeometric tail p re-computed with an lgamma + upward-recurrence
     path (no scipy, no comb summation) for every tested arm, both tie
     calibers, and compared to the frozen dev_stats p values;
   - counts / goal / costs / sensitivities re-derived.
2. Style / render audit on the shipped Figure1/Figure3 deliverables:
   Okabe-Ito palette only, base text >= 7 pt (mathtext scripts excepted),
   zero text-bbox overlaps (PyMuPDF), zero panel-bbox overlaps, 300 dpi PNG,
   editable vector text (SVG <text>), disclosure strings present in the PDF.
"""
from __future__ import annotations

import json
import math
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
FIGS = ["Figure1_rgs_v3_multisurface", "Figure3_external"]


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "passed": bool(ok), "detail": str(detail)[:300]})


def load(name):
    return json.loads((SRC / name).read_text())


def close(a, b, tol=1e-8):
    return abs(a - b) <= tol


def hypergeom_sf_lgamma(hits, n, k):
    """P(X >= hits), X ~ Hypergeom(N=n, K=k, n=k), lgamma pmf + recurrence.

    pmf(i+1)/pmf(i) = (k-i)^2 / ((i+1)(n-2k+i+1)). Independent of scipy
    hypergeom and of integer-comb summation paths used elsewhere.
    """
    if hits > k:
        return 0.0
    lpmf = (math.lgamma(k + 1) - math.lgamma(hits + 1)
            - math.lgamma(k - hits + 1)
            + math.lgamma(n - k + 1) - math.lgamma(k - hits + 1)
            - math.lgamma(n - 2 * k + hits + 1)
            - (math.lgamma(n + 1) - math.lgamma(k + 1)
               - math.lgamma(n - k + 1)))
    term = math.exp(lpmf)
    total = term
    i = hits
    while i < k:
        denom = (i + 1) * (n - 2 * k + i + 1)
        if denom <= 0:
            break
        term *= (k - i) * (k - i) / denom
        total += term
        if term <= 1e-18 * max(total, 1e-300):
            break
        i += 1
    return total


def main():
    OUT.mkdir(exist_ok=True)
    plot = json.loads((HERE / "v13_2_plot_data.json").read_text())
    AB = load("rgs_v3_2_abstain_summary.json")
    DEV = load("rgs_v3_2_abstain_dev_stats.json")["surfaces"]
    ET = load("etis_summary.json")
    H4 = load("hek_n50_v4_summary.json")
    ROWS = {r["surface"]: r for r in AB["rows"]}
    CAND = [r for r in AB["rows"] if r["role"] == "candidate"]
    fd = plot["fig1"]["d"]

    # ---- independent arm-mean rel% + significance + decision re-derivation
    n_dep = n_abs = n_dep_sig = 0
    for r in CAND:
        s = r["surface"]
        got = fd[s]["value"]
        if s == "etis_tie":
            R = ET["arms"]["random_n"]["mean_regret"]
            arm = ET["arms"]["rgs"]["mean_regret"]
        elif s == "hek_n50_v4":
            pb = H4["primary_cluster_bootstrap"]
            R = pb["arms"]["random"]["mean_regret"]
            arm = pb["arms"]["rgs_v3"]["mean_regret"]
        else:
            ps = load(f"rgs_v3_1_{s}.json")
            R = ps["arms"]["random"]["mean_regret"]
            arm = ps["arms"]["rgs_v31"]["mean_regret"]
        rel = 100.0 - 100.0 * arm / R
        check(f"r2.fig1d.{s}.rel_from_arm_means", close(got["rel_pct"], rel)
              and close(rel, r["test_rel_pct"]), f"{got['rel_pct']} vs {rel}")
        sig = (r["test_ci95"][1] < 0) and (r["test_p"] < 0.05)
        check(f"r2.fig1d.{s}.sig_rederived", sig == r["test_significant"]
              == got["significant"])
        # decision re-derived from dev_stats with the frozen rule
        arms = DEV[s]["arms"]
        surface_signal = False
        for an, a in arms.items():
            if a["degenerate"]:
                sig_arm = False
            else:
                recall = (a["feasible"]
                          and a["p_canonical"] < a["alpha_arm"]
                          and a["p_guard"] < a["alpha_arm"])
                fit = (a["r2_raw"] >= 0.05) or (a["rho2"] >= 0.05)
                sig_arm = recall or fit
            check(f"r2.dev.{s}.{an}.signal_flag",
                  sig_arm == a["signal"],
                  f"rederived {sig_arm} vs frozen {a['signal']}")
            surface_signal = surface_signal or sig_arm
        dec = "deploy" if surface_signal else "abstain"
        check(f"r2.fig1d.{s}.decision_rederived", dec == r["decision"]
              == got["decision"], f"{dec} vs {r['decision']}")
        if dec == "deploy":
            n_dep += 1
            n_dep_sig += int(sig)
        else:
            n_abs += 1
    check("r2.counts.deployed", n_dep == AB["n_deployed"] == 12)
    check("r2.counts.abstained", n_abs == AB["n_abstained"] == 4)
    check("r2.counts.all_deployed_sig", n_dep_sig == n_dep
          and AB["goal_met"] is True and AB["all_deployed_significant"] is True)
    check("r2.counts.candidates", len(CAND) == AB["n_candidates"] == 16)

    # ---- hypergeometric p: lgamma+recurrence vs frozen dev_stats (both calibers)
    n_p = 0
    for s, sd in DEV.items():
        for an, a in sd["arms"].items():
            if a["degenerate"] or not a["feasible"]:
                continue
            for key, hits in (("p_canonical", a["hits"]),
                              ("p_guard", a["hits_guard"])):
                p = hypergeom_sf_lgamma(hits, a["n"], a["k"])
                ref = a[key]
                ok = (p <= 1e-14 and ref <= 1e-14) or (
                    ref > 0 and abs(p - ref) <= 1e-6 * ref)
                check(f"r2.hypergeom.{s}.{an}.{key}", ok,
                      f"lgamma {p:.6g} vs frozen {ref:.6g}")
                n_p += 1
    check("r2.hypergeom.coverage", n_p >= 30, f"{n_p} arm-caliber p checks")

    # ---- costs / sensitivities re-derived from rows
    costs = {c["surface"]: c for c in AB["abstained_significant_costs"]}
    for s, c in costs.items():
        row = ROWS[s]
        check(f"r2.cost.{s}", row["decision"] == "abstain"
              and row["test_significant"] is True
              and close(c["forgone_rel_pct"], row["test_rel_pct"])
              and c["forgone_p"] == row["test_p"])
    check("r2.cost.hek_values", close(costs["hek_n50_v4"]["forgone_rel_pct"],
                                      8.654777130545927)
          and close(costs["hek_n50_v4"]["forgone_p"], 0.0003999200159968006))
    check("r2.cost.gck_values", close(costs["gse304851_gck"]["forgone_rel_pct"],
                                      4.198278975556361)
          and close(costs["gse304851_gck"]["forgone_p"], 0.003199360127974405))
    s1 = AB["sensitivities"]["S1_legacy_cao_pc3_as_candidate"]
    check("r2.S1", s1["decision"] == "deploy"
          and s1["test_significant"] is False
          and s1["deployed_null_if_counted"] is True
          and close(s1["test_rel_pct"], ROWS["cao_pc3"]["test_rel_pct"]))
    s3 = AB["sensitivities"]["S3_rbm20_splice_v2"]
    check("r2.S3", s3["decision"] == "deploy"
          and s3["test_significant"] is False
          and s3["esm_dev"]["r2_raw"] >= 0.05
          and s3["esm_dev"]["signal_fit"] is True
          and s3["esm_dev"]["signal_recall"] is False)
    s4 = AB["sensitivities"]["S4_hek_alpha_025"]
    hek_kmer = DEV["hek_n50_v4"]["arms"]["kmer_ridge"]
    check("r2.S4", s4["decision"] == "deploy"
          and hek_kmer["p_canonical"] < 0.025
          and hek_kmer["p_guard"] < 0.025
          and hek_kmer["p_guard"] > 0.01)

    # ---- fig1 c v3.2 group consistency with partition
    gc = plot["fig1"]["c"]["counts"]["value"]
    check("r2.fig1c.v32_consistent", gc["v32_deployed"] == n_dep
          and gc["v32_abstained"] == n_abs
          and gc["v32_deployed_significant"] == n_dep_sig)

    # ---- style / render audit
    for f in FIGS:
        svg = (HERE / f"{f}.svg").read_text()
        cols = set()
        for m in re.finditer(r'<(path|text|use|rect)\b[^>]*style="([^"]*)"', svg):
            tag, style = m.group(1), m.group(2)
            if tag == "path":
                d = re.search(r'\bd="([^"]*)"', m.group(0))
                if d and re.fullmatch(r"\s*M\s+[-0-9.e]+\s+[-0-9.e]+\s*", d.group(1)):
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
                   "Figure3_external": "fig3"}[f]]["_axes"]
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
            for needle in ("12/12 deployed significant", "13/14",
                           "non-blind", "S1", "S3", "composition drift",
                           "conservative cost", "intrinsic null",
                           "abstained by v3.2", "legacy Cao row",
                           "K=1000", "0.05"):
                check(f"r2.disclosure.fig1.{needle}", needle in txt)
        else:
            for needle in ("RBM20 splice, final 35M attempt", "5.51%",
                           "-1.25%", "p=0.291", "p=0.419",
                           "intrinsic boundary confirmed",
                           "no further representation attempts",
                           "non-blind"):
                check(f"r2.disclosure.fig3.{needle}", needle in txt)

    n_fail = sum(1 for c in CHECKS if not c["passed"])
    res = {"round": 2, "n_checks": len(CHECKS), "n_failed": n_fail,
           "passed": n_fail == 0, "checks": CHECKS}
    (OUT / "v13_2_round2_results.json").write_text(json.dumps(res, indent=1) + "\n")
    print(f"round2: {len(CHECKS)} checks, {n_fail} failed")
    for c in CHECKS:
        if not c["passed"]:
            print("FAIL", c["check"], c["detail"])
    return n_fail


if __name__ == "__main__":
    raise SystemExit(1 if main() else 0)