#!/usr/bin/env python3
"""V13 figures — verification round 3 (deterministic rebuild + third data path).

1. Rebuild all four figures in a clean temporary directory (fresh copy of
   the build script, style module and source_data) and require every
   deliverable byte (PDF / 300dpi PNG / SVG x4 + v13_plot_data.json) to be
   identical to the shipped artifacts.
2. Re-derive the core plotted numbers with a THIRD independent arithmetic
   path (decimal.Decimal on repr strings; rel% = 100 - 100*arm/R; counts via
   filter/itertools) and compare against the rebuilt dump.
3. Assert rounds 1 and 2 both passed.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE / "source_data"
OUT = HERE / "verification"
CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "passed": bool(ok), "detail": str(detail)[:300]})


def load(name):
    return json.loads((SRC / name).read_text())


FIGS = ["Figure1_rgs_v3_multisurface", "Figure2_ablations_degeneracy",
        "Figure3_external", "Figure4_ctc_certificates"]


def rebuild_check():
    with tempfile.TemporaryDirectory(prefix="v13_rebuild_") as td:
        td = Path(td)
        shutil.copy2(HERE / "build_v13_figures.py", td / "build_v13_figures.py")
        shutil.copy2(HERE / "figure_style_v13.py", td / "figure_style_v13.py")
        shutil.copytree(SRC, td / "source_data")
        proc = subprocess.run([sys.executable, "build_v13_figures.py"],
                              cwd=td, capture_output=True, text=True)
        check("r3.rebuild_exit", proc.returncode == 0, proc.stderr[-400:])
        files = [f"{fig}.{ext}" for fig in FIGS for ext in ("pdf", "png", "svg")]
        files.append("v13_plot_data.json")
        for f in files:
            a = (HERE / f).read_bytes()
            b = (td / f).read_bytes()
            check(f"r3.byte_identical.{f}", a == b,
                  f"{len(a)} vs {len(b)} bytes")
        return json.loads((td / "v13_plot_data.json").read_text())


def dec(x):
    return Decimal(repr(float(x)))


def third_path(plot):
    v31 = load("rgs_v3_1_summary.json")
    fb = plot["fig1"]["b"]
    for r in v31["rows"]:
        s = r["surface"]
        p = load(f"rgs_v3_1_{s}.json")
        R = dec(p["arms"]["random"]["mean_regret"])
        arm = dec(p["arms"]["rgs_v31"]["mean_regret"])
        rel = float(Decimal(100) - Decimal(100) * arm / R)
        con = p["contrasts"]["rgs_v31_minus_random"]
        ci0 = float(-Decimal(100) * dec(con["ci95"][1]) / R)
        ci1 = float(-Decimal(100) * dec(con["ci95"][0]) / R)
        got = fb[s]["value"]
        check(f"r3.dec.{s}.rel", abs(rel - got["rel_pct"]) < 1e-8)
        check(f"r3.dec.{s}.ci", abs(ci0 - got["ci_pct"][0]) < 1e-8
              and abs(ci1 - got["ci_pct"][1]) < 1e-8)
    # counts via filter
    sig = len(list(filter(lambda r: r["significant_benefit"], v31["rows"])))
    sb = len(list(filter(lambda r: r["significant_benefit"] and r["selected_better_arm"],
                         v31["rows"])))
    gc = plot["fig1"]["c"]["counts"]["value"]
    check("r3.counts.v31", gc["significant"][3] == sig == 12
          and gc["significant_and_correct"][3] == sb == 9)
    # external three: decimal rel + p
    for s in ("gba1_esm", "rad51d_esm", "gck_missense_esm"):
        p = load(f"rgs_v3_1_{s}.json")
        R = dec(p["arms"]["random"]["mean_regret"])
        rel = float(Decimal(100) - Decimal(100) * dec(p["arms"]["rgs_v31"]["mean_regret"]) / R)
        got = plot["fig3"]["a"][s]["value"]
        check(f"r3.dec.ext.{s}", abs(rel - got["rel_pct"]) < 1e-8
              and p["contrasts"]["rgs_v31_minus_random"]["p"] == got["p"])
    # CTC 18 points: trust re-derived, counts
    ctc2 = load("ctc_gate_v2_summary.json")
    ctce = load("ctc_v2_extended_summary.json")
    pts = {p["surface"]: p for p in plot["fig4"]["a"]["certificates"]["value"]}
    n_trust = 0
    for r in ctc2["rows"] + ctce["rows"]:
        tp, tf = r["t_primary"], r["t_fallback"]
        trust = tp <= tf
        key = "ctc_trusts" if "ctc_trusts" in r else "ctc_v2_trusts"
        check(f"r3.ctc.{r['surface']}", pts[r["surface"]]["trusts"] == trust == r[key]
              and (pts[r["surface"]]["tp"], pts[r["surface"]]["tf"]) == (tp, tf))
        n_trust += int(trust)
    check("r3.ctc.trust_total", n_trust == 5 + 10)
    # study rho third path: rank via sorted order, Spearman by formula
    study = load("study_level_summary.json")
    rows = study["study_rows"]
    xs = [r["tail_recall_decile"] for r in rows]
    ys = [r["relative_regret_reduction_pct"] for r in rows]

    def ranks(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        rk = [0.0] * len(v)
        for pos, i in enumerate(order):
            rk[i] = pos + 1
        return rk

    rx, ry = ranks(xs), ranks(ys)
    n = len(xs)
    d2 = sum((a - b) ** 2 for a, b in zip(rx, ry))
    rho = 1 - 6 * d2 / (n * (n * n - 1))
    check("r3.study.rho", abs(rho - study["rho_tail"]) < 1e-12, f"{rho}")


def main():
    OUT.mkdir(exist_ok=True)
    for rnd in (1, 2):
        res = json.loads((OUT / f"round{rnd}_results.json").read_text())
        check(f"r3.round{rnd}_passed", res["passed"] and res["n_failed"] == 0)
    plot = rebuild_check()
    third_path(plot)
    n_fail = sum(1 for c in CHECKS if not c["passed"])
    res = {"round": 3, "n_checks": len(CHECKS), "n_failed": n_fail,
           "passed": n_fail == 0, "checks": CHECKS}
    (OUT / "round3_results.json").write_text(json.dumps(res, indent=1) + "\n")
    print(f"round3: {len(CHECKS)} checks, {n_fail} failed")
    for c in CHECKS:
        if not c["passed"]:
            print("FAIL", c["check"], c["detail"])
    return n_fail


if __name__ == "__main__":
    raise SystemExit(1 if main() else 0)
