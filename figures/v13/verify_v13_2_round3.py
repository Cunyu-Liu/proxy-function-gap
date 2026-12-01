#!/usr/bin/env python3
"""V13.2 figures — verification round 3: deterministic rebuild + third path.

1. Rebuild Figure1/Figure3 twice in clean temporary directories (fresh
   copies of build_v13_2_figures.py + the untouched v13/v13.1 builders +
   figure_style_v13.py + source_data + the v13/v13.1 manifests) and require
   every deliverable byte (PDF / 300dpi PNG / SVG x2 + v13_2_plot_data.json
   + source_manifest_v13_2.json) to equal the shipped artifacts, both times.
2. Figure2/Figure4 bytes must still equal the pre-build v13.1 baseline
   (proof the v13.2 builder never writes them).
3. Third independent arithmetic path (decimal.Decimal on repr strings;
   rel% = 100 - 100*arm/R; CI rescale -100*hi/R, -100*lo/R) against the
   rebuilt dump for all 16 partition rows and the 17 forest rows.
4. Assert rounds 1 and 2 both passed.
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

FIGS = ["Figure1_rgs_v3_multisurface", "Figure3_external"]


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "passed": bool(ok), "detail": str(detail)[:300]})


def load(name):
    return json.loads((SRC / name).read_text())


def dec(x):
    return Decimal(repr(float(x)))


def rebuild(tag):
    with tempfile.TemporaryDirectory(prefix=f"v13_2_rebuild_{tag}_") as td:
        td = Path(td)
        for f in ("build_v13_2_figures.py", "build_v13_1_figures.py",
                  "build_v13_figures.py", "figure_style_v13.py",
                  "source_manifest.json", "source_manifest_v13_1.json"):
            shutil.copy2(HERE / f, td / f)
        shutil.copytree(SRC, td / "source_data")
        proc = subprocess.run([sys.executable, "build_v13_2_figures.py"],
                              cwd=td, capture_output=True, text=True)
        check(f"r3.rebuild_{tag}.exit", proc.returncode == 0, proc.stderr[-400:])
        files = [f"{fig}.{ext}" for fig in FIGS for ext in ("pdf", "png", "svg")]
        files += ["v13_2_plot_data.json", "source_manifest_v13_2.json"]
        for f in files:
            a = (HERE / f).read_bytes()
            b = (td / f).read_bytes()
            check(f"r3.byte_{tag}.{f}", a == b, f"{len(a)} vs {len(b)} bytes")
        return json.loads((td / "v13_2_plot_data.json").read_text())


def third_path(plot):
    AB = load("rgs_v3_2_abstain_summary.json")
    ET = load("etis_summary.json")
    H4 = load("hek_n50_v4_summary.json")
    V31 = load("rgs_v3_1_summary.json")
    ROWS = {r["surface"]: r for r in AB["rows"]}
    fd = plot["fig1"]["d"]
    for r in AB["rows"]:
        if r["role"] != "candidate":
            continue
        s = r["surface"]
        if s == "etis_tie":
            R = dec(ET["arms"]["random_n"]["mean_regret"])
            arm = dec(ET["arms"]["rgs"]["mean_regret"])
        elif s == "hek_n50_v4":
            pb = H4["primary_cluster_bootstrap"]
            R = dec(pb["arms"]["random"]["mean_regret"])
            arm = dec(pb["arms"]["rgs_v3"]["mean_regret"])
        else:
            ps = load(f"rgs_v3_1_{s}.json")
            R = dec(ps["arms"]["random"]["mean_regret"])
            arm = dec(ps["arms"]["rgs_v31"]["mean_regret"])
        got = fd[s]["value"]
        rel = dec(100) - dec(100) * arm / R
        check(f"r3.decimal.fig1d.{s}.rel",
              abs(rel - dec(got["rel_pct"])) <= Decimal("1e-7"),
              f"{rel} vs {got['rel_pct']}")
        lo = -dec(100) * dec(r["test_ci95"][1]) / R
        hi = -dec(100) * dec(r["test_ci95"][0]) / R
        check(f"r3.decimal.fig1d.{s}.ci",
              abs(lo - dec(got["ci_pct"][0])) <= Decimal("1e-7")
              and abs(hi - dec(got["ci_pct"][1])) <= Decimal("1e-7"))
    fb = plot["fig1"]["b"]
    for r in V31["rows"]:
        s = r["surface"]
        ps = load(f"rgs_v3_1_{s}.json")
        R = dec(ps["arms"]["random"]["mean_regret"])
        got = fb[s]["value"]
        lo = -dec(100) * dec(r["rgs_v31_ci95"][1]) / R
        hi = -dec(100) * dec(r["rgs_v31_ci95"][0]) / R
        check(f"r3.decimal.fig1b.{s}.ci",
              abs(lo - dec(got["ci_pct"][0])) <= Decimal("1e-7")
              and abs(hi - dec(got["ci_pct"][1])) <= Decimal("1e-7"))
        check(f"r3.decimal.fig1b.{s}.rel",
              abs(dec(r["rgs_v31_rel_pct"]) - dec(got["rel_pct"]))
              <= Decimal("1e-9"))


def main():
    OUT.mkdir(exist_ok=True)
    plot_a = rebuild("a")
    plot_b = rebuild("b")
    check("r3.rebuilds_identical_dump", plot_a == plot_b)

    base = json.loads((OUT / "v13_2_baseline_figure24.json").read_text())
    import hashlib
    for n, e in base["files"].items():
        b = (HERE / n).read_bytes()
        check(f"r3.figure24_untouched.{n}",
              hashlib.sha256(b).hexdigest() == e["sha256"]
              and len(b) == e["bytes"])

    third_path(plot_a)

    for rnd in (1, 2):
        res = json.loads((OUT / f"v13_2_round{rnd}_results.json").read_text())
        check(f"r3.round{rnd}_passed", res["passed"] is True
              and res["n_failed"] == 0,
              f"{res['n_checks']} checks, {res['n_failed']} failed")

    n_fail = sum(1 for c in CHECKS if not c["passed"])
    res = {"round": 3, "n_checks": len(CHECKS), "n_failed": n_fail,
           "passed": n_fail == 0, "checks": CHECKS}
    (OUT / "v13_2_round3_results.json").write_text(json.dumps(res, indent=1) + "\n")
    print(f"round3: {len(CHECKS)} checks, {n_fail} failed")
    for c in CHECKS:
        if not c["passed"]:
            print("FAIL", c["check"], c["detail"])
    return n_fail


if __name__ == "__main__":
    raise SystemExit(1 if main() else 0)