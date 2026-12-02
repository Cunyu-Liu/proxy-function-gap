#!/usr/bin/env python3
"""V13.3 figures — verification round 3: deterministic rebuild + third path.

1. Rebuild Figure1/Figure5 twice in clean temporary directories (fresh
   copies of build_v13_3_figures.py + the untouched v13/v13.1/v13.2 builders
   + figure_style_v13.py + source_data + the v13.1/v13.2 manifests) and
   require every deliverable byte (PDF / 300dpi PNG / SVG x2 +
   v13_3_plot_data.json + source_manifest_v13_3.json) to equal the shipped
   artifacts, both times.
2. Figure2/Figure3/Figure4 bytes must still equal the pre-build v13.2
   baseline (proof the v13.3 builder never writes them).
3. Third independent arithmetic path (decimal.Decimal on repr strings):
   fig5 deltas / CIs / p exact vs frozen; GB1 cost pp = 100*(gated-proxy)/R
   and eTIS delta from arm means; fig1 d rel% = 100-100*arm/R and CI rescale
   -100*hi/R, -100*lo/R for all 16 partition rows.
4. Assert rounds 1 and 2 both passed.
"""
from __future__ import annotations

import hashlib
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

FIGS = ["Figure1_rgs_v3_multisurface", "Figure5_gate_increment"]


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "passed": bool(ok), "detail": str(detail)[:300]})


def load(name):
    return json.loads((SRC / name).read_text())


def dec(x):
    return Decimal(repr(float(x)))


def rebuild(tag):
    with tempfile.TemporaryDirectory(prefix=f"v13_3_rebuild_{tag}_") as td:
        td = Path(td)
        for f in ("build_v13_3_figures.py", "build_v13_2_figures.py",
                  "build_v13_1_figures.py", "build_v13_figures.py",
                  "figure_style_v13.py", "source_manifest.json",
                  "source_manifest_v13_1.json", "source_manifest_v13_2.json"):
            shutil.copy2(HERE / f, td / f)
        shutil.copytree(SRC, td / "source_data")
        proc = subprocess.run([sys.executable, "build_v13_3_figures.py"],
                              cwd=td, capture_output=True, text=True)
        check(f"r3.rebuild_{tag}.exit", proc.returncode == 0, proc.stderr[-400:])
        files = [f"{fig}.{ext}" for fig in FIGS for ext in ("pdf", "png", "svg")]
        files += ["v13_3_plot_data.json", "source_manifest_v13_3.json"]
        for f in files:
            a = (HERE / f).read_bytes()
            b = (td / f).read_bytes()
            check(f"r3.byte_{tag}.{f}", a == b, f"{len(a)} vs {len(b)} bytes")
        return json.loads((td / "v13_3_plot_data.json").read_text())


def third_path(plot):
    GI = load("gate_increment_per_surface.json")
    AB = load("rgs_v3_2_abstain_summary.json")
    ET = load("etis_summary.json")
    H4 = load("hek_n50_v4_summary.json")
    fa = plot["fig5"]["a"]
    for s in GI:
        if not GI[s]["deployed"]:
            continue
        d = GI[s]
        got = fa[s]["value"]
        for key, cname in (("fb", "gated_minus_always_fallback"),
                           ("oracle", "gated_minus_oracle"),
                           ("proxy", "gated_minus_always_proxy")):
            con = d["contrasts"][cname]
            check(f"r3.decimal.fig5.{s}.{key}.delta",
                  dec(con["delta"]) == dec(got[key]["delta"]))
            check(f"r3.decimal.fig5.{s}.{key}.ci",
                  [dec(x) for x in con["ci95"]]
                  == [dec(x) for x in got[key]["ci95"]])
            check(f"r3.decimal.fig5.{s}.{key}.p",
                  dec(con["p"]) == dec(got[key]["p"]))
    g = GI["scenario_gb1"]
    R = dec(g["random_mean_regret"])
    cost = dec(100) * (dec(g["arms"]["gated"]["mean_regret"])
                       - dec(g["arms"]["always_proxy"]["mean_regret"])) / R
    check("r3.decimal.gb1.cost", abs(cost - dec(30.765580514710017))
          <= Decimal("1e-9"), str(cost))
    e = GI["etis_tie"]
    dl = dec(e["arms"]["gated"]["mean_regret"]) - dec(e["arms"]["always_proxy"]["mean_regret"])
    check("r3.decimal.etis.delta",
          abs(dl - dec(e["contrasts"]["gated_minus_always_proxy"]["delta"]))
          <= Decimal("1e-9"), str(dl))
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


def main():
    OUT.mkdir(exist_ok=True)
    plot_a = rebuild("a")
    plot_b = rebuild("b")
    check("r3.rebuilds_identical_dump", plot_a == plot_b)

    base = json.loads((OUT / "v13_3_baseline_figure234.json").read_text())
    for n, e in base["files"].items():
        b = (HERE / n).read_bytes()
        check(f"r3.figure234_untouched.{n}",
              hashlib.sha256(b).hexdigest() == e["sha256"]
              and len(b) == e["bytes"])

    third_path(plot_a)

    for rnd in (1, 2):
        res = json.loads((OUT / f"v13_3_round{rnd}_results.json").read_text())
        check(f"r3.round{rnd}_passed", res["passed"] is True
              and res["n_failed"] == 0,
              f"{res['n_checks']} checks, {res['n_failed']} failed")

    n_fail = sum(1 for c in CHECKS if not c["passed"])
    res = {"round": 3, "n_checks": len(CHECKS), "n_failed": n_fail,
           "passed": n_fail == 0, "checks": CHECKS}
    (OUT / "v13_3_round3_results.json").write_text(json.dumps(res, indent=1) + "\n")
    print(f"round3: {len(CHECKS)} checks, {n_fail} failed")
    for c in CHECKS:
        if not c["passed"]:
            print("FAIL", c["check"], c["detail"])
    return n_fail


if __name__ == "__main__":
    raise SystemExit(1 if main() else 0)