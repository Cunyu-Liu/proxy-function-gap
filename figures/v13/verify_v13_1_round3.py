#!/usr/bin/env python3
"""V13.1 figures — verification round 3: deterministic rebuild + third path.

1. Rebuild all four figures twice in clean temporary directories (fresh
   copies of build_v13_1_figures.py, the untouched build_v13_figures.py,
   figure_style_v13.py and source_data) and require every deliverable byte
   (PDF / 300dpi PNG / SVG x4 + v13_1_plot_data.json +
   source_manifest_v13_1.json) to equal the shipped artifacts, both times.
2. Rebuild with the UNTOUCHED v13 builder alone and require Figure2 bytes
   to equal the shipped Figure2 (proof Figure2 was not modified).
3. Third independent arithmetic path (decimal.Decimal on repr strings;
   rel% = 100 - 100*arm/R; counts via filter) against the rebuilt dump.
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

FIGS = ["Figure1_rgs_v3_multisurface", "Figure2_ablations_degeneracy",
        "Figure3_external", "Figure4_ctc_certificates"]


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "passed": bool(ok), "detail": str(detail)[:300]})


def load(name):
    return json.loads((SRC / name).read_text())


def dec(x):
    return Decimal(repr(float(x)))


def rebuild(tag, script):
    with tempfile.TemporaryDirectory(prefix=f"v13_1_rebuild_{tag}_") as td:
        td = Path(td)
        for f in ("build_v13_1_figures.py", "build_v13_figures.py",
                  "figure_style_v13.py", "source_manifest.json"):
            shutil.copy2(HERE / f, td / f)
        shutil.copytree(SRC, td / "source_data")
        proc = subprocess.run([sys.executable, script], cwd=td,
                              capture_output=True, text=True)
        check(f"r3.rebuild_{tag}.exit", proc.returncode == 0, proc.stderr[-400:])
        files = [f"{fig}.{ext}" for fig in FIGS for ext in ("pdf", "png", "svg")]
        files += ["v13_1_plot_data.json", "source_manifest_v13_1.json"]
        for f in files:
            a = (HERE / f).read_bytes()
            b = (td / f).read_bytes()
            check(f"r3.byte_{tag}.{f}", a == b, f"{len(a)} vs {len(b)} bytes")
        return json.loads((td / "v13_1_plot_data.json").read_text())


def v13_figure2_check():
    with tempfile.TemporaryDirectory(prefix="v13_fig2_") as td:
        td = Path(td)
        for f in ("build_v13_figures.py", "figure_style_v13.py"):
            shutil.copy2(HERE / f, td / f)
        shutil.copytree(SRC, td / "source_data")
        proc = subprocess.run([sys.executable, "build_v13_figures.py"], cwd=td,
                              capture_output=True, text=True)
        check("r3.v13_rebuild.exit", proc.returncode == 0, proc.stderr[-400:])
        for ext in ("pdf", "png", "svg"):
            f = f"Figure2_ablations_degeneracy.{ext}"
            check(f"r3.figure2_untouched.{ext}",
                  (HERE / f).read_bytes() == (td / f).read_bytes())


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
    et = load("etis_summary.json")
    R = dec(et["arms"]["random_n"]["mean_regret"])
    rel = float(Decimal(100) - Decimal(100) * dec(et["arms"]["rgs"]["mean_regret"]) / R)
    relb = float(Decimal(100) - Decimal(100) * dec(et["arms"]["blind_frozen_bon"]["mean_regret"]) / R)
    con = et["contrasts"]["rgs_minus_random"]
    got = fb["etis"]["value"]
    check("r3.dec.etis.rel", abs(rel - got["rel_pct"]) < 1e-8)
    check("r3.dec.etis.ci",
          abs(float(-Decimal(100) * dec(con["ci95"][1]) / R) - got["ci_pct"][0]) < 1e-8
          and abs(float(-Decimal(100) * dec(con["ci95"][0]) / R) - got["ci_pct"][1]) < 1e-8)
    ge = plot["fig3"]["e"]["etis"]["value"]
    check("r3.dec.etis.proxy", abs(relb - ge["proxy_rel_pct"]) < 1e-8)
    # counts via filter over 17 surfaces
    rows17 = list(v31["rows"]) + [{"significant_benefit": got["significant"],
                                   "selected_better_arm": got["selected_better_arm"]}]
    sig = len(list(filter(lambda r: r["significant_benefit"], rows17)))
    cor = len(list(filter(lambda r: r["selected_better_arm"], rows17)))
    sb = len(list(filter(lambda r: r["significant_benefit"] and r["selected_better_arm"],
                         rows17)))
    gc = plot["fig1"]["c"]["counts"]["value"]
    check("r3.counts17", (sig, cor, sb) == (13, 11, 10)
          and gc["significant"][3] == sig and gc["correct_arm"][3] == cor
          and gc["significant_and_correct"][3] == sb)
    # 35M decimal path
    sc = load("esm_scale_summary.json")
    key = {"gba1_esm": "gba1", "rad51d_esm": "rad51d", "gck_missense_esm": "gck_missense"}
    for s, k in key.items():
        p = load(f"esm_scale_{k}.json")
        R35 = dec(p["arms"]["random"]["mean_regret"])
        rel35 = float(Decimal(100) - Decimal(100) * dec(p["arms"]["esm35"]["mean_regret"]) / R35)
        sr = [x for x in sc["rows"] if x["surface"] == k][0]
        got = plot["fig3"]["a"][s]["value"]
        check(f"r3.dec.35m.{k}", abs(rel35 - got["rel_pct_35m"]) < 1e-8
              and abs(float(-Decimal(100) * dec(sr["ci95_35m"][1]) / R35)
                      - got["ci_pct_35m"][0]) < 1e-8)
    # CTC 19 points trust re-derivation
    c2 = load("ctc_gate_v2_summary.json")
    ce = load("ctc_v2_extended_summary.json")
    ec = load("etis_ctc_audit.json")
    pts = {p["surface"]: p for p in plot["fig4"]["a"]["certificates"]["value"]}
    n_trust = 0
    for r in c2["rows"] + ce["rows"]:
        tp, tf = r["t_primary"], r["t_fallback"]
        trust = tp <= tf
        key_t = "ctc_trusts" if "ctc_trusts" in r else "ctc_v2_trusts"
        check(f"r3.ctc.{r['surface']}", pts[r["surface"]]["trusts"] == trust == r[key_t]
              and (pts[r["surface"]]["tp"], pts[r["surface"]]["tf"]) == (tp, tf))
        n_trust += int(trust)
    check("r3.ctc.etis", pts["etis"]["trusts"] == (ec["cnn"]["t"] <= ec["ridge"]["t"]) is False
          and (pts["etis"]["tp"], pts["etis"]["tf"]) == (1500, 1348))
    check("r3.ctc.trust_total", n_trust == 15)


def main():
    OUT.mkdir(exist_ok=True)
    for rnd in (1, 2):
        res = json.loads((OUT / f"v13_1_round{rnd}_results.json").read_text())
        check(f"r3.round{rnd}_passed", res["passed"] and res["n_failed"] == 0)
    plot_a = rebuild("a", "build_v13_1_figures.py")
    plot_b = rebuild("b", "build_v13_1_figures.py")
    check("r3.rebuild_stable", plot_a == plot_b)
    v13_figure2_check()
    third_path(plot_a)
    n_fail = sum(1 for c in CHECKS if not c["passed"])
    res = {"round": 3, "n_checks": len(CHECKS), "n_failed": n_fail,
           "passed": n_fail == 0, "checks": CHECKS}
    (OUT / "v13_1_round3_results.json").write_text(json.dumps(res, indent=1) + "\n")
    print(f"round3: {len(CHECKS)} checks, {n_fail} failed")
    for c in CHECKS:
        if not c["passed"]:
            print("FAIL", c["check"], c["detail"])
    return n_fail


if __name__ == "__main__":
    raise SystemExit(1 if main() else 0)