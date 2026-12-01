#!/usr/bin/env python3
"""V13.1 figures — verification round 1: point-by-point vs frozen JSONs.

Every datum in v13_1_plot_data.json is re-derived from the frozen source
JSONs in source_data/ (independent of the build script's code path) and
compared. Also checks the source manifest hashes, the unchanged-panel
equality against the historical v13 dump, and disclosure guards (eTIS is
a rejected-proxy boundary, never a fourth external benefit surface).
"""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE / "source_data"
OUT = HERE / "verification"
CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "passed": bool(ok), "detail": str(detail)[:300]})


def load(name):
    return json.loads((SRC / name).read_text())


def close(a, b, tol=1e-9):
    return abs(a - b) <= tol


def rel_ci(ci, R):
    return [-100.0 * ci[1] / R, -100.0 * ci[0] / R]


def main():
    OUT.mkdir(exist_ok=True)
    plot = json.loads((HERE / "v13_1_plot_data.json").read_text())
    v13plot = json.loads((HERE / "v13_plot_data.json").read_text())
    man = json.loads((HERE / "source_manifest_v13_1.json").read_text())

    # ---- manifest integrity
    names = sorted(p.name for p in SRC.iterdir() if p.is_file())
    check("r1.manifest.covers_all", set(names) == set(man["files"]),
          f"{len(names)} files vs {len(man['files'])} entries")
    for n in names:
        b = (SRC / n).read_bytes()
        e = man["files"].get(n, {})
        check(f"r1.manifest.sha.{n}",
              e.get("sha256") == hashlib.sha256(b).hexdigest()
              and e.get("bytes") == len(b))

    V31 = load("rgs_v3_1_summary.json")
    ET = load("etis_summary.json")
    EG = load("etis_gate_audit.json")
    EC = load("etis_ctc_audit.json")
    SC = load("esm_scale_summary.json")

    # ---- fig1 b: 17 forest rows
    fb = plot["fig1"]["b"]
    check("r1.fig1b.n17", len([k for k in fb if not k.startswith("_")]) == 17)
    for r in V31["rows"]:
        s = r["surface"]
        ps = load(f"rgs_v3_1_{s}.json")
        R = ps["arms"]["random"]["mean_regret"]
        got = fb[s]["value"]
        check(f"r1.fig1b.{s}.rel", close(got["rel_pct"], r["rgs_v31_rel_pct"]))
        ci = rel_ci(r["rgs_v31_ci95"], R)
        check(f"r1.fig1b.{s}.ci", close(got["ci_pct"][0], ci[0])
              and close(got["ci_pct"][1], ci[1]))
        check(f"r1.fig1b.{s}.flags",
              got["significant"] == r["significant_benefit"]
              and got["trusts"] == r["v31_trusts"]
              and got["degenerate"] == (r["deg_primary"] or r["deg_fallback"])
              and got["selected_better_arm"] == r["selected_better_arm"]
              and got["p"] == r["rgs_v31_p"])
    R = ET["arms"]["random_n"]["mean_regret"]
    con = ET["contrasts"]["rgs_minus_random"]
    e = fb["etis"]["value"]
    check("r1.fig1b.etis.rel", close(e["rel_pct"], ET["arms"]["rgs"]["relative_regret_reduction_pct"]))
    ci = rel_ci(con["ci95"], R)
    check("r1.fig1b.etis.ci", close(e["ci_pct"][0], ci[0]) and close(e["ci_pct"][1], ci[1]))
    check("r1.fig1b.etis.sig_p", e["significant"] == con["significant"]
          and e["p"] == con["p_two_sided_sign"] and e["significant"] is True)
    check("r1.fig1b.etis.reject_fallback", e["trusts"] == EG["gate_trusts_primary"] is False
          and e["selected_better_arm"] == ET["selected_better_arm_mechanical"] is True)
    check("r1.fig1b.etis.nondegenerate", e["degenerate"] is False)
    order = fb["_order"]
    rels = [fb[s]["value"]["rel_pct"] for s in order]
    check("r1.fig1b.sorted_desc", rels == sorted(rels, reverse=True) and order[0] == "etis")

    # ---- fig1 c: counts recomputed
    V1 = load("rgs_v1_1_summary.json")
    V2 = load("rgs_v2_summary.json")
    V30 = load("rgs_v3_0_summary.json")
    gc = plot["fig1"]["c"]["counts"]["value"]
    v1s = [s for s in V1["surfaces"].values()
           if s["contrasts"]["rgs_minus_random"]["significant"]
           and s["contrasts"]["rgs_minus_random"]["delta"] < 0]
    v1sb = [s for s in v1s if s["gate_selected_better_arm"]]
    v2sb = [r for r in V2["rows"] if r["rgs_significant"] and r["gate_selected_better_arm"]]
    exp_sig = [len(v1s), V2["all_rgs_significant_benefit_count"],
               sum(r["significant_benefit"] for r in V30["rows"]),
               sum(r["significant_benefit"] for r in V31["rows"]) + 1]
    exp_cor = [V1["gate_selected_better_arm_count"],
               V1["gate_selected_better_arm_count"] + V2["v2_gate_selected_better_arm_count"],
               sum(r["selected_better_arm"] for r in V30["rows"]),
               sum(r["selected_better_arm"] for r in V31["rows"]) + 1]
    exp_sb = [len(v1sb), len(v2sb), V30["S3_significant_and_better_count"],
              sum(r["significant_benefit"] and r["selected_better_arm"] for r in V31["rows"]) + 1]
    check("r1.fig1c.significant", gc["significant"] == exp_sig and exp_sig[3] == 13,
          f"{gc['significant']} vs {exp_sig}")
    check("r1.fig1c.correct", gc["correct_arm"] == exp_cor and exp_cor[3] == 11,
          f"{gc['correct_arm']} vs {exp_cor}")
    check("r1.fig1c.sigbetter", gc["significant_and_correct"] == exp_sb and exp_sb[3] == 10,
          f"{gc['significant_and_correct']} vs {exp_sb}")
    check("r1.fig1c.n", gc["versions_n"] == [7, 12, 14, 17])

    # ---- fig2 unchanged vs historical v13 dump
    check("r1.fig2.equals_v13", plot["fig2"] == v13plot["fig2"])

    # ---- fig3 a: 8M headline + 35M paired
    fa = plot["fig3"]["a"]
    check("r1.fig3a.three_surfaces", sorted(k for k in fa if not k.startswith("_"))
          == ["gba1_esm", "gck_missense_esm", "rad51d_esm"])
    key = {"gba1_esm": "gba1", "rad51d_esm": "rad51d", "gck_missense_esm": "gck_missense"}
    for s in key:
        ps = load(f"rgs_v3_1_{s}.json")
        r = [x for x in V31["rows"] if x["surface"] == s][0]
        sr = [x for x in SC["rows"] if x["surface"] == key[s]][0]
        sps = load(f"esm_scale_{key[s]}.json")
        got = fa[s]["value"]
        R = ps["arms"]["random"]["mean_regret"]
        check(f"r1.fig3a.{s}.8m", close(got["rel_pct"], r["rgs_v31_rel_pct"])
              and close(got["ci_pct"][0], rel_ci(r["rgs_v31_ci95"], R)[0])
              and close(got["ci_pct"][1], rel_ci(r["rgs_v31_ci95"], R)[1])
              and got["p"] == r["rgs_v31_p"]
              and close(got["fallback_rel_pct"], ps["arms"]["fallback"]["relative_regret_reduction_pct"]))
        R35 = sps["arms"]["random"]["mean_regret"]
        check(f"r1.fig3a.{s}.35m", close(got["rel_pct_35m"], sr["rel_pct_35m"])
              and close(got["rel_pct_35m"], sps["arms"]["esm35"]["relative_regret_reduction_pct"])
              and close(got["ci_pct_35m"][0], rel_ci(sr["ci95_35m"], R35)[0])
              and close(got["ci_pct_35m"][1], rel_ci(sr["ci95_35m"], R35)[1])
              and got["p_35m"] == sr["p_35m"] and sr["significant_35m"] is True)
        check(f"r1.fig3a.{s}.paired", got["paired_p"] == sr["paired_p"]
              and close(got["paired_delta"], sr["paired_delta_35m_minus_8m"])
              and sr["paired_p"] > 0.05)
        check(f"r1.fig3a.{s}.8m_anchor", close(sr["rel_pct_8m"], r["rgs_v31_rel_pct"], 1e-9))
    for panel in ("b", "c", "d"):
        check(f"r1.fig3{panel}.equals_v13", plot["fig3"][panel] == v13plot["fig3"][panel])

    # ---- fig3 e: eTIS boundary
    fe = plot["fig3"]["e"]["etis"]["value"]
    Re = ET["arms"]["random_n"]["mean_regret"]
    cb = ET["contrasts"]["blind_frozen_minus_random"]
    cr = ET["contrasts"]["rgs_minus_random"]
    check("r1.fig3e.proxy", close(fe["proxy_rel_pct"], ET["arms"]["blind_frozen_bon"]["relative_regret_reduction_pct"])
          and close(fe["proxy_ci_pct"][0], rel_ci(cb["ci95"], Re)[0])
          and close(fe["proxy_ci_pct"][1], rel_ci(cb["ci95"], Re)[1])
          and fe["proxy_p"] == cb["p_two_sided_sign"] and fe["proxy_significant"] is False)
    check("r1.fig3e.fallback", close(fe["fallback_rel_pct"], ET["arms"]["rgs"]["relative_regret_reduction_pct"])
          and close(fe["fallback_ci_pct"][0], rel_ci(cr["ci95"], Re)[0])
          and close(fe["fallback_ci_pct"][1], rel_ci(cr["ci95"], Re)[1])
          and fe["fallback_p"] == cr["p_two_sided_sign"] and fe["fallback_significant"] is True)
    check("r1.fig3e.gate", fe["gate_trusts_primary"] is False
          and fe["selected_arm"] == "ridge" and fe["selected_better_arm"] is True
          and close(fe["dev_recall_cnn"], EG["dev_tail_recall"]["cnn"])
          and close(fe["dev_recall_ridge"], EG["dev_tail_recall"]["ridge"]))
    check("r1.fig3e.ctc", fe["ctc_t_cnn"] == EC["cnn"]["t"] == 1500
          and fe["ctc_t_ridge"] == EC["ridge"]["t"] == 1348)
    proto_txt = json.dumps(load("etis_frozen_protocol.json"))
    eta2 = float(re.search(r"eta2 suffix30 = ([0-9.]+)", proto_txt).group(1))
    ceil = float(re.search(r"\(([0-9.]+)% of eligible rows", proto_txt).group(1))
    sub6 = load("etis_secondary_sub6.json")
    check("r1.fig3e.mechanism", close(fe["eta2_suffix30"], eta2)
          and close(fe["ceiling_frac"], ceil / 100.0)
          and fe["sub6_shared_n"] == sub6["shared_n"] == 154
          and all(v < 0 for v in fe["sub6_spearman"].values()))
    check("r1.fig3e.jitter", close(fe["jitter_ridge_1e-12"],
                                   ET["jitter_point_sensitivity"]["ridge"]["rel_pct_jitter_1e-12"])
          and close(fe["jitter_ridge_1e-12"], fe["fallback_rel_pct"]))
    check("r1.fig3e.not_fourth_benefit", fe["proxy_significant"] is False
          and ET["transfer_positive_S1"] is False)

    # ---- fig4 a: 19 certificate points
    C2 = load("ctc_gate_v2_summary.json")
    CE = load("ctc_v2_extended_summary.json")
    pts = {p["surface"]: p for p in plot["fig4"]["a"]["certificates"]["value"]}
    check("r1.fig4a.n19", len(pts) == 19)
    for r in C2["rows"] + CE["rows"]:
        s = r["surface"]
        tk = "ctc_trusts" if "ctc_trusts" in r else "ctc_v2_trusts"
        bk = "selected_better_arm" if "selected_better_arm" in r else "selected_better_arm_mechanical"
        check(f"r1.fig4a.{s}", pts[s]["tp"] == r["t_primary"] and pts[s]["tf"] == r["t_fallback"]
              and pts[s]["trusts"] == r[tk] == (r["t_primary"] <= r["t_fallback"])
              and pts[s]["better"] == r[bk])
    check("r1.fig4a.etis", pts["etis"]["tp"] == 1500 and pts["etis"]["tf"] == 1348
          and pts["etis"]["trusts"] is False and pts["etis"]["better"] is True
          and pts["etis"]["deg"] is False)

    # ---- fig4 b: 13-surface counts
    gb = plot["fig4"]["b"]["counts"]["value"]
    c1v2five = sum(1 for r in CE["rows"] if r["family"] == "v2_multisurface"
                   and ("primary" if r["t_primary_v1_recomputed"] <= r["t_fallback_v1_recomputed"]
                        else "fallback") == r["mechanical_better_arm"])
    c2v2five = sum(r["selected_better_arm_mechanical"] for r in CE["rows"]
                   if r["family"] == "v2_multisurface")
    check("r1.fig4b.ctcv2_13", gb["ctcv2_13"] == C2["selected_better_arm_count"] + c2v2five + 1 == 11)
    check("r1.fig4b.ctcv1_12", gb["ctcv1_12"] == C2["v1_selected_better_arm_count"] + c1v2five)
    check("r1.fig4b.rgs13", gb["rgs13"] == V1["gate_selected_better_arm_count"]
          + V2["v2_gate_selected_better_arm_count"] + 1 == 9)
    check("r1.fig4b.dens", gb["denominators"] == [13, 12, 13])
    esm = [r for r in CE["rows"] if r["family"] != "v2_multisurface"]
    check("r1.fig4b.esm", gb["esm_trust_esm"] == sum(r["ctc_v2_trusts"] for r in esm) == 6
          and gb["esm_sound"] == sum(r["decision_quality_class"] == "structurally_sound" for r in esm) == 6)
    check("r1.fig4b.v31_17", gb["v31_sig"] == 13 and gb["v31_sigbetter"] == 10)
    for panel in ("c", "d"):
        check(f"r1.fig4{panel}.equals_v13", plot["fig4"][panel] == v13plot["fig4"][panel])

    n_fail = sum(1 for c in CHECKS if not c["passed"])
    res = {"round": 1, "n_checks": len(CHECKS), "n_failed": n_fail,
           "passed": n_fail == 0, "checks": CHECKS}
    (OUT / "v13_1_round1_results.json").write_text(json.dumps(res, indent=1) + "\n")
    print(f"round1: {len(CHECKS)} checks, {n_fail} failed")
    for c in CHECKS:
        if not c["passed"]:
            print("FAIL", c["check"], c["detail"])
    return n_fail


if __name__ == "__main__":
    raise SystemExit(1 if main() else 0)