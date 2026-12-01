#!/usr/bin/env python3
"""V13.2 figures — verification round 1: point-by-point vs frozen JSONs.

Every datum in v13_2_plot_data.json is re-derived from the frozen source
JSONs (independent of the build script's code path) and compared:
  - fig1 b: 17 forest rows must equal the v13.1 dump AND re-derive from the
    frozen v3.1/eTIS JSONs; abstain/legacy marks must match the frozen v3.2
    abstain summary decisions under the disclosed caliber mapping;
  - fig1 c: historical counts recomputed + v3.2 deployed/abstained counts;
  - fig1 d: all 16 partition rows (rel%, CI, delta, p, significance,
    decision, selected arm, mechanism class) vs the frozen v3.2 summary,
    with the % rescaling re-derived from each surface's frozen RandomN mean;
  - fig3 a-e: unchanged panels must equal the v13.1 dump; the new RBM20 35M
    footnote numbers vs the frozen 35M summary;
  - manifest integrity (incl. byte-identity of the 4 new source copies with
    their staging originals) and Figure2/4 byte baseline guards.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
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


STAGING_ORIGINALS = {
    "rgs_v3_2_abstain_summary.json":
        ROOT / ".pool_staging/rgs_v3_2_abstain_staging/results/summary.json",
    "rgs_v3_2_abstain_dev_stats.json":
        ROOT / ".pool_staging/rgs_v3_2_abstain_staging/results/dev_stats.json",
    "hek_n50_v4_summary.json":
        ROOT / "deliverables/reports/docs/HEK_N50_V4_20261201_evidence/summary.json",
    "rbm20_splice_35m_summary.json":
        ROOT / ".pool_staging/rbm20_splice_35m_staging/round3_data/splice_35m_summary.json",
}


def main():
    OUT.mkdir(exist_ok=True)
    plot = json.loads((HERE / "v13_2_plot_data.json").read_text())
    v131plot = json.loads((HERE / "v13_1_plot_data.json").read_text())
    man = json.loads((HERE / "source_manifest_v13_2.json").read_text())
    base = json.loads((OUT / "v13_2_baseline_figure24.json").read_text())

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
    for n, orig in STAGING_ORIGINALS.items():
        check(f"r1.manifest.staging_byte_identity.{n}",
              (SRC / n).read_bytes() == orig.read_bytes(), str(orig))

    # ---- Figure2/4 untouched (pre-build baseline)
    for n, e in base["files"].items():
        b = (HERE / n).read_bytes()
        check(f"r1.untouched.{n}",
              hashlib.sha256(b).hexdigest() == e["sha256"]
              and len(b) == e["bytes"])

    V31 = load("rgs_v3_1_summary.json")
    ET = load("etis_summary.json")
    EG = load("etis_gate_audit.json")
    AB = load("rgs_v3_2_abstain_summary.json")
    H4 = load("hek_n50_v4_summary.json")
    R35 = load("rbm20_splice_35m_summary.json")
    ROWS = {r["surface"]: r for r in AB["rows"]}
    CAND = [r for r in AB["rows"] if r["role"] == "candidate"]

    # ---- fig1 b: 17 forest rows unchanged vs v13.1 + re-derived
    fb = plot["fig1"]["b"]
    fb_old = v131plot["fig1"]["b"]
    check("r1.fig1b.n17", len([k for k in fb if not k.startswith("_")
                               and k != "_v32_mapping"]) == 17)
    for r in V31["rows"]:
        s = r["surface"]
        ps = load(f"rgs_v3_1_{s}.json")
        R = ps["arms"]["random"]["mean_regret"]
        got = fb[s]["value"]
        check(f"r1.fig1b.{s}.equals_v13_1", got == fb_old[s]["value"])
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
    check("r1.fig1b.etis.equals_v13_1", e == fb_old["etis"]["value"])
    check("r1.fig1b.etis.rel",
          close(e["rel_pct"], ET["arms"]["rgs"]["relative_regret_reduction_pct"]))
    ci = rel_ci(con["ci95"], R)
    check("r1.fig1b.etis.ci", close(e["ci_pct"][0], ci[0])
          and close(e["ci_pct"][1], ci[1]))
    check("r1.fig1b.etis.sig_p", e["significant"] == con["significant"]
          and e["p"] == con["p_two_sided_sign"] and e["significant"] is True)
    order = fb["_order"]
    rels = [fb[s]["value"]["rel_pct"] for s in order]
    check("r1.fig1b.sorted_desc", rels == sorted(rels, reverse=True)
          and order[0] == "etis")

    # ---- fig1 b: abstain / legacy marks vs frozen v3.2 decisions
    mapping = {r["surface"]: r["surface"] for r in CAND}
    mapping["n50_hek293t_r1"] = "hek_n50_v4"
    v31_surfaces = {r["surface"] for r in V31["rows"]}
    exp_marks = sorted(s for s, t in mapping.items()
                       if s in v31_surfaces
                       and ROWS[t]["decision"] == "abstain")
    check("r1.fig1b.abstain_marks", fb["_abstain_marks"] == exp_marks,
          f"{fb['_abstain_marks']} vs {exp_marks}")
    check("r1.fig1b.abstain_marks.n4", len(exp_marks) == 4)
    check("r1.fig1b.legacy_marks", fb["_legacy_marks"] == ["cao_pc3"]
          and ROWS["cao_pc3"]["role"] == "legacy_reference")
    mp = fb["_v32_mapping"]["value"]
    check("r1.fig1b.mapping", mp["v31_to_v32"] == mapping
          and mp["abstained_v32"] == AB["abstained_surfaces"]
          and mp["deployed_v32"] == AB["deployed_surfaces"])

    # ---- fig1 c: counts recomputed
    V1 = load("rgs_v1_1_summary.json")
    V2 = load("rgs_v2_summary.json")
    V30 = load("rgs_v3_0_summary.json")
    gc = plot["fig1"]["c"]["counts"]["value"]
    v1s = [s for s in V1["surfaces"].values()
           if s["contrasts"]["rgs_minus_random"]["significant"]
           and s["contrasts"]["rgs_minus_random"]["delta"] < 0]
    v1sb = [s for s in v1s if s["gate_selected_better_arm"]]
    v2sb = [r for r in V2["rows"] if r["rgs_significant"]
            and r["gate_selected_better_arm"]]
    exp_sig = [len(v1s), V2["all_rgs_significant_benefit_count"],
               sum(r["significant_benefit"] for r in V30["rows"]),
               sum(r["significant_benefit"] for r in V31["rows"]) + 1]
    exp_cor = [V1["gate_selected_better_arm_count"],
               V1["gate_selected_better_arm_count"]
               + V2["v2_gate_selected_better_arm_count"],
               sum(r["selected_better_arm"] for r in V30["rows"]),
               sum(r["selected_better_arm"] for r in V31["rows"]) + 1]
    exp_sb = [len(v1sb), len(v2sb), V30["S3_significant_and_better_count"],
              sum(r["significant_benefit"] and r["selected_better_arm"]
                  for r in V31["rows"]) + 1]
    check("r1.fig1c.significant", gc["significant"] == exp_sig
          and exp_sig[3] == 13)
    check("r1.fig1c.correct", gc["correct_arm"] == exp_cor
          and exp_cor[3] == 11)
    check("r1.fig1c.sigbetter", gc["significant_and_correct"] == exp_sb
          and exp_sb[3] == 10)
    check("r1.fig1c.n", gc["versions_n"] == [7, 12, 14, 17, 16])
    dep = [r for r in CAND if r["decision"] == "deploy"]
    abs_ = [r for r in CAND if r["decision"] == "abstain"]
    check("r1.fig1c.v32_deployed", gc["v32_deployed"] == len(dep)
          == AB["n_deployed"] == 12)
    check("r1.fig1c.v32_abstained", gc["v32_abstained"] == len(abs_)
          == AB["n_abstained"] == 4)
    check("r1.fig1c.v32_all_sig",
          gc["v32_deployed_significant"]
          == sum(r["test_significant"] for r in dep) == 12
          and gc["v32_goal_met"] == AB["goal_met"] is True)
    check("r1.fig1c.v32_candidates", gc["v32_n_candidates"]
          == AB["n_candidates"] == len(CAND) == 16)

    # ---- fig1 d: partition rows vs frozen v3.2 summary
    fd = plot["fig1"]["d"]
    check("r1.fig1d.n16", len([k for k in fd if not k.startswith("_")]) == 16)
    for r in CAND:
        s = r["surface"]
        got = fd[s]["value"]
        if s == "etis_tie":
            R = ET["arms"]["random_n"]["mean_regret"]
        elif s == "hek_n50_v4":
            R = H4["primary_cluster_bootstrap"]["arms"]["random"]["mean_regret"]
        else:
            R = load(f"rgs_v3_1_{s}.json")["arms"]["random"]["mean_regret"]
        check(f"r1.fig1d.{s}.rel", close(got["rel_pct"], r["test_rel_pct"]))
        ci = rel_ci(r["test_ci95"], R)
        check(f"r1.fig1d.{s}.ci", close(got["ci_pct"][0], ci[0])
              and close(got["ci_pct"][1], ci[1]))
        check(f"r1.fig1d.{s}.delta", close(got["delta"], r["test_delta"])
              and got["delta_ci95"] == r["test_ci95"]
              and close(got["random_regret"], R))
        check(f"r1.fig1d.{s}.p_sig_dec", got["p"] == r["test_p"]
              and got["significant"] == r["test_significant"]
              and got["decision"] == r["decision"]
              and got["selected_arm"] == r["frozen_selected_arm"])
        if r["decision"] == "deploy":
            check(f"r1.fig1d.{s}.deploy_ci_excludes_0",
                  r["test_ci95"][1] < 0 and r["test_p"] < 0.05
                  and got["ci_pct"][0] > 0 and got["significant"] is True
                  and got["cost"] is False)
        else:
            check(f"r1.fig1d.{s}.abstain_mechanism",
                  got["mechanism"] is not None
                  and got["cost"] == (s in {c["surface"] for c in
                                            AB["abstained_significant_costs"]}))
    costs = {c["surface"]: c for c in AB["abstained_significant_costs"]}
    check("r1.fig1d.cost_set", set(costs) == {"hek_n50_v4", "gse304851_gck"})
    for s, c in costs.items():
        check(f"r1.fig1d.cost.{s}",
              close(fd[s]["value"]["rel_pct"], c["forgone_rel_pct"])
              and fd[s]["value"]["p"] == c["forgone_p"]
              and fd[s]["value"]["significant"] is True
              and fd[s]["value"]["decision"] == "abstain")
    check("r1.fig1d.correct_abstains",
          all(fd[s]["value"]["significant"] is False
              for s in ("gse349290", "rbm20_splice_esm")))
    order = fd["_order"]
    rels = [fd[s]["value"]["rel_pct"] for s in order]
    check("r1.fig1d.sorted_desc", rels == sorted(rels, reverse=True))
    sm = fd["_summary"]["value"]
    check("r1.fig1d.summary_counts",
          sm["n_candidates"] == AB["n_candidates"]
          and sm["n_deployed"] == AB["n_deployed"]
          and sm["n_abstained"] == AB["n_abstained"]
          and sm["goal_met"] == AB["goal_met"] is True
          and sm["all_deployed_significant"]
          == AB["all_deployed_significant"] is True
          and sm["deployed_null_candidates"] == [] )
    check("r1.fig1d.protocol_sha",
          sm["protocol_sha256"] == AB["protocol_sha256"]
          == "258ce3154864dba94b92c701e1b439fd709a2a75b5a43f74fd817ee33e4581c2")
    check("r1.fig1d.predictions", sm["predictions"] == AB["predictions"]
          and all(v is True for k, v in AB["predictions"].items()
                  if k != "P7_sensitivities")
          and all(AB["predictions"]["P7_sensitivities"].values()))
    check("r1.fig1d.sensitivities", sm["sensitivities"] == AB["sensitivities"])
    check("r1.fig1d.legacy_row", sm["legacy_row"] == ROWS["cao_pc3"]
          and ROWS["cao_pc3"]["test_significant"] is False)
    check("r1.fig1d.disclosures", sm["disclosures"] == AB["disclosures"]
          and len(AB["disclosures"]) == 4)
    check("r1.fig1d.non_blind", "NOT a blind test" in sm["nature"])
    s1 = AB["sensitivities"]["S1_legacy_cao_pc3_as_candidate"]
    s3 = AB["sensitivities"]["S3_rbm20_splice_v2"]
    s4 = AB["sensitivities"]["S4_hek_alpha_025"]
    check("r1.fig1d.S1_failure_disclosed",
          s1["deployed_null_if_counted"] is True
          and s1["test_significant"] is False
          and close(s1["test_rel_pct"], 0.31875059655481897))
    check("r1.fig1d.S3_failure_disclosed",
          s3["decision"] == "deploy" and s3["test_significant"] is False
          and s3["esm_dev"]["r2_raw"] >= 0.05
          and close(s3["test_rel_pct"], -2.7677788333864175))
    check("r1.fig1d.S4_sensitivity", s4["decision"] == "deploy"
          and s4["per_arm_alpha"] == 0.025
          and s4["arm_signal"]["kmer_ridge"] is True)

    # ---- fig3 a-e: unchanged panels equal v13.1 dump
    for panel in ("a", "b", "c", "d"):
        check(f"r1.fig3{panel}.equals_v13_1",
              plot["fig3"][panel] == v131plot["fig3"][panel])
    check("r1.fig3e.etis.equals_v13_1",
          plot["fig3"]["e"]["etis"] == v131plot["fig3"]["e"]["etis"])

    # ---- fig3 e: RBM20 35M footnote vs frozen 35M summary
    note = plot["fig3"]["e"]["rbm20_35m_note"]["value"]
    sv1, sv2 = R35["splits"]["split_v1"], R35["splits"]["split_v2"]
    check("r1.fig3e.note_v1",
          close(note["split_v1_rel_pct"],
                sv1["arms"]["esm35"]["relative_regret_reduction_pct"])
          and note["split_v1_p"] == sv1["contrasts"]["esm35_minus_random"]["p"]
          and sv1["contrasts"]["esm35_minus_random"]["significant"] is False)
    check("r1.fig3e.note_v2",
          close(note["split_v2_rel_pct"],
                sv2["arms"]["esm35"]["relative_regret_reduction_pct"])
          and note["split_v2_p"] == sv2["contrasts"]["esm35_minus_random"]["p"]
          and sv2["contrasts"]["esm35_minus_random"]["significant"] is False)
    check("r1.fig3e.note_r2",
          close(note["split_v1_test_r2"],
                R35["stability"]["test_r2_esm35"]["split_v1"])
          and close(note["split_v2_test_r2"],
                R35["stability"]["test_r2_esm35"]["split_v2"]))
    check("r1.fig3e.note_boundary",
          note["s1_met"] == R35["stability"]["S1_dual_split_stability_met"]
          is False and note["promotion"] == R35["promotion"]
          and "INTRINSIC boundary" in R35["promotion"]
          and note["protocol_sha256"] == R35["protocol_sha256"])

    n_fail = sum(1 for c in CHECKS if not c["passed"])
    res = {"round": 1, "n_checks": len(CHECKS), "n_failed": n_fail,
           "passed": n_fail == 0, "checks": CHECKS}
    (OUT / "v13_2_round1_results.json").write_text(json.dumps(res, indent=1) + "\n")
    print(f"round1: {len(CHECKS)} checks, {n_fail} failed")
    for c in CHECKS:
        if not c["passed"]:
            print("FAIL", c["check"], c["detail"])
    return n_fail


if __name__ == "__main__":
    raise SystemExit(1 if main() else 0)