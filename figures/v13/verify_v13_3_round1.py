#!/usr/bin/env python3
"""V13.3 figures — verification round 1: point-by-point vs frozen JSONs.

Every datum in v13_3_plot_data.json is re-derived from the frozen source
JSONs (independent of the build script's code path) and compared:
  - fig1 b/c/d: partition + forest + counts data must equal the v13.2 dump
    (numbers unchanged by v13.3) AND re-derive from the frozen v3.1/v3.2/eTIS
    JSONs; the NEW dual-headline record (12/12 vs RandomN, 7/12 material)
    and strong-baseline pointer re-derived from frozen rows + gate-increment
    aggregates;
  - fig5 a: all 12 deployed surfaces, both forest series (gated−always-
    fallback, gated−oracle) plus the gated−always-proxy contrast: delta /
    CI / p exact-equal to the frozen gate-increment per_surface.json;
    class / coincidence / oracle-match re-derived from frozen flags and arm
    identities; value-label strings re-formatted; GB1 30.77 pp cost and
    eTIS −559.678 callouts re-derived from frozen arm rel% / means;
  - manifest integrity (incl. byte-identity of the 2 new gate-increment
    source copies with their staging originals) and Figure2/3/4 byte
    baseline guards (v13.3 must not write them).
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
    "gate_increment_per_surface.json":
        ROOT / ".pool_staging/gate_increment_staging/results/per_surface.json",
    "gate_increment_summary.json":
        ROOT / ".pool_staging/gate_increment_staging/results/summary.json",
    "rgs_v3_2_abstain_summary.json":
        ROOT / ".pool_staging/rgs_v3_2_abstain_staging/results/summary.json",
    "rgs_v3_2_abstain_dev_stats.json":
        ROOT / ".pool_staging/rgs_v3_2_abstain_staging/results/dev_stats.json",
    "hek_n50_v4_summary.json":
        ROOT / "deliverables/reports/docs/HEK_N50_V4_20261201_evidence/summary.json",
    "rbm20_splice_35m_summary.json":
        ROOT / ".pool_staging/rbm20_splice_35m_staging/round3_data/splice_35m_summary.json",
}


def cls_of(con):
    if con["delta"] == 0.0 and con["ci95"] == [0.0, 0.0] and con["p"] == 1.0:
        return "coincident"
    if con["sig_improve_a_over_b"]:
        return "better"
    if con["sig_worse_a_vs_b"]:
        return "worse"
    return "ns"


def main():
    OUT.mkdir(exist_ok=True)
    plot = json.loads((HERE / "v13_3_plot_data.json").read_text())
    v132plot = json.loads((HERE / "v13_2_plot_data.json").read_text())
    man = json.loads((HERE / "source_manifest_v13_3.json").read_text())
    base = json.loads((OUT / "v13_3_baseline_figure234.json").read_text())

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

    # ---- Figure2/3/4 untouched (pre-build baseline)
    for n, e in base["files"].items():
        b = (HERE / n).read_bytes()
        check(f"r1.untouched.{n}",
              hashlib.sha256(b).hexdigest() == e["sha256"]
              and len(b) == e["bytes"])

    GI = load("gate_increment_per_surface.json")
    GIS = load("gate_increment_summary.json")
    AB = load("rgs_v3_2_abstain_summary.json")
    ET = load("etis_summary.json")
    H4 = load("hek_n50_v4_summary.json")
    V31 = load("rgs_v3_1_summary.json")
    CAOI = load("independent_cao_pc3_summary.json")
    ROWS = {r["surface"]: r for r in AB["rows"]}
    CAND = [r for r in AB["rows"] if r["role"] == "candidate"]
    DEP = [r for r in CAND if r["decision"] == "deploy"]
    DEP_GI = sorted((s for s in GI if GI[s]["deployed"]),
                    key=lambda s: GI[s]["arms"]["gated"]["relative_regret_reduction_pct"],
                    reverse=True)

    # ---- fig1 b/c/d data unchanged vs v13.2 dump
    for panel in ("b", "c", "d"):
        new, old = plot["fig1"][panel], v132plot["fig1"][panel]
        keys_new = {k for k in new if not k.startswith("_")}
        keys_old = {k for k in old if not k.startswith("_")}
        check(f"r1.fig1{panel}.keys_equal_v132", keys_new == keys_old)
        for k in sorted(keys_new):
            check(f"r1.fig1{panel}.value_equal_v132.{k}",
                  new[k] == old[k], k)
        for k in ("_order", "_abstain_marks", "_legacy_marks"):
            if k in old:
                check(f"r1.fig1{panel}.{k}_equal_v132", new.get(k) == old[k])
    check("r1.fig1d._summary_equal_v132",
          plot["fig1"]["d"]["_summary"] == v132plot["fig1"]["d"]["_summary"])

    # ---- fig1 d: re-derive every partition row from frozen arm means
    fd = plot["fig1"]["d"]
    n_mat = 0
    mat = []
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
        check(f"r1.fig1d.{s}.rel", close(got["rel_pct"], rel)
              and close(rel, r["test_rel_pct"]))
        ci = rel_ci(r["test_ci95"], R)
        check(f"r1.fig1d.{s}.ci", close(got["ci_pct"][0], ci[0])
              and close(got["ci_pct"][1], ci[1]))
        check(f"r1.fig1d.{s}.delta_p", got["delta"] == r["test_delta"]
              and got["p"] == r["test_p"]
              and got["significant"] == r["test_significant"]
              and got["decision"] == r["decision"])
        if r["decision"] == "deploy" and r["test_rel_pct"] >= 10.0:
            n_mat += 1
            mat.append(s)
    dh = fd["_dual_headline"]["value"]
    check("r1.fig1d.dual.n_sig", dh["n_significant_vs_randomn"]
          == sum(r["test_significant"] for r in DEP) == 12)
    check("r1.fig1d.dual.n_material", dh["n_material"] == n_mat == 7)
    check("r1.fig1d.dual.material_set", dh["material_surfaces"] == sorted(mat))
    check("r1.fig1d.dual.title",
          dh["title"] == "12/12 significant vs RandomN · 7/12 material ≥10%")
    check("r1.fig1d.dual.anchor_traceable",
          "17.7%" in CAOI["primary"]["pre_registered_success_rule"]
          and "internal" in dh["material_anchor"])
    sbp = fd["_strong_baseline_pointer"]["value"]
    check("r1.fig1d.pointer.counts",
          sbp["oracle_match"] == "10/12"
          and sbp["sig_better_always_fallback"] == "5/12"
          and sbp["sig_better_always_proxy"] == "1/12 (eTIS)"
          and sbp["sig_worse_always_proxy"] == "1/12 (GB1)"
          and sbp["both_blind_sig"] == 0)
    check("r1.fig1d.pointer.gb1_cost", close(sbp["gb1_cost_pp"], 30.765580514710017, 1e-9))

    # ---- fig5 a: every plotted datum vs frozen gate-increment JSON
    fa = plot["fig5"]["a"]
    check("r1.fig5.order", fa["_order"] == DEP_GI)
    check("r1.fig5.n12", len(DEP_GI) == 12
          == len([k for k in fa if not k.startswith("_")]))
    counts = {"fb_better": [], "fb_worse": [], "px_better": [], "px_worse": [],
              "oracle_match": [], "oracle_gap_sig": []}
    ns4 = []
    for s in DEP_GI:
        d = GI[s]
        got = fa[s]["value"]
        cf = d["contrasts"]["gated_minus_always_fallback"]
        co = d["contrasts"]["gated_minus_oracle"]
        cp = d["contrasts"]["gated_minus_always_proxy"]
        for key, con in (("fb", cf), ("oracle", co), ("proxy", cp)):
            g = got[key]
            check(f"r1.fig5.{s}.{key}.delta", g["delta"] == con["delta"])
            check(f"r1.fig5.{s}.{key}.ci", g["ci95"] == con["ci95"])
            check(f"r1.fig5.{s}.{key}.p", g["p"] == con["p"])
            check(f"r1.fig5.{s}.{key}.class", g["class"] == cls_of(con))
        check(f"r1.fig5.{s}.arms", got["gated_arm"] == d["gated_arm"]
              and got["oracle_arm"] == d["oracle_arm"])
        check(f"r1.fig5.{s}.gated_rel",
              got["gated_rel_pct"] == d["arms"]["gated"]["relative_regret_reduction_pct"]
              and close(got["gated_rel_pct"], ROWS[s]["test_rel_pct"]))
        fb_coin = d["gated_arm"] == d["arms"]["always_fallback"]["arm"]
        match = d["gated_arm"] == d["oracle_arm"]
        check(f"r1.fig5.{s}.coincident", got["fb_coincident"] == fb_coin)
        check(f"r1.fig5.{s}.match", got["oracle_match"] == match)
        lab_a = "=0" if fb_coin else (
            f"{cf['delta']:+.3f}" + ("*" if cls_of(cf) in ("better", "worse")
                                     else f" (p={cf['p']:.3f})"))
        lab_b = None if match else (
            f"{co['delta']:+.3f}" + ("*" if cls_of(co) in ("better", "worse")
                                     else f" (p={co['p']:.3f})"))
        check(f"r1.fig5.{s}.labels", got["label_a"] == lab_a
              and got["label_b"] == lab_b)
        if cls_of(cf) == "better":
            counts["fb_better"].append(s)
        if cls_of(cf) == "worse":
            counts["fb_worse"].append(s)
        if cls_of(cp) == "better":
            counts["px_better"].append(s)
        if cls_of(cp) == "worse":
            counts["px_worse"].append(s)
        if match:
            counts["oracle_match"].append(s)
        if co["sig_worse_a_vs_b"]:
            counts["oracle_gap_sig"].append(s)
        if (cls_of(cf) == "ns" and cf["delta"] < 0
                and d["contrasts"]["gated_minus_random"]["sig_improve_a_over_b"]):
            ns4.append(s)
    check("r1.fig5.ns4", sorted(ns4) == fa["_summary"]["value"]
          ["ns4_sig_vs_randomn_yet_ns_vs_fallback"]
          == ["defined_hepg2_r1", "defined_tcell_r2",
              "gck_missense_esm", "rad51d_esm"])
    sm = fa["_summary"]["value"]
    check("r1.fig5.counts.fb_better", sorted(counts["fb_better"])
          == sm["counts"]["fb_better"] and len(counts["fb_better"]) == 5)
    check("r1.fig5.counts.fb_worse", counts["fb_worse"] == []
          == sm["counts"]["fb_worse"])
    check("r1.fig5.counts.px_better", counts["px_better"] == ["etis_tie"]
          == sm["counts"]["px_better"])
    check("r1.fig5.counts.px_worse", counts["px_worse"] == ["scenario_gb1"]
          == sm["counts"]["px_worse"])
    check("r1.fig5.counts.match", len(counts["oracle_match"]) == 10
          and sorted(counts["oracle_match"]) == sm["counts"]["oracle_match"])
    check("r1.fig5.counts.gap_sig", counts["oracle_gap_sig"] == ["scenario_gb1"]
          == sm["counts"]["oracle_gap_sig"])
    check("r1.fig5.aggregates_equal_frozen", sm["aggregates"] == GIS["aggregates"])
    check("r1.fig5.predictions_equal_frozen", sm["predictions"] == GIS["predictions"])
    check("r1.fig5.protocol_sha", sm["protocol_sha256"] == GIS["protocol_sha256"]
          == "0393ae21893c942866807afa12d1f7ceb996717fb2e93c14cd21c04a075d4d57")
    check("r1.fig5.nature_nondisclosure", sm["nature"] == GIS["nature"]
          and sm["disclosures"] == GIS["disclosures"])
    check("r1.fig5.title", sm["title"] == "gate vs strong baselines")

    # ---- GB1 / eTIS callouts re-derived
    gb = fa["_gb1_callout"]["value"]
    g = GI["scenario_gb1"]
    cost = (g["arms"]["always_proxy"]["relative_regret_reduction_pct"]
            - g["arms"]["gated"]["relative_regret_reduction_pct"])
    check("r1.fig5.gb1.cost", close(gb["cost_pp"], cost)
          and f"{cost:.2f}" == "30.77")
    check("r1.fig5.gb1.contrast", gb["gated_minus_always_proxy_delta"]
          == g["contrasts"]["gated_minus_always_proxy"]["delta"]
          and gb["gated_minus_always_proxy_ci95"]
          == g["contrasts"]["gated_minus_always_proxy"]["ci95"]
          and gb["gated_minus_always_proxy_p"]
          == g["contrasts"]["gated_minus_always_proxy"]["p"]
          and gb["sig_worse"] is True)
    check("r1.fig5.gb1.rels", close(gb["proxy_rel_pct"], 34.18841181716274)
          and close(gb["gated_rel_pct"], 3.422831302452723))
    check("r1.fig5.gb1.jitter_stable", gb["jitter_1e-10_oracle_flip"] is False
          and gb["jitter_1e-12_oracle_flip"] is False)
    check("r1.fig5.gb1.text_numbers",
          all(t in gb["text"] for t in ("+1.053", "+0.460", "+1.457",
                                        "p=0.0008", "30.77 pp", "34.19%",
                                        "3.42%", "jitter-stable")))
    et = fa["_etis_callout"]["value"]
    e = GI["etis_tie"]
    check("r1.fig5.etis.contrast", et["gated_minus_always_proxy_delta"]
          == e["contrasts"]["gated_minus_always_proxy"]["delta"]
          and et["gated_minus_always_proxy_ci95"]
          == e["contrasts"]["gated_minus_always_proxy"]["ci95"]
          and et["gated_minus_always_proxy_p"]
          == e["contrasts"]["gated_minus_always_proxy"]["p"])
    check("r1.fig5.etis.proxy_ns", et["proxy_significant"] is False
          and close(et["proxy_minus_random_p"], 0.0639872025594881))
    check("r1.fig5.etis.rels", close(et["proxy_rel_pct"], -24.062474065247283)
          and close(et["gated_rel_pct"], 73.74744555572714))
    check("r1.fig5.etis.text_numbers",
          all(t in et["text"] for t in ("-559.678", "-698.056", "-296.946",
                                        "p=0.0004", "-24.06%", "p=0.064",
                                        "+73.75%")))
    foot = fa["_footnote"]["value"]["text"]
    check("r1.fig5.footnote_disclosures",
          all(t in foot for t in ("0/12", "upper bound", "NOT deployable",
                                  "non-blind", "5/10 < 6", "T-cell r2 p=0.075",
                                  "HepG2 p=0.053", "RAD51D p=0.108",
                                  "GCK missense p=0.292", "0393ae21")))

    n_fail = sum(1 for c in CHECKS if not c["passed"])
    res = {"round": 1, "n_checks": len(CHECKS), "n_failed": n_fail,
           "passed": n_fail == 0, "checks": CHECKS}
    (OUT / "v13_3_round1_results.json").write_text(json.dumps(res, indent=1) + "\n")
    print(f"round1: {len(CHECKS)} checks, {n_fail} failed")
    for c in CHECKS:
        if not c["passed"]:
            print("FAIL", c["check"], c["detail"])
    return n_fail


if __name__ == "__main__":
    raise SystemExit(1 if main() else 0)