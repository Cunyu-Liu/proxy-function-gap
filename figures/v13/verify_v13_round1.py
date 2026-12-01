#!/usr/bin/env python3
"""V13 figures — verification round 1 (independent re-derivation).

Every datum dumped by build_v13_figures.py into v13_plot_data.json is
re-derived here from the frozen source JSONs in source_data/ using a
different code path (per-surface arm means instead of summary relative
fields; gate audit instead of summary flags; significance re-applied from
CI upper bound < 0 and p < 0.05). No import of the build script.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE / "source_data"
OUT = HERE / "verification"

CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "passed": bool(ok), "detail": detail})


def close(a, b, tol=1e-8):
    if a is None or b is None:
        return a is b
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def load(name):
    return json.loads((SRC / name).read_text())


def sig_from(con):
    return con["ci95"][1] < 0 and con["p"] < 0.05


def main():
    plot = json.loads((HERE / "v13_plot_data.json").read_text())
    v31 = load("rgs_v3_1_summary.json")
    v30 = load("rgs_v3_0_summary.json")
    v1 = load("rgs_v1_1_summary.json")
    v1f = load("rgs_v1_flawed_summary.json")
    v2 = load("rgs_v2_summary.json")
    v2aud = load("rgs_v2_gate_audit.json")
    aud = load("rgs_v3_1_gate_audit.json")
    ctc2 = load("ctc_gate_v2_summary.json")
    ctce = load("ctc_v2_extended_summary.json")
    cov = load("p2b_coverage_summary.json")
    study = load("study_level_summary.json")
    gse = load("gse349290_quasiprospective_summary.json")
    cao = load("p1c_architecture_cao_summary.json")
    caoi = load("independent_cao_pc3_summary.json")
    hek2 = load("hek_n50_v2_summary.json")
    hek3 = load("hek_n50_v3_summary.json")
    hekh = load("hek_n50_v3_pool_heterogeneity.json")
    rbm = load("rbm20_splice_summary.json")
    s31 = {r["surface"]: r for r in v31["rows"]}
    s30 = {r["surface"]: r for r in v30["rows"]}
    ps = {s: load(f"rgs_v3_1_{s}.json") for s in s31}

    # ---------------- fig1b forest: re-derive from per-surface arm means
    fb = plot["fig1"]["b"]
    order = fb.pop("_order")
    rels = []
    for s in order:
        p = ps[s]
        R = p["arms"]["random"]["mean_regret"]
        arm = p["arms"]["rgs_v31"]["mean_regret"]
        rel = 100.0 * (R - arm) / R                      # independent formula
        con = p["contrasts"]["rgs_v31_minus_random"]
        ci = [-100.0 * con["ci95"][1] / R, -100.0 * con["ci95"][0] / R]
        g = aud["surfaces"][s]
        trusts = g["gate_v31_trusts"]
        deg = (g["degeneracy_primary"]["degenerate"]
               or g["degeneracy_fallback"]["degenerate"])
        other = "fallback" if trusts else "blind_proxy"
        better = arm < p["arms"][other]["mean_regret"]
        sig = sig_from(con)
        got = fb[s]["value"]
        check(f"fig1b.{s}.rel", close(rel, got["rel_pct"]), f"{rel} vs {got['rel_pct']}")
        check(f"fig1b.{s}.rel_vs_summary", close(rel, s31[s]["rgs_v31_rel_pct"]))
        check(f"fig1b.{s}.ci", close(ci[0], got["ci_pct"][0]) and close(ci[1], got["ci_pct"][1]))
        check(f"fig1b.{s}.ci_vs_summary", close(ci[0], -100 * s31[s]["rgs_v31_ci95"][1] / R)
              and close(ci[1], -100 * s31[s]["rgs_v31_ci95"][0] / R))
        check(f"fig1b.{s}.delta", close(con["delta"], got["delta"]))
        check(f"fig1b.{s}.p", close(con["p"], got["p"], 0))
        check(f"fig1b.{s}.R", close(R, got["random_regret"], 0))
        check(f"fig1b.{s}.sig", sig == got["significant"] == s31[s]["significant_benefit"])
        check(f"fig1b.{s}.trusts", trusts == got["trusts"] == s31[s]["v31_trusts"])
        check(f"fig1b.{s}.deg", deg == got["degenerate"]
              == (s31[s]["deg_primary"] or s31[s]["deg_fallback"]))
        check(f"fig1b.{s}.better", better == got["selected_better_arm"]
              == s31[s]["selected_better_arm"])
        rels.append(rel)
    check("fig1b.sorted_desc", all(rels[i] >= rels[i + 1] for i in range(len(rels) - 1)))
    check("fig1b.n16", len(order) == 16 == v31["n_surfaces"])

    # ---------------- fig1c counts
    gc = plot["fig1"]["c"]["counts"]["value"]
    v1_sig = v1_sb = 0
    for sv in v1["surfaces"].values():
        c = sv["contrasts"]["rgs_minus_random"]
        if c["significant"] and c["delta"] < 0:
            v1_sig += 1
            if sv["gate_selected_better_arm"]:
                v1_sb += 1
    v2_sig = sum(1 for r in v2["rows"] if r["rgs_significant"])
    v2_sb = sum(1 for r in v2["rows"] if r["rgs_significant"] and r["gate_selected_better_arm"])
    v30_sig = sum(1 for r in v30["rows"] if r["significant_benefit"])
    v30_sb = sum(1 for r in v30["rows"] if r["significant_benefit"] and r["selected_better_arm"])
    v31_sig = sum(1 for r in v31["rows"] if r["significant_benefit"])
    v31_sb = sum(1 for r in v31["rows"] if r["significant_benefit"] and r["selected_better_arm"])
    check("fig1c.sig", gc["significant"] == [v1_sig, v2_sig, v30_sig, v31_sig],
          str([v1_sig, v2_sig, v30_sig, v31_sig]))
    check("fig1c.sigbetter", gc["significant_and_correct"] == [v1_sb, v2_sb, v30_sb, v31_sb])
    check("fig1c.v2_cross", v2_sig == v2["all_rgs_significant_benefit_count"])
    check("fig1c.v30_cross", v30_sb == v30["S3_significant_and_better_count"])
    check("fig1c.v31_cross", v31_sb == v31["S3_significant_and_better_count"] == 9)
    check("fig1c.target", gc["s3_target"] == v31["S3_target"] == 7)
    check("fig1c.n", gc["versions_n"] == [v1["n_surfaces"], v2["n_surfaces"],
                                         v30["n_surfaces"], v31["n_surfaces"]])

    # ---------------- fig2a calibration hygiene
    ga = plot["fig2"]["a"]["calibration_hygiene"]["value"]
    check("fig2a.flawed", ga["flawed"] == v1f["gate_selected_better_arm_count"] == 3)
    check("fig2a.fixed", ga["fixed"] == v1["gate_selected_better_arm_count"] == 5)

    # ---------------- fig2b four cases
    for s in ("rad51d_esm", "scenario_gfp", "rbm20_splice_esm", "gse304851_gck"):
        got = plot["fig2"]["b"][s]["value"]
        p = ps[s]
        g = aud["surfaces"][s]
        v1_trust = g["frozen_gate_trusts"]
        frozen_arm = "blind_proxy" if v1_trust else "fallback"
        other = "fallback" if v1_trust else "blind_proxy"
        v1_rel = p["arms"]["rgs_frozen"]["relative_regret_reduction_pct"]
        v1_sig = sig_from(p["contrasts"]["rgs_frozen_minus_random"])
        v1_better = p["arms"][frozen_arm]["mean_regret"] < p["arms"][other]["mean_regret"]
        check(f"fig2b.{s}.v1_rel", close(v1_rel, got["v1"]["rel_pct"]))
        check(f"fig2b.{s}.v1_sig", v1_sig == got["v1"]["significant"])
        check(f"fig2b.{s}.v1_trust", v1_trust == got["v1"]["trusts"])
        check(f"fig2b.{s}.v1_better", v1_better == got["v1"]["better_arm"])
        check(f"fig2b.{s}.v1_artifact", got["v1"]["artifact"] == (s == "rbm20_splice_esm"))
        if s in s30:
            r = s30[s]
            check(f"fig2b.{s}.v30_rel", close(r["rgs_v3_rel_pct"], got["v30"]["rel_pct"]))
            check(f"fig2b.{s}.v30_flags", (r["significant_benefit"], r["v3_trusts"],
                                           r["selected_better_arm"])
                  == (got["v30"]["significant"], got["v30"]["trusts"], got["v30"]["better_arm"]))
        else:
            check(f"fig2b.{s}.v30_absent", got["v30"] is None)
        r = s31[s]
        check(f"fig2b.{s}.v31_rel", close(r["rgs_v31_rel_pct"], got["v31"]["rel_pct"]))
        check(f"fig2b.{s}.v31_flags", (r["significant_benefit"], r["v31_trusts"],
                                       r["selected_better_arm"])
              == (got["v31"]["significant"], got["v31"]["trusts"], got["v31"]["better_arm"]))
    pert = rbm["diagnostics"]["perturbation_table_raw_caliber"]
    gp = plot["fig2"]["b"]["rbm20_perturbation"]["value"]
    check("fig2b.rbm20_pert0", close(pert["0.0"]["relative_regret_reduction_pct"], gp["jitter_0"]))
    check("fig2b.rbm20_pert12", close(pert["1e-12"]["relative_regret_reduction_pct"], gp["jitter_1e-12"]))
    check("fig2b.rbm20_tie", close(rbm["arms"]["rgs"]["relative_regret_reduction_pct"], gp["tie_robust_rgs"]))
    check("fig2b.rbm20_p", close(rbm["contrasts"]["rgs_minus_random"]["p"], gp["p"], 0))
    gr = plot["fig2"]["b"]["rad51d_dev_recall"]["value"]
    check("fig2b.rad51d_recall", close(gr["primary"], aud["surfaces"]["rad51d_esm"]["frozen_recall_primary"], 0)
          and close(gr["fallback"], aud["surfaces"]["rad51d_esm"]["frozen_recall_fallback"], 0))
    gt = plot["fig2"]["b"]["gck_max_tie"]["value"]
    check("fig2b.gck_tie", close(gt["primary"], s31["gse304851_gck"]["max_tie_frac_primary"], 0))

    # ---------------- fig2c coverage
    gcov = plot["fig2"]["c"]["coverage"]["value"]
    for key in ("defined_tcell_r1", "defined_tcell_r2"):
        means = cov["contexts"][key]["pool_means"]
        for i, c in enumerate(gcov[key]["C"]):
            m = means[str(c)]
            check(f"fig2c.{key}.C{c}.opp", close(m["opportunity"], gcov[key]["opportunity"][i], 0))
            check(f"fig2c.{key}.C{c}.wit", close(m["within_tail"], gcov[key]["within_tail"][i], 0))
            check(f"fig2c.{key}.C{c}.reg", close(m["regret"], gcov[key]["regret"][i], 0))
            check(f"fig2c.{key}.C{c}.decomp", close(m["opportunity"] + m["within_tail"], m["regret"], 1e-9))
    gcon = plot["fig2"]["c"]["contrasts"]["value"]
    c1 = cov["contexts"]["defined_tcell_r1"]["contrasts"]
    c2 = cov["contexts"]["defined_tcell_r2"]["contrasts"]
    check("fig2c.r1_net", close(c1["regret_16_to_64"]["delta"], gcon["r1_net_delta"], 0)
          and close(c1["regret_16_to_64"]["p_two_sided_sign"], gcon["r1_net_p"], 0))
    check("fig2c.r2_net", close(c2["regret_16_to_64"]["delta"], gcon["r2_net_delta"], 0)
          and close(c2["regret_16_to_64"]["p_two_sided_sign"], gcon["r2_net_p"], 0))
    check("fig2c.r1_opp", close(c1["opportunity_16_to_64"]["delta"], gcon["r1_opp_delta"], 0)
          and close(c1["opportunity_16_to_64"]["p_two_sided_sign"], gcon["r1_opp_p"], 0))

    # ---------------- fig2d signal ablation
    gsig = plot["fig2"]["d"]["signal_ablation"]["value"]
    for s, got in gsig.items():
        sv = v1["surfaces"][s]
        check(f"fig2d.{s}", (sv["gate"]["gate_trusts"], sv["gate_spearman"]["trusts"],
                             sv["gate_spearman"]["disagrees_with_tail"])
              == (got["tail_trusts"], got["spearman_trusts"], got["disagrees"]))
    check("fig2d.v1_zero", v1["gate_signal_disagreements"] == 0
          and all(not g["disagrees"] for g in gsig.values()))
    v2_dis = sorted(s for s, sv in v2aud["surfaces"].items()
                    if sv["gate_trusts"] != sv["gate_spearman_trusts"])
    # frozen gate audit is authoritative: tail/Spearman disagree on 2 of the
    # 5 v2 surfaces (gse304851_gck, cao_pc3_upgrade); GB1 is a tail/CTC
    # disagreement, not tail/Spearman (the v2 report prose overcounts it).
    check("fig2d.v2_dis", sorted(plot["fig2"]["d"]["v2_disagreements"]["value"]) == v2_dis
          and v2_dis == ["cao_pc3_upgrade", "gse304851_gck"])

    # ---------------- fig3a external forest
    for s in ("gba1_esm", "rad51d_esm", "gck_missense_esm"):
        got = plot["fig3"]["a"][s]["value"]
        p = ps[s]
        R = p["arms"]["random"]["mean_regret"]
        rel = 100.0 * (R - p["arms"]["rgs_v31"]["mean_regret"]) / R
        con = p["contrasts"]["rgs_v31_minus_random"]
        ci = [-100.0 * con["ci95"][1] / R, -100.0 * con["ci95"][0] / R]
        check(f"fig3a.{s}.rel", close(rel, got["rel_pct"]))
        check(f"fig3a.{s}.ci", close(ci[0], got["ci_pct"][0]) and close(ci[1], got["ci_pct"][1]))
        check(f"fig3a.{s}.p", close(con["p"], got["p"], 0))
        check(f"fig3a.{s}.fb", close(p["arms"]["fallback"]["relative_regret_reduction_pct"],
                                     got["fallback_rel_pct"], 0))
        check(f"fig3a.{s}.sig", sig_from(con) and s31[s]["selected_better_arm"])

    # ---------------- fig3b GSE349290
    gg = plot["fig3"]["b"]["gse349290"]["value"]
    check("fig3b.recalls", close(gse["gate"]["proxy_tail_recall"], gg["proxy_recall"], 0)
          and close(gse["gate"]["ridge_tail_recall"], gg["ridge_recall"], 0))
    check("fig3b.reject", gse["gate"]["gate_trusts"] is False and gg["gate_trusts"] is False)
    check("fig3b.rels", close(gse["arms"]["blind_frozen_bon"]["relative_regret_reduction_pct"], gg["blind_rel_pct"], 0)
          and close(gse["arms"]["rgs"]["relative_regret_reduction_pct"], gg["rgs_rel_pct"], 0))
    check("fig3b.ps", close(gse["contrasts"]["blind_frozen_minus_random"]["p_two_sided_sign"], gg["blind_p"], 0)
          and close(gse["contrasts"]["rgs_minus_random"]["p_two_sided_sign"], gg["rgs_p"], 0))

    # ---------------- fig3c Cao ladder
    gl = plot["fig3"]["c"]["cao_ladder"]["value"]
    check("fig3c.frozen", close(caoi["primary"]["relative_regret_reduction_pct"], gl["frozen_rel_pct"], 0)
          and close(caoi["primary"]["p_two_sided_sign"], gl["frozen_p"], 0))
    check("fig3c.mse", close(cao["arms"]["transformer_mse"]["relative_regret_reduction_pct"], gl["mse_rel_pct"], 0))
    check("fig3c.edl", close(cao["arms"]["transformer_edl"]["relative_regret_reduction_pct"], gl["edl_rel_pct"], 0)
          and close(cao["contrasts"]["transformer_edl_minus_random"]["p_two_sided_sign"], gl["edl_p"], 0)
          and cao["contrasts"]["transformer_edl_minus_random"]["significant"] == gl["edl_significant"])
    check("fig3c.below10", gl["frozen_rel_pct"] < 10 and gl["mse_rel_pct"] < 10 and gl["edl_rel_pct"] < 10)

    # ---------------- fig3d HEK volume
    gh = plot["fig3"]["d"]["hek_volume"]["value"]
    pb2, pb3 = hek2["primary_cluster_bootstrap"], hek3["primary_cluster_bootstrap"]
    check("fig3d.sizes", gh["sizes"] == [1024, 65536])
    check("fig3d.R", close(pb2["arms"]["random"]["mean_regret"], gh["R2"], 0)
          and close(pb3["arms"]["random"]["mean_regret"], gh["R3"], 0))
    check("fig3d.gated", [pb2["arms"]["rgs_v2"]["relative_regret_reduction_pct"],
                          pb3["arms"]["rgs_v3"]["relative_regret_reduction_pct"]] == gh["gated_rel"])
    check("fig3d.cnn", [pb2["arms"]["cnn_trainonly"]["relative_regret_reduction_pct"],
                        pb3["arms"]["cnn_trainonly"]["relative_regret_reduction_pct"]] == gh["cnn_rel"])
    check("fig3d.gated_ci", [pb2["contrasts"]["rgs_v2_minus_random"]["ci95"],
                             pb3["contrasts"]["rgs_v3_minus_random"]["ci95"]] == gh["gated_delta_ci"])
    check("fig3d.cnn_ci", [pb2["contrasts"]["cnn_trainonly_minus_random"]["ci95"],
                           pb3["contrasts"]["cnn_trainonly_minus_random"]["ci95"]] == gh["cnn_delta_ci"])
    check("fig3d.p", [pb2["contrasts"]["rgs_v2_minus_random"]["p"],
                      pb3["contrasts"]["rgs_v3_minus_random"]["p"]] == gh["gated_p"]
          and [pb2["contrasts"]["cnn_trainonly_minus_random"]["p"],
               pb3["contrasts"]["cnn_trainonly_minus_random"]["p"]] == gh["cnn_p"])
    check("fig3d.sig", [pb2["contrasts"]["cnn_trainonly_minus_random"]["significant"],
                        pb3["contrasts"]["cnn_trainonly_minus_random"]["significant"]] == gh["cnn_significant"])
    w2 = pb2["contrasts"]["rgs_v2_minus_random"]["ci95"][1] - pb2["contrasts"]["rgs_v2_minus_random"]["ci95"][0]
    w3 = pb3["contrasts"]["rgs_v3_minus_random"]["ci95"][1] - pb3["contrasts"]["rgs_v3_minus_random"]["ci95"][0]
    check("fig3d.width_ratio", close(w2 / w3, gh["ci_width_ratio"]))
    check("fig3d.pool_range", hekh["between_pool_rel_reduction_range_pct"]["cnn_trainonly"] == gh["pool_range_cnn"])
    check("fig3d.pools_positive", all(v["arms"]["cnn_trainonly"]["rel_reduction_pct"] > 0
                                      for v in hekh["pools"].values()))
    check("fig3d.v3_gated_is_cnn", pb3["arms"]["rgs_v3"]["mean_regret"] == pb3["arms"]["cnn_trainonly"]["mean_regret"])

    # ---------------- fig4a certificates
    pts = plot["fig4"]["a"]["certificates"]["value"]
    check("fig4a.n18", len(pts) == 18 == 7 + ctce["n_surfaces"])
    by = {p["surface"]: p for p in pts}
    for r in ctc2["rows"]:
        p = by[r["surface"]]
        check(f"fig4a.{r['surface']}.t", (p["tp"], p["tf"]) == (r["t_primary"], r["t_fallback"]))
        check(f"fig4a.{r['surface']}.trust", p["trusts"] == r["ctc_trusts"] == (r["t_primary"] <= r["t_fallback"]))
        check(f"fig4a.{r['surface']}.better", p["better"] == r["selected_better_arm"])
        check(f"fig4a.{r['surface']}.deg", p["deg"] == (s31[r["surface"]]["deg_primary"] or s31[r["surface"]]["deg_fallback"]))
    for r in ctce["rows"]:
        p = by[r["surface"]]
        check(f"fig4a.{r['surface']}.t", (p["tp"], p["tf"]) == (r["t_primary"], r["t_fallback"]))
        check(f"fig4a.{r['surface']}.trust", p["trusts"] == r["ctc_v2_trusts"] == (r["t_primary"] <= r["t_fallback"]))
        sel = "primary" if r["ctc_v2_trusts"] else "fallback"
        check(f"fig4a.{r['surface']}.better", p["better"] == r["selected_better_arm_mechanical"]
              == (sel == r["mechanical_better_arm"]))
        dp = r["degeneracy"]["primary"]["dev"]["class"]
        df = r["degeneracy"]["fallback"]["dev"]["class"]
        check(f"fig4a.{r['surface']}.deg", p["deg"] == (dp in ("degenerate", "layered") or df in ("degenerate", "layered")))

    # ---------------- fig4b counts
    gb = plot["fig4"]["b"]["counts"]["value"]
    rgs12 = v1["gate_selected_better_arm_count"] + v2["v2_gate_selected_better_arm_count"]
    check("fig4b.rgs12", gb["rgs12"] == rgs12 == v2["all_gate_selected_better_arm_count"] == 8)
    c1v2five = 0
    for r in ctce["rows"]:
        if r["family"] != "v2_multisurface":
            continue
        trust_v1 = r["t_primary_v1_recomputed"] <= r["t_fallback_v1_recomputed"]
        sel = "primary" if trust_v1 else "fallback"
        c1v2five += int(sel == r["mechanical_better_arm"])
    check("fig4b.ctcv1", gb["ctcv1_12"] == ctc2["v1_selected_better_arm_count"] + c1v2five == 10)
    c2v2five = sum(int(r["selected_better_arm_mechanical"]) for r in ctce["rows"]
                   if r["family"] == "v2_multisurface")
    check("fig4b.ctcv2", gb["ctcv2_12"] == ctc2["selected_better_arm_count"] + c2v2five == 10)
    esm = [r for r in ctce["rows"] if r["family"] != "v2_multisurface"]
    check("fig4b.esm", gb["esm_trust_esm"] == sum(int(r["ctc_v2_trusts"]) for r in esm) == 6
          and gb["esm_sound"] == sum(int(r["decision_quality_class"] == "structurally_sound") for r in esm) == 6)
    check("fig4b.p5", gb["p5_observed"] == ctce["predictions"]["P5_mc_immunity"]["observed"]
          and ctce["predictions"]["P5_mc_immunity"]["confirmed"] is False)
    check("fig4b.v31", gb["v31_sig"] == v31_sig and gb["v31_sigbetter"] == v31_sb)

    # ---------------- fig4c study association
    gs = plot["fig4"]["c"]["study_association"]["value"]
    check("fig4c.rows", gs["rows"] == study["study_rows"])
    check("fig4c.rho", close(gs["rho_tail"], study["rho_tail"], 0) and close(gs["p_tail"], study["p_tail"], 0))
    check("fig4c.n", gs["n_studies"] == study["n_studies"] == 10)
    xs = [r["tail_recall_decile"] for r in study["study_rows"]]
    ys = [r["relative_regret_reduction_pct"] for r in study["study_rows"]]
    n = len(xs)
    mx = math.fsum(xs) / n
    my = math.fsum(ys) / n
    slope = math.fsum((x - mx) * (y - my) for x, y in zip(xs, ys)) / math.fsum((x - mx) ** 2 for x in xs)
    intercept = my - slope * mx
    check("fig4c.ols", close(slope, gs["ols_coef"][0], 1e-7) and close(intercept, gs["ols_coef"][1], 1e-7))

    # ---------------- fig4d semantics
    gd = plot["fig4"]["d"]["semantics"]["value"]
    check("fig4d.alpha", gd["alpha_total"] == ctc2["alpha_total"] == 0.1
          and gd["alpha_per_arm"] == ctc2["alpha_per_arm"] == 0.05)
    check("fig4d.bound", close(gd["coverage_selected"], 1 - ctc2["alpha_total"])
          and close(gd["loss_bound_coeff"], ctc2["alpha_total"]))

    OUT.mkdir(exist_ok=True)
    n_fail = sum(1 for c in CHECKS if not c["passed"])
    res = {"round": 1, "n_checks": len(CHECKS), "n_failed": n_fail,
           "passed": n_fail == 0, "checks": CHECKS}
    (OUT / "round1_results.json").write_text(json.dumps(res, indent=1) + "\n")
    print(f"round1: {len(CHECKS)} checks, {n_fail} failed")
    for c in CHECKS:
        if not c["passed"]:
            print("FAIL", c["check"], c["detail"])
    return n_fail


if __name__ == "__main__":
    raise SystemExit(1 if main() else 0)
