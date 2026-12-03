#!/usr/bin/env python3
"""V14 verification round 1: point-by-point re-derivation against frozen JSONs.

Independent of build_v14_figures.py (does not import it): every recorded
value in v14_plot_data.json is re-derived from the frozen sources and
compared. Also checks headline counts, source hashes, and byte-identity of
the v13 source_data copies against their .pool_staging origins.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "v13" / "source_data"
ROOT = HERE.parents[2]
STAGING = ROOT / ".pool_staging"

PLOT = json.loads((HERE / "v14_plot_data.json").read_text())
FAIL = []
N_CHECK = 0


def load(name):
    return json.loads((SRC / name).read_text())


def check(tag, got, exp, tol=1e-9):
    global N_CHECK
    N_CHECK += 1
    ok = False
    if isinstance(exp, (int, float)) and isinstance(got, (int, float)):
        ok = abs(got - exp) <= tol
    elif isinstance(exp, list) and isinstance(got, list):
        ok = len(got) == len(exp) and all(
            abs(a - b) <= tol if isinstance(a, (int, float))
            and isinstance(b, (int, float)) else a == b
            for a, b in zip(got, exp))
    else:
        ok = got == exp
    if not ok:
        FAIL.append(f"{tag}: got {got!r} expected {exp!r}")


def rel_ci(ci, R):
    lo, hi = ci
    return [-100.0 * hi / R, -100.0 * lo / R]


V31 = load("rgs_v3_1_summary.json")
V30 = load("rgs_v3_0_summary.json")
V1 = load("rgs_v1_1_summary.json")
V1F = load("rgs_v1_flawed_summary.json")
V2 = load("rgs_v2_summary.json")
V2AUD = load("rgs_v2_gate_audit.json")
AUD31 = load("rgs_v3_1_gate_audit.json")
CTC2 = load("ctc_gate_v2_summary.json")
CTCE = load("ctc_v2_extended_summary.json")
COV = load("p2b_coverage_summary.json")
STUDY = load("study_level_summary.json")
GSE = load("gse349290_quasiprospective_summary.json")
CAO = load("p1c_architecture_cao_summary.json")
CAOI = load("independent_cao_pc3_summary.json")
HEK2 = load("hek_n50_v2_summary.json")
HEK3 = load("hek_n50_v3_summary.json")
HEKH = load("hek_n50_v3_pool_heterogeneity.json")
RBM = load("rbm20_splice_summary.json")
AB = load("rgs_v3_2_abstain_summary.json")
HEK4 = load("hek_n50_v4_summary.json")
R35 = load("rbm20_splice_35m_summary.json")
ETIS = load("etis_summary.json")
ETIS_GATE = load("etis_gate_audit.json")
ETIS_CTC = load("etis_ctc_audit.json")
ETIS_SUB6 = load("etis_secondary_sub6.json")
SCALE = load("esm_scale_summary.json")
SCALE_PS = {r["surface"]: load(f"esm_scale_{r['surface']}.json")
            for r in SCALE["rows"]}
GI = load("gate_increment_per_surface.json")
GIS = load("gate_increment_summary.json")
PROSP = json.loads((STAGING / "prospective_firsteval_staging/results/"
                    "summary.json").read_text())
GB1REP = json.loads((STAGING / "gb1_repeated_split_staging/results/"
                    "summary.json").read_text())
SURF31 = {r["surface"]: r for r in V31["rows"]}
SURF30 = {r["surface"]: r for r in V30["rows"]}
PS31 = {s: load(f"rgs_v3_1_{s}.json") for s in SURF31}
ROWS = {r["surface"]: r for r in AB["rows"]}
CAND = [r for r in AB["rows"] if r["role"] == "candidate"]
DEPLOYED = [r for r in CAND if r["decision"] == "deploy"]
ABSTAINED = [r for r in CAND if r["decision"] == "abstain"]
COST = {c["surface"] for c in AB["abstained_significant_costs"]}

# ---------------------------------------------------------------- headline
check("headline n_deployed", len(DEPLOYED), 12)
check("headline n_abstained", len(ABSTAINED), 4)
check("headline all deployed sig",
      sum(r["test_significant"] for r in DEPLOYED), 12)
check("headline material 7/12",
      sum(r["test_rel_pct"] >= 10.0 for r in DEPLOYED), 7)
check("headline oracle match",
      sum(GI[s]["gated_arm"] == GI[s]["oracle_arm"]
          for s in GI if GI[s]["deployed"]), 10)
check("headline fb better", GIS["aggregates"]["n_deployed_gated_sig_better_always_fallback"], 5)
gb1 = GI["scenario_gb1"]
cost_pp = (gb1["arms"]["always_proxy"]["relative_regret_reduction_pct"]
           - gb1["arms"]["gated"]["relative_regret_reduction_pct"])
check("headline GB1 cost pp", round(cost_pp, 2), 30.77, tol=0.005)
check("headline eTIS proxy", round(ETIS["arms"]["blind_frozen_bon"]["relative_regret_reduction_pct"], 2), -24.06, tol=0.005)
check("headline eTIS gated", round(ETIS["arms"]["rgs"]["relative_regret_reduction_pct"], 2), 73.75, tol=0.005)
check("headline prospective", round(PROSP["arms"]["gated"]["relative_regret_reduction_pct"], 2), 16.88, tol=0.005)
check("headline external gba1", round(SURF31["gba1_esm"]["rgs_v31_rel_pct"], 2), 29.78, tol=0.005)
check("headline external rad51d", round(SURF31["rad51d_esm"]["rgs_v31_rel_pct"], 2), 24.67, tol=0.005)
check("headline external gck", round(SURF31["gck_missense_esm"]["rgs_v31_rel_pct"], 2), 9.79, tol=0.005)

# ---------------------------------------------------------------- fig1 b
for s, rec in PLOT["fig1"]["b"].items():
    if s.startswith("_"):
        continue
    e = rec["value"]
    if s == "etis":
        R = ETIS["arms"]["random_n"]["mean_regret"]
        con = ETIS["contrasts"]["rgs_minus_random"]
        check("fig1b etis rel", e["rel_pct"], ETIS["arms"]["rgs"]["relative_regret_reduction_pct"])
        check("fig1b etis ci", e["ci_pct"], rel_ci(con["ci95"], R))
        check("fig1b etis p", e["p"], con["p_two_sided_sign"])
        check("fig1b etis sig", e["significant"], con["significant"])
        check("fig1b etis trusts", e["trusts"], ETIS_GATE["gate_trusts_primary"])
        check("fig1b etis better", e["selected_better_arm"], ETIS["selected_better_arm_mechanical"])
    else:
        r = SURF31[s]
        R = PS31[s]["arms"]["random"]["mean_regret"]
        check(f"fig1b {s} rel", e["rel_pct"], r["rgs_v31_rel_pct"])
        check(f"fig1b {s} ci", e["ci_pct"], rel_ci(r["rgs_v31_ci95"], R))
        check(f"fig1b {s} delta", e["delta"], r["rgs_v31_delta"])
        check(f"fig1b {s} p", e["p"], r["rgs_v31_p"])
        check(f"fig1b {s} sig", e["significant"], r["significant_benefit"])
        check(f"fig1b {s} trusts", e["trusts"], r["v31_trusts"])
        check(f"fig1b {s} deg", e["degenerate"], r["deg_primary"] or r["deg_fallback"])
        check(f"fig1b {s} better", e["selected_better_arm"], r["selected_better_arm"])
check("fig1b order len", len(PLOT["fig1"]["b"]["_order"]), 17)
check("fig1b abstain marks", PLOT["fig1"]["b"]["_abstain_marks"],
      sorted({"gse304851_gck", "gse349290", "n50_hek293t_r1", "rbm20_splice_esm"}))

# ---------------------------------------------------------------- fig1 c
c = PLOT["fig1"]["c"]["counts"]["value"]
v1_sig = sum(1 for v in V1["surfaces"].values()
             if v["contrasts"]["rgs_minus_random"]["significant"]
             and v["contrasts"]["rgs_minus_random"]["delta"] < 0)
v1_cor = V1["gate_selected_better_arm_count"]
v1_sb = sum(1 for v in V1["surfaces"].values()
            if v["contrasts"]["rgs_minus_random"]["significant"]
            and v["contrasts"]["rgs_minus_random"]["delta"] < 0
            and v["gate_selected_better_arm"])
v2_sig = V2["all_rgs_significant_benefit_count"]
v2_cor = v1_cor + V2["v2_gate_selected_better_arm_count"]
v2_sb = sum(1 for r in V2["rows"] if r["rgs_significant"] and r["gate_selected_better_arm"])
v30_sig = sum(r["significant_benefit"] for r in V30["rows"])
v30_cor = sum(r["selected_better_arm"] for r in V30["rows"])
v30_sb = V30["S3_significant_and_better_count"]
e = ETIS
etis_sig = ETIS["contrasts"]["rgs_minus_random"]["significant"]
etis_better = ETIS["selected_better_arm_mechanical"]
v31_sig = sum(r["significant_benefit"] for r in V31["rows"]) + int(etis_sig)
v31_cor = sum(r["selected_better_arm"] for r in V31["rows"]) + int(etis_better)
v31_sb = V31["S3_significant_and_better_count"] + int(etis_sig and etis_better)
check("fig1c sigs", c["significant"], [v1_sig, v2_sig, v30_sig, v31_sig])
check("fig1c cors", c["correct_arm"], [v1_cor, v2_cor, v30_cor, v31_cor])
check("fig1c sb", c["significant_and_correct"], [v1_sb, v2_sb, v30_sb, v31_sb])
check("fig1c s3 target", c["s3_target"], V31["S3_target"])
check("fig1c deployed", c["v32_deployed"], AB["n_deployed"])
check("fig1c abstained", c["v32_abstained"], AB["n_abstained"])

# ---------------------------------------------------------------- fig1 d
d = PLOT["fig1"]["d"]["alluvial"]["value"]
check("fig1d candidates", d["n_candidates"], AB["n_candidates"])
check("fig1d deploy", d["n_deployed"], len(DEPLOYED))
check("fig1d abstain", d["n_abstained"], len(ABSTAINED))
check("fig1d material", d["n_material"], sum(r["test_rel_pct"] >= 10 for r in DEPLOYED))
check("fig1d sub-material", d["n_sig_below_material"],
      sum(r["test_rel_pct"] < 10 for r in DEPLOYED))
check("fig1d null", d["n_intrinsic_null"],
      sum(1 for r in ABSTAINED if r["surface"] not in COST))
check("fig1d cost", d["n_forgone_cost"], len(COST))
flow_sum = {}
for f in d["flows"]:
    flow_sum[f["from_stage"]] = flow_sum.get(f["from_stage"], 0) + f["n"]
check("fig1d flow conservation s0", flow_sum[0], 16)
check("fig1d flow conservation s1", flow_sum[1], 16)

# ---------------------------------------------------------------- fig1 e
for s, rec in PLOT["fig1"]["e"].items():
    if s.startswith("_"):
        continue
    e = rec["value"]
    r = ROWS[s]
    if s == "etis_tie":
        R = ETIS["arms"]["random_n"]["mean_regret"]
    elif s == "hek_n50_v4":
        R = HEK4["primary_cluster_bootstrap"]["arms"]["random"]["mean_regret"]
    else:
        R = PS31[s]["arms"]["random"]["mean_regret"]
    check(f"fig1e {s} rel", e["rel_pct"], r["test_rel_pct"])
    check(f"fig1e {s} ci", e["ci_pct"], rel_ci(r["test_ci95"], R))
    check(f"fig1e {s} p", e["p"], r["test_p"])
    check(f"fig1e {s} decision", e["decision"], r["decision"])
    check(f"fig1e {s} sig", e["significant"], r["test_significant"])
    check(f"fig1e {s} arm", e["selected_arm"], r["frozen_selected_arm"])
    check(f"fig1e {s} cost", e["cost"], s in COST)
summ = PLOT["fig1"]["e"]["_summary"]["value"]
for k in ["n_candidates", "n_deployed", "n_abstained", "goal_met",
          "all_deployed_significant", "protocol_sha256", "nature"]:
    check(f"fig1e summary {k}", summ[k], AB[k])
dh = PLOT["fig1"]["e"]["_dual_headline"]["value"]
check("fig1e headline n_mat", dh["n_material"], 7)
check("fig1e headline threshold", dh["material_threshold_pct"], 10.0)
sbp = PLOT["fig1"]["e"]["_strong_baseline_pointer"]["value"]
check("fig1e pointer oracle", sbp["oracle_match"], "10/12")
check("fig1e pointer fb", sbp["sig_better_always_fallback"], "5/12")
check("fig1e pointer gb1 cost", sbp["gb1_cost_pp"], cost_pp)

# ---------------------------------------------------------------- fig2
a = PLOT["fig2"]["a"]["calibration_hygiene"]["value"]
check("fig2a flawed", a["flawed"], V1F["gate_selected_better_arm_count"])
check("fig2a fixed", a["fixed"], V1["gate_selected_better_arm_count"])
for s in ["rad51d_esm", "scenario_gfp", "rbm20_splice_esm", "gse304851_gck"]:
    e = PLOT["fig2"]["b"][s]["value"]
    ps = PS31[s]
    v1_trust = AUD31["surfaces"][s]["frozen_gate_trusts"]
    check(f"fig2b {s} v1 rel", e["v1"]["rel_pct"], ps["arms"]["rgs_frozen"]["relative_regret_reduction_pct"])
    check(f"fig2b {s} v1 sig", e["v1"]["significant"], ps["contrasts"]["rgs_frozen_minus_random"]["significant"])
    check(f"fig2b {s} v1 trust", e["v1"]["trusts"], v1_trust)
    fa = "blind_proxy" if v1_trust else "fallback"
    oa = "fallback" if v1_trust else "blind_proxy"
    check(f"fig2b {s} v1 better", e["v1"]["better_arm"],
          ps["arms"][fa]["mean_regret"] < ps["arms"][oa]["mean_regret"])
    if s in SURF30:
        r30 = SURF30[s]
        check(f"fig2b {s} v30 rel", e["v30"]["rel_pct"], r30["rgs_v3_rel_pct"])
        check(f"fig2b {s} v30 trust", e["v30"]["trusts"], r30["v3_trusts"])
    else:
        check(f"fig2b {s} v30 none", e["v30"], None)
    r31 = SURF31[s]
    check(f"fig2b {s} v31 rel", e["v31"]["rel_pct"], r31["rgs_v31_rel_pct"])
    check(f"fig2b {s} v31 sig", e["v31"]["significant"], r31["significant_benefit"])
    check(f"fig2b {s} v31 trust", e["v31"]["trusts"], r31["v31_trusts"])
    check(f"fig2b {s} v31 better", e["v31"]["better_arm"], r31["selected_better_arm"])
pert = PLOT["fig2"]["b"]["rbm20_perturbation"]["value"]
pt = RBM["diagnostics"]["perturbation_table_raw_caliber"]
check("fig2b rbm20 jitter0", pert["jitter_0"], pt["0.0"]["relative_regret_reduction_pct"])
check("fig2b rbm20 jitter12", pert["jitter_1e-12"], pt["1e-12"]["relative_regret_reduction_pct"])
rec = PLOT["fig2"]["b"]["rad51d_dev_recall"]["value"]
check("fig2b rad51d recall p", rec["primary"], AUD31["surfaces"]["rad51d_esm"]["frozen_recall_primary"])
check("fig2b rad51d recall f", rec["fallback"], AUD31["surfaces"]["rad51d_esm"]["frozen_recall_fallback"])
check("fig2b gck maxtie", PLOT["fig2"]["b"]["gck_max_tie"]["value"]["primary"],
      SURF31["gse304851_gck"]["max_tie_frac_primary"])
cov = PLOT["fig2"]["c"]["coverage"]["value"]
for key in ["defined_tcell_r1", "defined_tcell_r2"]:
    means = COV["contexts"][key]["pool_means"]
    for i, cc in enumerate([16, 32, 48, 64]):
        check(f"fig2c {key} C{cc} opp", cov[key]["opportunity"][i], means[str(cc)]["opportunity"])
        check(f"fig2c {key} C{cc} wit", cov[key]["within_tail"][i], means[str(cc)]["within_tail"])
        check(f"fig2c {key} C{cc} reg", cov[key]["regret"][i], means[str(cc)]["regret"])
ct = PLOT["fig2"]["c"]["contrasts"]["value"]
c1 = COV["contexts"]["defined_tcell_r1"]["contrasts"]["regret_16_to_64"]
c2 = COV["contexts"]["defined_tcell_r2"]["contrasts"]["regret_16_to_64"]
o1 = COV["contexts"]["defined_tcell_r1"]["contrasts"]["opportunity_16_to_64"]
check("fig2c r1 delta", ct["r1_net_delta"], c1["delta"])
check("fig2c r2 delta", ct["r2_net_delta"], c2["delta"])
check("fig2c r2 p", ct["r2_net_p"], c2["p_two_sided_sign"])
check("fig2c opp p", ct["r1_opp_p"], o1["p_two_sided_sign"])
sig = PLOT["fig2"]["d"]["signal_ablation"]["value"]
for s, e in sig.items():
    v = V1["surfaces"][s]
    check(f"fig2d {s} tail", e["tail_trusts"], bool(v["gate"]["gate_trusts"]))
    check(f"fig2d {s} spearman", e["spearman_trusts"], bool(v["gate_spearman"]["trusts"]))
    check(f"fig2d {s} disagrees", e["disagrees"], v["gate_spearman"]["disagrees_with_tail"])
v2_dis = [s for s, v in V2AUD["surfaces"].items()
          if v["gate_trusts"] != v["gate_spearman_trusts"]]
check("fig2d v2 disagreements", PLOT["fig2"]["d"]["v2_disagreements"]["value"], v2_dis)

# ---------------------------------------------------------------- fig3
scale_key = {"gba1_esm": "gba1", "rad51d_esm": "rad51d",
             "gck_missense_esm": "gck_missense"}
for i, s in enumerate(["gba1_esm", "rad51d_esm", "gck_missense_esm"]):
    e = PLOT["fig3"]["a"][s]["value"]
    r = SURF31[s]
    ps = PS31[s]
    R = ps["arms"]["random"]["mean_regret"]
    sr = SCALE["rows"][i]
    R35s = SCALE_PS[scale_key[s]]["arms"]["random"]["mean_regret"]
    check(f"fig3a {s} rel", e["rel_pct"], r["rgs_v31_rel_pct"])
    check(f"fig3a {s} ci", e["ci_pct"], rel_ci(r["rgs_v31_ci95"], R))
    check(f"fig3a {s} p", e["p"], r["rgs_v31_p"])
    check(f"fig3a {s} fb", e["fallback_rel_pct"], ps["arms"]["fallback"]["relative_regret_reduction_pct"])
    check(f"fig3a {s} rel35", e["rel_pct_35m"], sr["rel_pct_35m"])
    check(f"fig3a {s} ci35", e["ci_pct_35m"], rel_ci(sr["ci95_35m"], R35s))
    check(f"fig3a {s} paired_p", e["paired_p"], sr["paired_p"])
b = PLOT["fig3"]["b"]["gse349290"]["value"]
check("fig3b proxy recall", b["proxy_recall"], GSE["gate"]["proxy_tail_recall"])
check("fig3b ridge recall", b["ridge_recall"], GSE["gate"]["ridge_tail_recall"])
check("fig3b gate trusts", b["gate_trusts"], GSE["gate"]["gate_trusts"])
check("fig3b blind rel", b["blind_rel_pct"], GSE["arms"]["blind_frozen_bon"]["relative_regret_reduction_pct"])
check("fig3b rgs rel", b["rgs_rel_pct"], GSE["arms"]["rgs"]["relative_regret_reduction_pct"])
cc = PLOT["fig3"]["c"]["cao_ladder"]["value"]
check("fig3c frozen rel", cc["frozen_rel_pct"], CAOI["primary"]["relative_regret_reduction_pct"])
check("fig3c frozen p", cc["frozen_p"], CAOI["primary"]["p_two_sided_sign"])
check("fig3c mse", cc["mse_rel_pct"], CAO["arms"]["transformer_mse"]["relative_regret_reduction_pct"])
check("fig3c edl", cc["edl_rel_pct"], CAO["arms"]["transformer_edl"]["relative_regret_reduction_pct"])
check("fig3c edl p", cc["edl_p"], CAO["contrasts"]["transformer_edl_minus_random"]["p_two_sided_sign"])
dd = PLOT["fig3"]["d"]["hek_volume"]["value"]
for j, H in enumerate([HEK2, HEK3]):
    pcb = H["primary_cluster_bootstrap"]
    gk = "rgs_v2" if j == 0 else "rgs_v3"
    check(f"fig3d gated{j}", dd["gated_rel"][j], pcb["arms"][gk]["relative_regret_reduction_pct"])
    check(f"fig3d cnn{j}", dd["cnn_rel"][j], pcb["arms"]["cnn_trainonly"]["relative_regret_reduction_pct"])
    check(f"fig3d gated p{j}", dd["gated_p"][j], pcb["contrasts"][f"{gk}_minus_random"]["p"])
    check(f"fig3d cnn p{j}", dd["cnn_p"][j], pcb["contrasts"]["cnn_trainonly_minus_random"]["p"])
check("fig3d pool range", dd["pool_range_cnn"], HEKH["between_pool_rel_reduction_range_pct"]["cnn_trainonly"])
ee = PLOT["fig3"]["e"]["etis"]["value"]
R = ETIS["arms"]["random_n"]["mean_regret"]
cb = ETIS["contrasts"]["blind_frozen_minus_random"]
cr = ETIS["contrasts"]["rgs_minus_random"]
check("fig3e proxy rel", ee["proxy_rel_pct"], ETIS["arms"]["blind_frozen_bon"]["relative_regret_reduction_pct"])
check("fig3e proxy ci", ee["proxy_ci_pct"], rel_ci(cb["ci95"], R))
check("fig3e proxy p", ee["proxy_p"], cb["p_two_sided_sign"])
check("fig3e fallback rel", ee["fallback_rel_pct"], ETIS["arms"]["rgs"]["relative_regret_reduction_pct"])
check("fig3e fallback ci", ee["fallback_ci_pct"], rel_ci(cr["ci95"], R))
check("fig3e fallback p", ee["fallback_p"], cr["p_two_sided_sign"])
check("fig3e ctc tp", ee["ctc_t_cnn"], ETIS_CTC["cnn"]["t"])
check("fig3e ctc tf", ee["ctc_t_ridge"], ETIS_CTC["ridge"]["t"])
check("fig3e sub6 n", ee["sub6_shared_n"], ETIS_SUB6["shared_n"])
ff = PLOT["fig3"]["f"]["prospective_sub1"]["value"]
Rp = PROSP["arms"]["random_n"]["mean_regret"]
cp = PROSP["contrasts"]["cnn_minus_random"]
cg = PROSP["contrasts"]["gated_minus_random"]
check("fig3f surface", ff["surface"], "etis_hek_library4_sub1")
check("fig3f cnn rel", ff["cnn_rel_pct"], PROSP["arms"]["cnn"]["relative_regret_reduction_pct"])
check("fig3f cnn ci", ff["cnn_ci_pct"], rel_ci(cp["ci95"], Rp))
check("fig3f cnn p", ff["cnn_p"], cp["p_two_sided_sign"])
check("fig3f cnn sig", ff["cnn_significant"], False)
check("fig3f gated rel", ff["gated_rel_pct"], PROSP["arms"]["gated"]["relative_regret_reduction_pct"])
check("fig3f gated ci", ff["gated_ci_pct"], rel_ci(cg["ci95"], Rp))
check("fig3f gated p", ff["gated_p"], cg["p_two_sided_sign"])
check("fig3f gated sig", ff["gated_significant"], True)
check("fig3f ctc tp", ff["ctc_t_cnn"], PROSP["ctc"]["cnn"]["t"])
check("fig3f ctc tf", ff["ctc_t_ridge"], PROSP["ctc"]["ridge"]["t"])
check("fig3f trusts", ff["ctc_trusts_primary"], False)
check("fig3f decision", ff["gate_decision"], "deploy")
check("fig3f selected", ff["selected_arm"], "ridge")
check("fig3f better", ff["selected_better_arm"], PROSP["selected_better_arm_mechanical"])
check("fig3f n_test", ff["n_test"], PROSP["n_test"])
check("fig3f protocol", ff["protocol_sha256"], PROSP["protocol_sha256"])
check("fig3f disclosure", ff["prospective_disclosure"], PROSP["prospective_disclosure"])
rn = PLOT["fig3"]["e"]["rbm20_35m_note"]["value"]
for j, sp in enumerate(["split_v1", "split_v2"]):
    s = R35["splits"][sp]
    check(f"fig3 note {sp} rel", rn[f"{sp}_rel_pct"], s["arms"]["esm35"]["relative_regret_reduction_pct"])
    check(f"fig3 note {sp} p", rn[f"{sp}_p"], s["contrasts"]["esm35_minus_random"]["p"])
    check(f"fig3 note {sp} r2", rn[f"{sp}_test_r2"], R35["stability"]["test_r2_esm35"][sp])
check("fig3 note s1 met", rn["s1_met"], False)

# ---------------------------------------------------------------- fig4
pts = PLOT["fig4"]["a"]["certificates"]["value"]
check("fig4a n points", len(pts), 20)
by_s = {p["surface"]: p for p in pts}
for r in CTC2["rows"]:
    p = by_s[r["surface"]]
    check(f"fig4a {r['surface']} tp", p["tp"], r["t_primary"])
    check(f"fig4a {r['surface']} tf", p["tf"], r["t_fallback"])
    check(f"fig4a {r['surface']} trusts", p["trusts"], r["ctc_trusts"])
    check(f"fig4a {r['surface']} better", p["better"], r["selected_better_arm"])
for r in CTCE["rows"]:
    p = by_s[r["surface"]]
    check(f"fig4a {r['surface']} tp", p["tp"], r["t_primary"])
    check(f"fig4a {r['surface']} tf", p["tf"], r["t_fallback"])
    check(f"fig4a {r['surface']} trusts", p["trusts"], r["ctc_v2_trusts"])
    check(f"fig4a {r['surface']} better", p["better"], r["selected_better_arm_mechanical"])
check("fig4a etis tp", by_s["etis"]["tp"], ETIS_CTC["cnn"]["t"])
check("fig4a etis tf", by_s["etis"]["tf"], ETIS_CTC["ridge"]["t"])
check("fig4a sub1 tp", by_s["etis_hek_library4_sub1"]["tp"], PROSP["ctc"]["cnn"]["t"])
check("fig4a sub1 tf", by_s["etis_hek_library4_sub1"]["tf"], PROSP["ctc"]["ridge"]["t"])
check("fig4a sub1 better", by_s["etis_hek_library4_sub1"]["better"], True)
cb4 = PLOT["fig4"]["b"]["counts"]["value"]
rgs12 = V1["gate_selected_better_arm_count"] + V2["v2_gate_selected_better_arm_count"]
etis_better = ETIS["selected_better_arm_mechanical"]
etis_ctc_better = ETIS["mechanical_better_arm"] == ("cnn" if ETIS_CTC["trusts_primary"] else "ridge")
check("fig4b rgs13", cb4["rgs13"], rgs12 + int(etis_better))
ctcv1_v2five = 0
for r in CTCE["rows"]:
    if r["family"] != "v2_multisurface":
        continue
    trust_v1 = r["t_primary_v1_recomputed"] <= r["t_fallback_v1_recomputed"]
    sel = "primary" if trust_v1 else "fallback"
    if sel == r["mechanical_better_arm"]:
        ctcv1_v2five += 1
check("fig4b ctcv1_12", cb4["ctcv1_12"], CTC2["v1_selected_better_arm_count"] + ctcv1_v2five)
ctcv2_v2five = sum(r["selected_better_arm_mechanical"] for r in CTCE["rows"]
                   if r["family"] == "v2_multisurface")
check("fig4b ctcv2_13", cb4["ctcv2_13"],
      CTC2["selected_better_arm_count"] + ctcv2_v2five + int(etis_ctc_better))
check("fig4b dens", cb4["denominators"], [13, 12, 13])
check("fig4b p5", cb4["p5_observed"], CTCE["predictions"]["P5_mc_immunity"]["observed"])
sc = PLOT["fig4"]["c"]["study_association"]["value"]
check("fig4c rows", sc["rows"], STUDY["study_rows"])
check("fig4c rho", sc["rho_tail"], STUDY["rho_tail"])
check("fig4c p", sc["p_tail"], STUDY["p_tail"])
check("fig4c n", sc["n_studies"], STUDY["n_studies"])
xs = [r["tail_recall_decile"] for r in STUDY["study_rows"]]
ys = [r["relative_regret_reduction_pct"] for r in STUDY["study_rows"]]
coef = np.polyfit(xs, ys, 1)
check("fig4c ols", sc["ols_coef"], list(coef), tol=1e-8)
sem = PLOT["fig4"]["d"]["semantics"]["value"]
check("fig4d alpha total", sem["alpha_total"], CTC2["alpha_total"])
check("fig4d alpha arm", sem["alpha_per_arm"], CTC2["alpha_per_arm"])

# ---------------------------------------------------------------- fig5
AGG = GIS["aggregates"]
dep = sorted((s for s in GI if GI[s]["deployed"]),
             key=lambda s: GI[s]["arms"]["gated"]["relative_regret_reduction_pct"],
             reverse=True)
check("fig5 order", PLOT["fig5"]["a"]["_order"], dep)
for s in dep:
    e = PLOT["fig5"]["a"][s]["value"]
    d = GI[s]
    for key, cname in [("fb", "gated_minus_always_fallback"),
                       ("oracle", "gated_minus_oracle"),
                       ("proxy", "gated_minus_always_proxy")]:
        con = d["contrasts"][cname]
        check(f"fig5 {s} {key} delta", e[key]["delta"], con["delta"])
        check(f"fig5 {s} {key} ci", e[key]["ci95"], con["ci95"])
        check(f"fig5 {s} {key} p", e[key]["p"], con["p"])
    check(f"fig5 {s} gated rel", e["gated_rel_pct"], d["arms"]["gated"]["relative_regret_reduction_pct"])
    check(f"fig5 {s} gated arm", e["gated_arm"], d["gated_arm"])
    check(f"fig5 {s} oracle arm", e["oracle_arm"], d["oracle_arm"])
    check(f"fig5 {s} fb coincident", e["fb_coincident"],
          d["gated_arm"] == d["arms"]["always_fallback"]["arm"])
    check(f"fig5 {s} oracle match", e["oracle_match"], d["gated_arm"] == d["oracle_arm"])
sm5 = PLOT["fig5"]["a"]["_summary"]["value"]
check("fig5 aggregates", sm5["aggregates"], AGG)
check("fig5 predictions", sm5["predictions"], GIS["predictions"])
check("fig5 protocol", sm5["protocol_sha256"], GIS["protocol_sha256"])
check("fig5 ns4", sm5["ns4_sig_vs_randomn_yet_ns_vs_fallback"],
      ["defined_hepg2_r1", "defined_tcell_r2", "gck_missense_esm", "rad51d_esm"])
gc = PLOT["fig5"]["a"]["_gb1_callout"]["value"]
gcon = GI["scenario_gb1"]["contrasts"]["gated_minus_always_proxy"]
check("fig5 gb1 delta", gc["gated_minus_always_proxy_delta"], gcon["delta"])
check("fig5 gb1 ci", gc["gated_minus_always_proxy_ci95"], gcon["ci95"])
check("fig5 gb1 p", gc["gated_minus_always_proxy_p"], gcon["p"])
check("fig5 gb1 cost", gc["cost_pp"], cost_pp)
check("fig5 gb1 repeated trust", gc["repeated_n_trust_votes"], GB1REP["gb1"]["n_trust_votes"])
check("fig5 gb1 repeated positions", gc["repeated_positions_favor_fallback"],
      GB1REP["gb1_diagnosis"]["n_positions_favor_fallback_both_conditions"])
check("fig5 gb1 repeated loco", gc["repeated_loco_flip_count"],
      GB1REP["gb1_diagnosis"]["leave_one_cluster_out_flip_count"])
ec = PLOT["fig5"]["a"]["_etis_callout"]["value"]
econ = GI["etis_tie"]["contrasts"]["gated_minus_always_proxy"]
check("fig5 etis delta", ec["gated_minus_always_proxy_delta"], econ["delta"])
check("fig5 etis ci", ec["gated_minus_always_proxy_ci95"], econ["ci95"])
check("fig5 etis p", ec["gated_minus_always_proxy_p"], econ["p"])
check("fig5 etis proxy rel", ec["proxy_rel_pct"], GI["etis_tie"]["arms"]["always_proxy"]["relative_regret_reduction_pct"])

# ---------------------------------------------------------------- sources
man = json.loads((HERE / "source_manifest_v14.json").read_text())
for name, rec in man["files"].items():
    b = Path(rec["path"]).read_bytes()
    check(f"manifest hash {name}", hashlib.sha256(b).hexdigest(), rec["sha256"])
    check(f"manifest bytes {name}", len(b), rec["bytes"])
# byte-identity of staging copies used by v13 source_data
pairs = [
    ("gate_increment_per_surface.json", "gate_increment_staging/results/per_surface.json"),
    ("gate_increment_summary.json", "gate_increment_staging/results/summary.json"),
    ("rgs_v3_2_abstain_summary.json", "rgs_v3_2_abstain_staging/results/summary.json"),
    ("esm_scale_summary.json", "esm_scale_staging/results/summary.json"),
    ("etis_summary.json", "etis_staging/round3/summary.json"),
]
for name, rel in pairs:
    p = STAGING / rel
    if p.exists():
        check(f"staging identity {name}", (SRC / name).read_bytes(), p.read_bytes())
    else:
        FAIL.append(f"staging origin missing: {p}")

print(f"round1: {N_CHECK} checks, {len(FAIL)} failures")
for f in FAIL:
    print("FAIL:", f)
raise SystemExit(1 if FAIL else 0)