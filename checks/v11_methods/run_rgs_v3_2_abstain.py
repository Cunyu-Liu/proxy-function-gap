#!/usr/bin/env python3
"""RGS v3.2 abstain gate — main run (CPU only, all scores frozen read-only).

Stage 1: dev-only signal statistics + abstain/deploy decisions -> gate_audit.json
         (written BEFORE any test number is read).
Stage 2: read-only frozen test numbers for deployed surfaces (+ costs/sensitivities).
Protocol: checks/v11_methods/rgs_v3_2_abstain_frozen_protocol.json
SHA-256 258ce3154864dba94b92c701e1b439fd709a2a75b5a43f74fd817ee33e4581c2 (asserted).
"""
import json, hashlib, math, os, sys, time
import numpy as np
import pandas as pd
from scipy.stats import hypergeom, rankdata

PROTO_SHA = "258ce3154864dba94b92c701e1b439fd709a2a75b5a43f74fd817ee33e4581c2"
REPO = "/home/proxy-function-gap"
R = "/teams/HoulabData_1788502323/liucunyu/proxy_function_gap"
OUT = R + "/paper1_rgs_v3_2_abstain"
PROTO_PATH = REPO + "/checks/v11_methods/rgs_v3_2_abstain_frozen_protocol.json"
FIT_FLOOR = 0.05
DELTA_SURFACE = 0.05

def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()

def jdump(obj, path):
    with open(path, "w") as f:
        json.dump(obj, f, indent=1, ensure_ascii=False, sort_keys=True)
        f.write("\n")

# ---------------- protocol + one-shot + inputs ----------------
proto = json.load(open(PROTO_PATH))
assert sha256(PROTO_PATH) == PROTO_SHA, "protocol hash changed"
assert proto["version"] == "v3.2-abstain"
os.makedirs(OUT + "/results", exist_ok=True)
os.makedirs(OUT + "/protocol", exist_ok=True)
if os.path.exists(OUT + "/results/summary.json"):
    print("ONE-SHOT GUARD: summary.json exists; refusing re-evaluation")
    sys.exit(2)
inputs = proto["inputs_sha256"]
for p, h in inputs.items():
    assert sha256(p) == h, "input hash mismatch: " + p
print("protocol + %d input hashes verified" % len(inputs), flush=True)

# ---------------- dev-only statistics helpers ----------------
def recall_canonical(y, s):
    n = len(y); k = max(3, int(np.ceil(0.1 * n)))
    pt = set(np.argsort(-s, kind="stable")[:k].tolist())
    tt = set(np.argsort(-y, kind="stable")[:k].tolist())
    hits = len(pt & tt)
    return hits, k, hits / k

def recall_guard(y, s, ids):
    n = len(y); k = max(3, int(np.ceil(0.1 * n)))
    s9 = np.round(s, 9)
    po = sorted(range(n), key=lambda i: (-s9[i], str(ids[i]), i))[:k]
    lo = sorted(range(n), key=lambda i: (-y[i], str(ids[i]), i))[:k]
    hits = len(set(po) & set(lo))
    return hits, k, hits / k

def r2_raw(y, s):
    return float(1.0 - np.sum((y - s) ** 2) / np.sum((y - y.mean()) ** 2))

def spearman(y, s):
    ry = rankdata(y); rs = rankdata(s)
    return float(np.corrcoef(ry, rs)[0, 1])

def deg_round9(s):
    s9 = np.round(s, 9)
    _, counts = np.unique(s9, return_counts=True)
    n = len(s9)
    return {"n_dev": n, "n_unique9": int(len(counts)),
            "max_tie_group9": int(counts.max()),
            "max_tie_frac9": float(counts.max() / n),
            "degenerate": bool(counts.max() / n >= 0.5)}

def arm_stats(y, s, ids, alpha, anchor=None):
    hits, k, r = recall_canonical(y, s)
    hg, kg, rg = recall_guard(y, s, ids)
    n = len(y)
    p = float(hypergeom.sf(hits - 1, n, k, k))
    pg = float(hypergeom.sf(hg - 1, n, kg, kg))
    r2 = r2_raw(y, s)
    rho = spearman(y, s)
    feasible = math.comb(n, k) >= 1.0 / alpha
    crit = None
    for h in range(k + 1):
        if hypergeom.sf(h - 1, n, k, k) <= alpha:
            crit = h; break
    power = float(hypergeom.sf(crit - 1, n, k, 2 * k)) if (crit is not None and 2 * k <= n) else None
    if anchor is not None:
        assert abs(r - anchor) < 1e-9, ("recall anchor", r, anchor)
    sig_recall = bool(feasible and p < alpha and pg < alpha)
    sig_fit = bool(r2 >= FIT_FLOOR or rho * rho >= FIT_FLOOR)
    return {"n": n, "k": k, "hits": hits, "recall": r, "p_canonical": p,
            "hits_guard": hg, "recall_guard": rg, "p_guard": pg,
            "r2_raw": r2, "rho": rho, "rho2": rho * rho,
            "alpha_arm": alpha, "feasible": feasible, "crit_hits": crit,
            "power_at_2x_chance": power,
            "signal_recall": sig_recall, "signal_fit": sig_fit,
            "signal": bool(sig_recall or sig_fit),
            "tie_sensitive_recall": bool((p < alpha) != (pg < alpha))}

def surface_record(name, arms, degs, v31_trusts, selected, rule):
    tested = [a for a in arms if not degs[a]["degenerate"]]
    any_sig = any(arms[a]["signal"] for a in arms)
    return {"surface": name, "arms": arms, "degeneracy": degs,
            "n_arms_tested": len(tested),
            "surface_signal": bool(any_sig),
            "decision": "deploy" if any_sig else "abstain",
            "v31_trusts_primary": v31_trusts, "frozen_selected_arm": selected,
            "rule_applied": rule}

records = {}

# ---------------- 15 v3.1 two-arm surfaces (incl legacy cao_pc3) ----------------
ga = json.load(open(R + "/paper1_rgs_v3/v3_1/audit/gate_audit.json"))["surfaces"]
V31 = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden",
       "cao_pc3", "gse349290", "gse304851_gck", "scenario_gb1", "scenario_gfp",
       "scenario_aav9", "cao_pc3_upgrade", "gba1_esm", "rad51d_esm",
       "gck_missense_esm", "rbm20_splice_esm"]
for s in V31:
    fdir = R + "/paper1_rgs_v3/v3_1/results/frames/" if s in ("gck_missense_esm", "rbm20_splice_esm") \
        else R + "/paper1_rgs_v3/results/frames/"
    z = np.load(fdir + s + ".npz", allow_pickle=True)
    y = z["dev_label"]; ids = z["dev_id"]
    g = ga[s]
    arms = {}; degs = {}
    n_nondeg = sum(0 if g["degeneracy_" + a]["degenerate"] else 1 for a in ("primary", "fallback"))
    alpha = DELTA_SURFACE / n_nondeg
    for a in ("primary", "fallback"):
        sc = z["dev_" + a]
        d = deg_round9(sc)
        assert d["degenerate"] == g["degeneracy_" + a]["degenerate"], (s, a, "degeneracy")
        assert abs(d["max_tie_frac9"] - g["degeneracy_" + a]["max_tie_frac9"]) < 1e-12
        degs[a] = d
        if d["degenerate"]:
            arms[a] = {"degenerate": True, "signal": False,
                       "frozen_recall_artifact": g["frozen_recall_" + a],
                       "note": "id-order artifact; excluded before any signal test"}
        else:
            st = arm_stats(y, sc, ids, alpha, anchor=g["frozen_recall_" + a])
            st["degenerate"] = False
            arms[a] = st
    trusts = bool(g["gate_v31_trusts"])
    selected = "primary" if trusts else "fallback"
    records[s] = surface_record(s, arms, degs, trusts, selected, g["rule_applied"])
    print("dev", s, records[s]["decision"], flush=True)

# ---------------- HEK v4 (five-arm family) ----------------
sc = pd.read_csv(R + "/paper1_hek_n50_v3/results/all_scores.tsv.gz", sep="\t",
                 float_precision="round_trip")
dev = sc[sc["split"] == "dev"]
y = dev["label"].to_numpy(float); ids = dev["id"].astype(str).to_numpy()
g4 = json.load(open(R + "/paper1_hek_n50_v4/results/gate_audit.json"))
HEK_ARMS = ["blind_proxy", "onehot_ridge", "kmer_ridge", "cnn_trainonly", "ensemble_fallback"]
degs = {a: deg_round9(dev[a].to_numpy(float)) for a in HEK_ARMS}
n_nondeg = sum(0 if degs[a]["degenerate"] else 1 for a in HEK_ARMS)
alpha = DELTA_SURFACE / n_nondeg
arms = {}
for a in HEK_ARMS:
    if degs[a]["degenerate"]:
        arms[a] = {"degenerate": True, "signal": False}
    else:
        st = arm_stats(y, dev[a].to_numpy(float), ids, alpha,
                       anchor=g4["arms"][a]["dev_tail_recall"])
        st["degenerate"] = False
        arms[a] = st
assert g4["selected_arm"] == "cnn_trainonly"
records["hek_n50_v4"] = surface_record("hek_n50_v4", arms, degs, None,
                                       "cnn_trainonly", "hek_v4_frozen_regret_argmin")
print("dev hek_n50_v4", records["hek_n50_v4"]["decision"], "alpha", alpha, flush=True)

# ---------------- eTIS ----------------
ze = np.load(R + "/paper1_etis_quasiprospective_v1/results/scores_all.npz", allow_pickle=True)
m = ze["split"] == "dev"
y = ze["label"][m]; ids = ze["id"][m]
ge = json.load(open(R + "/paper1_etis_quasiprospective_v1/results/gate_audit.json"))
armap = {"primary": ("cnn", "s_cnn_raw"), "fallback": ("ridge", "s_ridge_raw")}
degs = {}; arms = {}
n_nondeg = sum(0 if ge["degeneracy"][armap[a][0]]["degenerate"] else 1 for a in armap)
alpha = DELTA_SURFACE / n_nondeg
for a, (nm, col) in armap.items():
    s = ze[col][m]
    d = deg_round9(s)
    assert d["degenerate"] == ge["degeneracy"][nm]["degenerate"]
    assert abs(d["max_tie_frac9"] - ge["degeneracy"][nm]["max_tie_frac9"]) < 1e-12
    degs[a] = d
    st = arm_stats(y, s, ids, alpha, anchor=ge["dev_tail_recall"][nm])
    st["degenerate"] = False
    arms[a] = st
trusts = bool(ge["gate_trusts_primary"])
records["etis_tie"] = surface_record("etis_tie", arms, degs, trusts,
                                     "primary" if trusts else "fallback", ge["rule"])
print("dev etis_tie", records["etis_tie"]["decision"], flush=True)

# ---------------- gate audit written BEFORE any test read ----------------
candidates = proto["surface_set"]["candidates"]
gate_audit = {"analysis_id": "paper1_rgs_v3_2_abstain", "protocol_sha256": PROTO_SHA,
              "stage": "dev_only_signal_gate_before_test",
              "recorded_before_test_evaluation": True,
              "fit_floor": FIT_FLOOR, "delta_surface": DELTA_SURFACE,
              "surfaces": records}
jdump(gate_audit, OUT + "/results/gate_audit.json")
print("gate_audit.json written (16 candidates + legacy cao_pc3)", flush=True)

# ---------------- Stage 2: read-only frozen test numbers ----------------
def pval(c):
    return c.get("p", c.get("p_two_sided_sign"))

def sig(c):
    return bool(c["ci95"][1] < 0 and pval(c) < 0.05)

test = {}
for s in V31:
    sj = json.load(open(R + "/paper1_rgs_v3/v3_1/results/" + s + ".json"))
    c = sj["contrasts"]["rgs_v31_minus_random"]
    other = "blind_proxy_minus_random" if records[s]["frozen_selected_arm"] == "primary" \
        else "fallback_minus_random"
    assert abs(sj["contrasts"][other]["delta"] - c["delta"]) < 1e-9, (s, "selected-arm anchor")
    assert sig(c) == bool(sj["significant_benefit_v31"])
    test[s] = {"rel_pct": sj["arms"]["rgs_v31"]["relative_regret_reduction_pct"],
               "delta": c["delta"], "ci95": c["ci95"], "p": pval(c), "significant": sig(c)}
h4 = json.load(open(R + "/paper1_hek_n50_v4/results/summary.json"))
pc = h4["primary_cluster_bootstrap"]
c = pc["contrasts"]["rgs_v3_minus_random"]
assert pc["arms"]["rgs_v3"]["mean_regret"] == pc["arms"]["cnn_trainonly"]["mean_regret"]
test["hek_n50_v4"] = {"rel_pct": pc["arms"]["rgs_v3"]["relative_regret_reduction_pct"],
                      "delta": c["delta"], "ci95": c["ci95"], "p": pval(c), "significant": sig(c)}
he = json.load(open(R + "/paper1_etis_quasiprospective_v1/results/summary.json"))
c = he["contrasts"]["rgs_minus_random"]
assert he["arms"]["rgs"]["mean_regret"] == he["arms"]["ridge_bon"]["mean_regret"]
test["etis_tie"] = {"rel_pct": he["arms"]["rgs"]["relative_regret_reduction_pct"],
                    "delta": c["delta"], "ci95": c["ci95"], "p": pval(c), "significant": sig(c)}

# ---------------- sensitivities ----------------
# S2: GSE349290 v2 (dev-trained arms -> frozen inner-val R^2)
ca = json.load(open(R + "/paper1_gse349290_v2/results/cnn_audit.json"))
ra = json.load(open(R + "/paper1_gse349290_v2/results/ridge_audit.json"))
gs = json.load(open(R + "/paper1_gse349290_v2/results/summary.json"))
cnn_r2 = ca["inner_configs"][ca["selected_config"]]["val_r2"]
ridge_r2 = ra["selected_val_r2"]
s2_sig = bool(cnn_r2 >= FIT_FLOOR or ridge_r2 >= FIT_FLOOR)
c = gs["contrasts"]["cnn_minus_random"]
S2 = {"surface": "gse349290_v2", "arms_dev_trained": True,
      "cnn_inner_val_r2": cnn_r2, "ridge_inner_val_r2": ridge_r2,
      "fit_floor": FIT_FLOOR, "recall_channel": "unavailable (inner-val predictions not frozen)",
      "surface_signal": s2_sig, "decision": "deploy" if s2_sig else "abstain",
      "v31_trusts_primary": True, "frozen_selected_arm": "cnn",
      "test_rel_pct": gs["arms"]["rgs"]["relative_regret_reduction_pct"],
      "test_p": pval(c), "test_significant": sig(c)}
# S3: RBM20 splice v2 (ESM train-only -> dev out-of-sample)
zr = np.load(R + "/paper1_rbm20_splice_v2/results/splice_test_scores.npz", allow_pickle=True)
rs = json.load(open(R + "/paper1_rbm20_splice_v2/results/splice_summary.json"))
yr = zr["dev_labels"]; idr = zr["dev_ids"]
g31 = rs["gate_v3_1"]
desm = deg_round9(zr["s_esm_dev"]); doh = deg_round9(zr["s_onehot_dev"])
assert desm["degenerate"] == g31["degeneracy_esm"]["degenerate"]
assert doh["degenerate"] == g31["degeneracy_onehot"]["degenerate"]
alpha3 = DELTA_SURFACE / 1  # one-hot degenerate -> one arm tested
esm_st = arm_stats(yr, zr["s_esm_dev"], idr, alpha3)
s3_sig = bool(esm_st["signal"])
c = rs["contrasts"]["rgs_minus_random"]
S3 = {"surface": "rbm20_splice_v2", "esm_dev": esm_st,
      "onehot_degenerate": True, "surface_signal": s3_sig,
      "decision": "deploy" if s3_sig else "abstain",
      "v31_trusts_primary": bool(g31["trusts_esm"]), "frozen_selected_arm": "esm",
      "test_rel_pct": rs["arms"]["rgs"]["relative_regret_reduction_pct"],
      "test_p": pval(c), "test_significant": sig(c)}
# S4: HEK alpha=0.025 sensitivity
hek025 = {}
for a in HEK_ARMS:
    st = records["hek_n50_v4"]["arms"][a]
    if st.get("degenerate"):
        hek025[a] = False; continue
    hek025[a] = bool((st["feasible"] and st["p_canonical"] < 0.025 and st["p_guard"] < 0.025)
                     or st["r2_raw"] >= FIT_FLOOR or st["rho2"] >= FIT_FLOOR)
S4 = {"per_arm_alpha": 0.025, "fwer_disclosure": "<=0.125 over 5 arms",
      "arm_signal": hek025, "decision": "deploy" if any(hek025.values()) else "abstain"}

# ---------------- assembly ----------------
rows = []
for s in candidates + ["cao_pc3"]:
    rec = records[s]
    t = test[s]
    role = "legacy_reference" if s == "cao_pc3" else "candidate"
    rows.append({"surface": s, "role": role, "decision": rec["decision"],
                 "v31_trusts_primary": rec["v31_trusts_primary"],
                 "frozen_selected_arm": rec["frozen_selected_arm"],
                 "n_arms_tested": rec["n_arms_tested"],
                 "test_rel_pct": t["rel_pct"], "test_delta": t["delta"],
                 "test_ci95": t["ci95"], "test_p": t["p"], "test_significant": t["significant"]})
cand_rows = [r for r in rows if r["role"] == "candidate"]
deployed = [r for r in cand_rows if r["decision"] == "deploy"]
abstained = [r for r in cand_rows if r["decision"] == "abstain"]
all_deployed_sig = all(r["test_significant"] for r in deployed)
costs = [r for r in abstained if r["test_significant"]]
deployed_null = [r for r in deployed if not r["test_significant"]]
goal = bool(all_deployed_sig
            and records["gse349290"]["decision"] == "abstain"
            and records["rbm20_splice_esm"]["decision"] == "abstain")
legacy = records["cao_pc3"]
S1 = {"surface": "cao_pc3", "decision": legacy["decision"],
      "test_rel_pct": test["cao_pc3"]["rel_pct"], "test_p": test["cao_pc3"]["p"],
      "test_significant": test["cao_pc3"]["significant"],
      "deployed_null_if_counted": bool(legacy["decision"] == "deploy"
                                       and not test["cao_pc3"]["significant"])}
pred = {
 "P1_gse_rbm20_abstain": bool(records["gse349290"]["decision"] == "abstain"
                              and records["rbm20_splice_esm"]["decision"] == "abstain"),
 "P2_strong_deploy": all(records[s]["decision"] == "deploy" for s in
                         ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden",
                          "scenario_gfp", "scenario_aav9", "gba1_esm", "gck_missense_esm",
                          "etis_tie", "scenario_gb1", "cao_pc3_upgrade"]),
 "P3_rank_raw_rescues": bool(records["rad51d_esm"]["decision"] == "deploy"
                             and records["scenario_gfp"]["decision"] == "deploy"
                             and records["etis_tie"]["decision"] == "deploy"),
 "P4_gck_full_abstain_cost": bool(records["gse304851_gck"]["decision"] == "abstain"
                                  and test["gse304851_gck"]["significant"]),
 "P5_hek_abstain_cost": bool(records["hek_n50_v4"]["decision"] == "abstain"
                             and test["hek_n50_v4"]["significant"]),
 "P6_all_deployed_significant": bool(all_deployed_sig),
 "P7_sensitivities": {"S1_legacy_deployed_null": S1["deployed_null_if_counted"],
                      "S2_gse_v2_abstain": S2["decision"] == "abstain",
                      "S3_rbm20_v2_deployed_null": bool(S3["decision"] == "deploy"
                                                        and not S3["test_significant"])},
}
summary = {
 "analysis_id": "paper1_rgs_v3_2_abstain", "version": "v3.2-abstain",
 "protocol_sha256": PROTO_SHA,
 "nature": "retrospective gate-design ablation; NOT a blind test; no new test evaluation",
 "n_candidates": len(candidates), "n_deployed": len(deployed), "n_abstained": len(abstained),
 "deployed_surfaces": [r["surface"] for r in deployed],
 "abstained_surfaces": [r["surface"] for r in abstained],
 "all_deployed_significant": bool(all_deployed_sig),
 "deployed_null_candidates": [r["surface"] for r in deployed_null],
 "abstained_significant_costs": [{"surface": r["surface"], "forgone_rel_pct": r["test_rel_pct"],
                                  "forgone_p": r["test_p"]} for r in costs],
 "goal_met": goal,
 "rows": rows, "predictions": pred,
 "sensitivities": {"S1_legacy_cao_pc3_as_candidate": S1, "S2_gse349290_v2": S2,
                   "S3_rbm20_splice_v2": S3, "S4_hek_alpha_025": S4},
 "disclosures": proto["surface_set"]["surface_caliber_disclosure"],
 "inputs_verified": len(inputs),
 "compute": "CPU only; frozen read-only scores; pandas round_trip",
 "elapsed_seconds": None,
}
# re-verify inputs after
for p, h in inputs.items():
    assert sha256(p) == h, "input changed during run: " + p
jdump(summary, OUT + "/results/summary.json")
jdump({"surfaces": records}, OUT + "/results/dev_stats.json")
print("SUMMARY: deployed %d/%d all_significant=%s abstained=%s costs=%s goal_met=%s"
      % (len(deployed), len(candidates), all_deployed_sig,
         [r["surface"] for r in abstained], [r["surface"] for r in costs], goal), flush=True)
print("predictions:", json.dumps(pred), flush=True)
print("DONE", flush=True)