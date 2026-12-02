#!/usr/bin/env python3
"""Gate-increment strong-baseline audit — main run (CPU, frozen read-only arrays).

Computes, per v3.2 candidate surface, the regret of gated / always-proxy / always-fallback /
oracle-gate (test-knowledge upper bound) / uncertainty-threshold gate, and the paired
cluster-bootstrap contrasts gated-always_proxy, gated-always_fallback, gated-oracle,
gated-uncertainty. ALL bootstrap/regret arrays are frozen read-only (zero new randomness).
Protocol: checks/v11_methods/gate_increment_frozen_protocol.json (SHA asserted before compute).
"""
import hashlib, json, os, sys, time
import numpy as np
import pandas as pd

REPO = "/home/proxy-function-gap"
R = "/teams/HoulabData_1788502323/liucunyu/proxy_function_gap"
OUT = R + "/paper1_gate_increment_v1"
PROTO_PATH = REPO + "/checks/v11_methods/gate_increment_frozen_protocol.json"
B = 5000


def sha256(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def jdump(obj, path):
    with open(path, "w") as f:
        json.dump(obj, f, indent=1, ensure_ascii=False, sort_keys=True)
        f.write("\n")


proto = json.load(open(PROTO_PATH))
PROTO_SHA = sha256(PROTO_PATH)
recorded = open(OUT + "/protocol/protocol_sha256.txt").read().strip()
assert recorded == PROTO_SHA, "protocol hash changed after freeze"
os.makedirs(OUT + "/results", exist_ok=True)
if os.path.exists(OUT + "/results/summary.json"):
    print("ONE-SHOT GUARD: summary.json exists; refusing re-evaluation")
    sys.exit(2)
inputs = proto["inputs_sha256"]
for p, h in inputs.items():
    assert sha256(p) == h, "input hash mismatch: " + p
print("protocol + %d input hashes verified" % len(inputs), flush=True)

SURF = proto["surface_set"]["surfaces"]
GATED_ARM = proto["strategies"]["gated_arm_per_surface"]
UNC = proto["strategies"]["uncertainty_decisions"]
CAND = proto["surface_set"]["candidates"]
DEPLOYED = set(proto["surface_set"]["deployed"])


def sign_p(values, replicates=B):
    return float(min(1.0, 2 * min(((values >= 0).sum() + 1) / (replicates + 1),
                                  ((values <= 0).sum() + 1) / (replicates + 1))))


def pct(dist, q=(2.5, 97.5)):
    return [float(x) for x in np.percentile(dist, q)]


def contrast(reg, boot, a, b):
    delta = float(reg[a].mean() - reg[b].mean())
    dist = boot[a] - boot[b]
    ci = pct(dist)
    p = sign_p(dist)
    return {"delta": delta, "ci95": ci, "p": p,
            "sig_improve_a_over_b": bool(ci[1] < 0 and p < 0.05),
            "sig_worse_a_vs_b": bool(ci[0] > 0 and p < 0.05)}


# ---- tie-robust selection primitives (replicate frozen caliber) ----
def id_ranks(ids):
    return np.unique(np.asarray(ids, dtype=str), return_inverse=True)[1]


def perms_matrix(n, seeds):
    return np.stack([np.random.default_rng(s).permutation(n) for s in seeds])


def select_batch(scores9, irank, perms, cap=16):
    prefix = perms[:, :cap]
    keys = (prefix, irank[prefix], -scores9[prefix])
    order = np.lexsort(keys, axis=1)
    return prefix[np.arange(len(perms)), order[:, 0]]


def oracle_value(labels, irank):
    return float(labels[int(np.lexsort((np.arange(len(labels)), irank, -labels))[0])])


def point_mean(labels, scores, ids, seeds, jitter=0.0, round9=True):
    n = len(labels)
    irank = id_ranks(ids)
    perms = perms_matrix(n, seeds)
    ov = oracle_value(labels, irank)
    s = np.round(scores, 9) if round9 else scores
    if jitter:
        u = np.asarray([int(hashlib.sha256(f"gateincr-perturb:{i}".encode()).hexdigest()[:16], 16) / 2**64 - 0.5
                        for i in ids])
        s = scores + jitter * u  # no rounding: jitter breaks ties
    chosen = select_batch(s, irank, perms)
    return float((ov - labels[chosen]).mean())


def jitter_guard(name, spec):
    if spec["kind"] == "multi_arm":
        fj = json.load(open(spec["frozen_json"]))
        g = fj.get("tie_robust_guards", {})
        return {"source": "frozen_HEK_v4_tie_robust_guards",
                "round9_max_per_seed_diff": g.get("round9", {}).get("max_per_seed_regret_diff_per_arm"),
                "jitter_1e-10_max_per_seed_diff": g.get("jitter_1e-10", {}).get("max_per_seed_regret_diff_per_arm"),
                "note": "HEK v4 froze per-arm round9/1e-10 guards (all 0.0); reused read-only."}
    z = np.load(spec["frame_npz"], allow_pickle=True)
    if spec["origin"] == "etis":
        m = z["split"] == "test"
        tl = z["label"][m]; ids = z["id"][m].astype(str)
        raw_p = z["s_cnn_raw"][m]; raw_f = z["s_ridge_raw"][m]
    else:
        tl = z["test_label"]; ids = z["test_id"].astype(str)
        raw_p = z["test_primary"]; raw_f = z["test_fallback"]
    seeds = list(range(spec["algorithm_seeds"][0], spec["algorithm_seeds"][1]))
    out = {"seeds": len(seeds)}
    base_p = point_mean(tl, raw_p, ids, seeds, round9=True)
    base_f = point_mean(tl, raw_f, ids, seeds, round9=True)
    out["canonical_primary_mean"] = base_p
    out["canonical_fallback_mean"] = base_f
    out["canonical_oracle_arm"] = "primary" if base_p <= base_f else "fallback"
    for amp in (1e-10, 1e-12):
        jp = point_mean(tl, raw_p, ids, seeds, jitter=amp, round9=False)
        jf = point_mean(tl, raw_f, ids, seeds, jitter=amp, round9=False)
        out["jitter_%g" % amp] = {"primary_mean": jp, "fallback_mean": jf,
                                   "oracle_arm": "primary" if jp <= jf else "fallback",
                                   "primary_shift": jp - base_p, "fallback_shift": jf - base_f,
                                   "oracle_flip": ("primary" if jp <= jf else "fallback") != out["canonical_oracle_arm"]}
    return out


# ---- policy audit written BEFORE reading test arrays ----
policy = {"analysis_id": "paper1_gate_increment_v1", "protocol_sha256": PROTO_SHA,
          "stage": "strategy_arm_mapping_before_test_arrays", "gated_arm": GATED_ARM,
          "uncertainty": UNC, "surfaces": {}}
for s in CAND:
    spec = SURF[s]
    policy["surfaces"][s] = {"kind": spec["kind"], "primary": spec["primary"], "fallback": spec["fallback"],
                              "oracle_arm_set": spec["oracle_arm_set"], "gated_arm": GATED_ARM[s],
                              "deployed": s in DEPLOYED,
                              "uncertainty_trusts_primary": UNC[s]["trusts_primary"]}
jdump(policy, OUT + "/results/policy_audit.json")
print("policy_audit.json written (16 surfaces)", flush=True)

# ---- per-surface computation ----
per = {}
for s in CAND:
    spec = SURF[s]
    fj = json.load(open(spec["frozen_json"]))
    zb = np.load(spec["boot_npz"], allow_pickle=True)
    if spec["kind"] == "multi_arm":
        zr = np.load(spec["reg_npz"], allow_pickle=True)
        arms = spec["oracle_arm_set"] + ["random"]
        reg = {a: zr[spec["reg_keys"][a]] for a in arms}
        boot = {a: zb[spec["boot_keys"][a]] for a in arms}
        prim, fall = spec["primary"], spec["fallback"]
        frozen_arms = fj["primary_cluster_bootstrap"]["arms"]
        frozen_contr = fj["primary_cluster_bootstrap"]["contrasts"]
        mean_anchor = {a: abs(float(reg[a].mean()) - frozen_arms[a]["mean_regret"]) for a in arms}
    else:
        reg = {a: zb[spec["reg_keys"][a]] for a in ("primary", "fallback", "random")}
        boot = {a: zb[spec["boot_keys"][a]] for a in ("primary", "fallback", "random")}
        prim, fall = "primary", "fallback"
        if spec["origin"] == "etis":
            frozen_arms = fj["arms"]
            frozen_contr = fj["contrasts"]
            fmap = {"primary": "blind_frozen_bon", "fallback": "ridge_bon", "random": "random_n"}
        else:
            frozen_arms = fj["arms"]
            frozen_contr = fj["contrasts"]
            fmap = {"primary": "blind_proxy", "fallback": "fallback", "random": "random"}
        mean_anchor = {a: abs(float(reg[a].mean()) - frozen_arms[fmap[a]]["mean_regret"])
                       for a in ("primary", "fallback", "random")}
    assert max(mean_anchor.values()) < 1e-9, (s, "arm mean anchor", mean_anchor)

    random_mean = float(reg["random"].mean())
    # strategy -> arm (resolve abstract primary/fallback labels to HEK arm names)
    gated = GATED_ARM[s]
    if spec["kind"] == "multi_arm":
        gated = spec["primary"] if gated == "primary" else spec["fallback"]
    oracle_arm = min(spec["oracle_arm_set"], key=lambda a: float(reg[a].mean()))
    strat_arm = {"gated": gated, "always_proxy": prim, "always_fallback": fall, "oracle": oracle_arm}
    ut = UNC[s]["trusts_primary"]
    if ut is not None:
        strat_arm["uncertainty"] = prim if ut else fall
    if spec["kind"] == "multi_arm":
        strat_arm["gated_deployed_S4"] = spec["gated_deployed_sensitivity_arm"]

    def rel(a):
        return 100.0 * (random_mean - float(reg[a].mean())) / random_mean

    reg_s = {st: reg[a] for st, a in strat_arm.items()}
    boot_s = {st: boot[a] for st, a in strat_arm.items()}
    reg_s["random"] = reg["random"]; boot_s["random"] = boot["random"]
    arms_out = {}
    for st, a in strat_arm.items():
        arms_out[st] = {"arm": a, "mean_regret": float(reg[a].mean()),
                         "relative_regret_reduction_pct": rel(a),
                         "regret_ci95": pct(boot[a])}
    contr = {}
    for st in strat_arm:
        contr[st + "_minus_random"] = contrast(reg_s, boot_s, st, "random")
    contr["gated_minus_always_proxy"] = contrast(reg_s, boot_s, "gated", "always_proxy")
    contr["gated_minus_always_fallback"] = contrast(reg_s, boot_s, "gated", "always_fallback")
    contr["gated_minus_oracle"] = contrast(reg_s, boot_s, "gated", "oracle")
    if "uncertainty" in strat_arm:
        contr["gated_minus_uncertainty"] = contrast(reg_s, boot_s, "gated", "uncertainty")
    if "gated_deployed_S4" in strat_arm:
        contr["gated_deployed_S4_minus_oracle"] = contrast(reg_s, boot_s, "gated_deployed_S4", "oracle")
        contr["gated_deployed_S4_minus_always_proxy"] = contrast(reg_s, boot_s, "gated_deployed_S4", "always_proxy")

    # ---- anchors to frozen contrasts ----
    ck = spec["frozen_contrast_keys"]
    def pval(c):
        return c.get("p", c.get("p_two_sided_sign"))
    def cmp_contr(c, fc, tol=1e-9):
        return {"delta_diff": abs(c["delta"] - fc["delta"]),
                "ci_diff": max(abs(x - y) for x, y in zip(c["ci95"], fc["ci95"])),
                "p_diff": abs(c["p"] - pval(fc))}
    anch = {}
    anch["always_proxy_minus_random"] = cmp_contr(contr["always_proxy_minus_random"], frozen_contr[ck["primary_minus_random"]])
    anch["always_fallback_minus_random"] = cmp_contr(contr["always_fallback_minus_random"], frozen_contr[ck["fallback_minus_random"]])
    if s in DEPLOYED:
        anch["gated_minus_random_vs_frozen_selected"] = cmp_contr(contr["gated_minus_random"], frozen_contr[ck["selected_minus_random"]])
        v32row = {r["surface"]: r for r in json.load(open(R + "/paper1_rgs_v3_2_abstain/results/summary.json"))["rows"]}[s]
        anch["gated_minus_random_vs_v32_row"] = {"delta_diff": abs(contr["gated_minus_random"]["delta"] - v32row["test_delta"]),
                                                  "ci_diff": max(abs(x - y) for x, y in zip(contr["gated_minus_random"]["ci95"], v32row["test_ci95"])),
                                                  "p_diff": abs(contr["gated_minus_random"]["p"] - v32row["test_p"])}
    else:
        anch["gated_minus_random_vs_fallback"] = cmp_contr(contr["gated_minus_random"], frozen_contr[ck["fallback_minus_random"]])
    for k, v in anch.items():
        assert v["delta_diff"] < 1e-9 and v["ci_diff"] < 1e-9 and v["p_diff"] == 0.0, (s, k, v)

    jg = jitter_guard(s, spec)
    per[s] = {"surface": s, "kind": spec["kind"], "origin": spec["origin"],
              "deployed": s in DEPLOYED, "gated_arm": gated, "oracle_arm": oracle_arm,
              "uncertainty_trusts_primary": ut,
              "test_constructs": int(len(reg["random"])) if spec["kind"] != "multi_arm" else fj["test_constructs"],
              "random_mean_regret": random_mean,
              "arms": arms_out, "contrasts": contr,
              "frozen_anchors": anch, "mean_anchor_max": max(mean_anchor.values()),
              "jitter_guard": jg}
    print("[%s] gated=%s oracle=%s rel%%=%.3f  g-proxy d=%.4f p=%.4f  g-fall d=%.4f p=%.4f  g-oracle d=%.4f p=%.4f"
          % (s, gated, oracle_arm, rel(gated),
             contr["gated_minus_always_proxy"]["delta"], contr["gated_minus_always_proxy"]["p"],
             contr["gated_minus_always_fallback"]["delta"], contr["gated_minus_always_fallback"]["p"],
             contr["gated_minus_oracle"]["delta"], contr["gated_minus_oracle"]["p"]), flush=True)

# ---- aggregates ----
dep = [s for s in CAND if s in DEPLOYED]
def cnt(pred, subset=dep):
    return sum(1 for s in subset if pred(per[s]))

agg = {
    "n_candidates": len(CAND), "n_deployed": len(dep), "n_abstained": len(CAND) - len(dep),
    "n_deployed_gated_sig_better_always_fallback": cnt(lambda r: r["contrasts"]["gated_minus_always_fallback"]["sig_improve_a_over_b"]),
    "n_deployed_gated_sig_better_always_proxy": cnt(lambda r: r["contrasts"]["gated_minus_always_proxy"]["sig_improve_a_over_b"]),
    "n_deployed_gated_sig_worse_always_proxy": cnt(lambda r: r["contrasts"]["gated_minus_always_proxy"]["sig_worse_a_vs_b"]),
    "n_deployed_gated_sig_worse_always_fallback": cnt(lambda r: r["contrasts"]["gated_minus_always_fallback"]["sig_worse_a_vs_b"]),
    "n_deployed_gated_equals_oracle": cnt(lambda r: abs(r["contrasts"]["gated_minus_oracle"]["delta"]) < 1e-9),
    "n_deployed_oracle_gap_sig": cnt(lambda r: r["contrasts"]["gated_minus_oracle"]["sig_worse_a_vs_b"]),
    "n_deployed_gated_sig_better_both_blind": cnt(lambda r: r["contrasts"]["gated_minus_always_proxy"]["sig_improve_a_over_b"]
                                                  and r["contrasts"]["gated_minus_always_fallback"]["sig_improve_a_over_b"]),
    "oracle_gap_magnitudes_deployed": {s: per[s]["contrasts"]["gated_minus_oracle"]["delta"] for s in dep},
    "n_uncertainty_defined": sum(1 for s in CAND if per[s]["uncertainty_trusts_primary"] is not None),
    "n_gated_sig_better_uncertainty": cnt(lambda r: "gated_minus_uncertainty" in r["contrasts"]
                                          and r["contrasts"]["gated_minus_uncertainty"]["sig_improve_a_over_b"], subset=CAND),
    "gated_sig_worse_always_proxy_surfaces": [s for s in dep if per[s]["contrasts"]["gated_minus_always_proxy"]["sig_worse_a_vs_b"]],
    "gated_sig_worse_always_fallback_surfaces": [s for s in dep if per[s]["contrasts"]["gated_minus_always_fallback"]["sig_worse_a_vs_b"]],
    "oracle_gap_sig_surfaces": [s for s in dep if per[s]["contrasts"]["gated_minus_oracle"]["sig_worse_a_vs_b"]],
}
# predictions
strong_proxy_deployed = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden", "scenario_gfp",
                         "scenario_aav9", "cao_pc3_upgrade", "gba1_esm", "rad51d_esm", "gck_missense_esm"]
p1 = sum(1 for s in strong_proxy_deployed if per[s]["contrasts"]["gated_minus_always_fallback"]["sig_improve_a_over_b"]) >= 6
p2 = per["scenario_gb1"]["contrasts"]["gated_minus_always_proxy"]["sig_worse_a_vs_b"]
p3 = all(abs(per[s]["contrasts"]["gated_minus_oracle"]["delta"]) < 1e-9
         for s in dep if per[s]["gated_arm"] == per[s]["oracle_arm"])
p4 = all((per[s]["uncertainty_trusts_primary"] is False) for s in CAND if per[s]["uncertainty_trusts_primary"] is not None)
p5 = per["rbm20_splice_esm"]["oracle_arm"] == "fallback" and per["rbm20_splice_esm"]["jitter_guard"].get("jitter_1e-12", {}).get("oracle_flip", False)
p6 = agg["n_deployed_gated_sig_better_both_blind"] > len(dep) / 2
pred = {"P1_gate_beats_fallback_strong": {"met": bool(p1), "count": sum(1 for s in strong_proxy_deployed if per[s]["contrasts"]["gated_minus_always_fallback"]["sig_improve_a_over_b"]), "of": len(strong_proxy_deployed)},
        "P2_gb1_negative": {"met": bool(p2)},
        "P3_gated_equals_oracle_when_correct": {"met": bool(p3)},
        "P4_uncertainty_collapses_to_fallback": {"met": bool(p4)},
        "P5_rbm20_oracle_artifact": {"met": bool(p5), "oracle_arm": per["rbm20_splice_esm"]["oracle_arm"],
                                      "jitter_1e-12_oracle_flip": per["rbm20_splice_esm"]["jitter_guard"].get("jitter_1e-12", {}).get("oracle_flip")},
        "P6_falsification_of_only_beats_random": {"gate_beats_both_blind_majority": bool(p6),
                                                   "n_beats_both": agg["n_deployed_gated_sig_better_both_blind"], "n_deployed": len(dep)}}

summary = {"analysis_id": "paper1_gate_increment_v1", "version": "gate-increment-v1",
           "protocol_sha256": PROTO_SHA, "nature": proto["nature"],
           "aggregates": agg, "predictions": pred,
           "disclosures": proto["disclosures_mandatory"],
           "inputs_verified": len(inputs), "compute": proto["compute"],
           "elapsed_seconds": None}
for p, h in inputs.items():
    assert sha256(p) == h, "input changed during run: " + p
jdump(per, OUT + "/results/per_surface.json")
jdump(summary, OUT + "/results/summary.json")
print("AGG:", json.dumps(agg, indent=1), flush=True)
print("PRED:", json.dumps(pred, indent=1), flush=True)
print("DONE", flush=True)