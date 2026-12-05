#!/usr/bin/env python3
"""Pre-registered aggregate sign test: gated vs always-proxy / always-fallback (CPU).

Aggregate re-analysis of the FROZEN gate_increment paired contrasts over the 12 v3.2
deployed surfaces. Primary: exact two-sided sign test on non-zero paired differences.
Secondary: exact Wilcoxon signed-rank (full enumeration) + mean difference with
surface-level cluster-bootstrap CI (raw + normalized scales). Sensitivities: LOO-GB1,
LOO-eTIS. Protocol SHA asserted before compute; one-shot guard.
"""
import hashlib, itertools, json, math, os, sys
import numpy as np

REPO = "/home/proxy-function-gap"
R = "/teams/HoulabData_1788502323/liucunyu/proxy_function_gap"
OUT = R + "/paper1_gate_aggregate_sign_v1"
PROTO_PATH = REPO + "/checks/v11_methods/gate_aggregate_sign_frozen_protocol.json"
B = 10000
SEED = 20261204
ZERO_EPS = 1e-12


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
for p, h in proto["inputs_sha256"].items():
    assert sha256(p) == h, "input hash mismatch: " + p
print("protocol + %d input hashes verified" % len(proto["inputs_sha256"]), flush=True)

GI = R + "/paper1_gate_increment_v1"
per = json.load(open(GI + "/results/per_surface.json"))
gi_summary = json.load(open(GI + "/results/summary.json"))
SURF = proto["population"]["surfaces"]
assert len(SURF) == 12
assert set(SURF) == {k for k, v in per.items() if v["deployed"]}
assert gi_summary["protocol_sha256"] == proto["inputs_sha256"][
    REPO + "/checks/v11_methods/gate_increment_frozen_protocol.json"]


def sign_test_exact(n_neg, n_pos):
    n = n_neg + n_pos
    if n == 0:
        return {"p_two_sided": 1.0, "p_one_sided_gated_better": 1.0, "n_eff": 0}
    k = min(n_neg, n_pos)
    tail = sum(math.comb(n, i) for i in range(k + 1))
    p_two = min(1.0, 2.0 * tail / 2**n)
    p_one = sum(math.comb(n, i) for i in range(n_neg, n + 1)) / 2**n
    return {"p_two_sided": float(p_two), "p_one_sided_gated_better": float(p_one),
            "n_eff": n}


def wilcoxon_exact(values):
    vals = [v for v in values if abs(v) > ZERO_EPS]
    n = len(vals)
    if n == 0:
        return {"W_plus": 0.0, "W_minus": 0.0, "p_two_sided": 1.0, "n_eff": 0}
    order = sorted(range(n), key=lambda i: abs(vals[i]))
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and abs(vals[order[j + 1]]) == abs(vals[order[i]]):
            j += 1
        r = (i + 1 + j + 1) / 2.0
        for t in range(i, j + 1):
            ranks[order[t]] = r
        i = j + 1
    w_plus = sum(ranks[i] for i in range(n) if vals[i] > 0)
    w_minus = sum(ranks[i] for i in range(n) if vals[i] < 0)
    # full enumeration of 2^n sign assignments
    counts = {}
    for bits in itertools.product((0, 1), repeat=n):
        s = sum(ranks[i] for i in range(n) if bits[i])
        counts[s] = counts.get(s, 0) + 1
    total = 2**n
    le = sum(c for s, c in counts.items() if s <= w_plus)
    ge = sum(c for s, c in counts.items() if s >= w_plus)
    p_two = min(1.0, 2.0 * min(le, ge) / total)
    return {"W_plus": float(w_plus), "W_minus": float(w_minus),
            "p_two_sided": float(p_two), "n_eff": n}


def mean_ci(values, norm):
    n = len(values)
    rng = np.random.default_rng(SEED)
    idx = rng.integers(0, n, size=(B, n))
    d = np.asarray(values, dtype=float)
    dn = np.asarray(norm, dtype=float)
    raw = d[idx].mean(axis=1)
    nrm = dn[idx].mean(axis=1)
    return {
        "mean_raw": float(d.mean()),
        "ci95_raw": [float(x) for x in np.percentile(raw, [2.5, 97.5])],
        "mean_norm_pp": float(dn.mean() * 100.0),
        "ci95_norm_pp": [float(x * 100.0) for x in np.percentile(nrm, [2.5, 97.5])],
        "B": B, "seed": SEED,
    }


def battery(contrast_key, surfaces):
    rows = []
    for s in surfaces:
        c = per[s]["contrasts"][contrast_key]
        d = float(c["delta"])
        rm = float(per[s]["random_mean_regret"])
        rows.append({
            "surface": s, "delta": d, "ci95_frozen": c["ci95"], "p_frozen": c["p"],
            "d_norm": d / rm, "d_norm_pp": 100.0 * d / rm,
            "sign": "zero" if abs(d) <= ZERO_EPS else ("gated_better" if d < 0 else "gated_worse"),
            "gated_arm": per[s]["gated_arm"], "random_mean_regret": rm,
        })
    ds = [r["delta"] for r in rows]
    nz = [d for d in ds if abs(d) > ZERO_EPS]
    n_neg = sum(1 for d in nz if d < 0)
    n_pos = sum(1 for d in nz if d > 0)
    st = sign_test_exact(n_neg, n_pos)
    wx = wilcoxon_exact(ds)
    mc = mean_ci(ds, [r["d_norm"] for r in rows])
    success = bool(st["p_two_sided"] < 0.05 and n_neg > n_pos)
    return {
        "contrast": contrast_key, "n_surfaces": len(rows),
        "n_zero": len(ds) - len(nz), "n_eff": len(nz),
        "n_neg_gated_better": n_neg, "n_pos_gated_worse": n_pos,
        "sign_test": st, "wilcoxon": wx, "mean_cluster_bootstrap": mc,
        "success_net_gain": success,
        "surfaces_used": surfaces,
    }, rows


res_proxy, rows_proxy = battery("gated_minus_always_proxy", SURF)
res_fallback, rows_fallback = battery("gated_minus_always_fallback", SURF)
loo_gb1, _ = battery("gated_minus_always_proxy", [s for s in SURF if s != "scenario_gb1"])
loo_etis, _ = battery("gated_minus_always_proxy", [s for s in SURF if s != "etis_tie"])

pred = {
    "P1_proxy_aggregate_net_gain": {"met": res_proxy["success_net_gain"]},
    "P2_fallback_aggregate_net_gain": {"met": res_fallback["success_net_gain"]},
    "P3_gb1_loo_no_flip": {"met": not loo_gb1["success_net_gain"]},
    "P4_etis_dominance": {
        "met": bool(res_proxy["mean_cluster_bootstrap"]["mean_raw"] < 0
                    and loo_etis["mean_cluster_bootstrap"]["mean_raw"] > 0)},
    "P5_falsification_claim_rule": {
        "met": True,
        "applied_branch": ("claim_narrowed_to_harm_avoidance_plus_abstention"
                           if not res_proxy["success_net_gain"] else "net_gain_claim_allowed"),
    },
}

summary = {
    "analysis_id": "paper1_gate_aggregate_sign_v1",
    "version": "gate-aggregate-sign-v1",
    "protocol_sha256": PROTO_SHA,
    "inputs_verified": len(proto["inputs_sha256"]),
    "nature": proto["nature"],
    "gated_minus_always_proxy": res_proxy,
    "gated_minus_always_fallback": res_fallback,
    "sensitivity_loo_gb1_proxy": loo_gb1,
    "sensitivity_loo_etis_proxy": loo_etis,
    "predictions": pred,
    "verdict_proxy": ("net_gain" if res_proxy["success_net_gain"]
                      else "no_aggregate_net_gain_claim_narrowed"),
    "verdict_fallback": ("net_gain" if res_fallback["success_net_gain"]
                         else "no_aggregate_net_gain_claim_narrowed"),
    "disclosures": proto["disclosures_mandatory"],
    "compute": "CPU only; frozen read-only JSON; exact sign/Wilcoxon; surface-level bootstrap B=10000 seed=20261204.",
}
jdump(summary, OUT + "/results/summary.json")
jdump({"gated_minus_always_proxy": rows_proxy,
       "gated_minus_always_fallback": rows_fallback},
      OUT + "/results/per_surface_sign_table.json")
print(json.dumps({k: summary[k] for k in
                  ("gated_minus_always_proxy", "gated_minus_always_fallback",
                   "sensitivity_loo_gb1_proxy", "sensitivity_loo_etis_proxy",
                   "predictions", "verdict_proxy", "verdict_fallback")},
                 indent=1, ensure_ascii=False))
print("WROTE", OUT + "/results/summary.json")