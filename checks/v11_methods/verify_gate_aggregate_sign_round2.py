#!/usr/bin/env python3
"""R2 independent verification of gate_aggregate_sign_v1 (remote, pure Python).

Independent implementations: multiplicative-recurrence binomial (Fraction) sign test,
DP subset-sum Wilcoxon enumeration (no itertools.product), independent average-rank
code, pinned-stream bootstrap reproduction + independent high-B cross-check stream.
Checks summary.json / per_surface_sign_table.json against recomputation from the
frozen gate_increment per_surface.json. CPU only.
"""
import hashlib, json, os
from fractions import Fraction
import numpy as np

R = "/teams/HoulabData_1788502323/liucunyu/proxy_function_gap"
OUT = R + "/paper1_gate_aggregate_sign_v1"
GI = R + "/paper1_gate_increment_v1"
REPO = "/home/proxy-function-gap"
ZERO_EPS = 1e-12

checks = []


def ck(name, cond):
    checks.append((name, bool(cond)))
    if not cond:
        print("FAIL:", name)


def sha256(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


proto = json.load(open(REPO + "/checks/v11_methods/gate_aggregate_sign_frozen_protocol.json"))
ck("protocol_sha_matches_freeze_record",
   sha256(REPO + "/checks/v11_methods/gate_aggregate_sign_frozen_protocol.json")
   == open(OUT + "/protocol/protocol_sha256.txt").read().strip())
for p, h in proto["inputs_sha256"].items():
    ck("input_hash:" + os.path.basename(p), sha256(p) == h)

summ = json.load(open(OUT + "/results/summary.json"))
table = json.load(open(OUT + "/results/per_surface_sign_table.json"))
per = json.load(open(GI + "/results/per_surface.json"))
SURF = proto["population"]["surfaces"]
ck("summary_protocol_sha", summ["protocol_sha256"] == sha256(
    REPO + "/checks/v11_methods/gate_aggregate_sign_frozen_protocol.json"))
ck("deployed_set", set(SURF) == {k for k, v in per.items() if v["deployed"]})


def binom_pmf_recurrence(n):
    # independent binomial coefficients via multiplicative recurrence (no math.comb)
    coeffs = [1]
    for i in range(1, n + 1):
        coeffs.append(coeffs[-1] * (n - i + 1) // i)
    return coeffs


def sign_test_fraction(n_neg, n_pos):
    n = n_neg + n_pos
    if n == 0:
        return 1.0, 1.0
    coeffs = binom_pmf_recurrence(n)
    denom = Fraction(2**n)
    k = min(n_neg, n_pos)
    tail = Fraction(sum(coeffs[:k + 1])) / denom
    p_two = min(Fraction(1), 2 * tail)
    p_one = Fraction(sum(coeffs[n_neg:])) / denom
    return float(p_two), float(p_one)


def average_ranks_independent(absvals):
    # independent tie-grouping via dict of value -> positions
    n = len(absvals)
    pos = {}
    for i, a in enumerate(absvals):
        pos.setdefault(a, []).append(i)
    ranks = [0.0] * n
    start = 1
    for a in sorted(pos):
        group = pos[a]
        r = (start + start + len(group) - 1) / 2.0
        for i in group:
            ranks[i] = r
        start += len(group)
    return ranks


def wilcoxon_dp(values):
    vals = [v for v in values if abs(v) > ZERO_EPS]
    n = len(vals)
    if n == 0:
        return 0.0, 0.0, 1.0
    ranks = average_ranks_independent([abs(v) for v in vals])
    # ranks are integer or half-integer; scale by 2 to keep integer DP keys
    r2 = [int(round(2 * r)) for r in ranks]
    w2 = sum(r2[i] for i in range(n) if vals[i] > 0)
    dist = {0: 1}
    for r in r2:
        nd = {}
        for s, c in dist.items():
            nd[s] = nd.get(s, 0) + c
            nd[s + r] = nd.get(s + r, 0) + c
        dist = nd
    total = 2**n
    le = sum(c for s, c in dist.items() if s <= w2)
    ge = sum(c for s, c in dist.items() if s >= w2)
    p = min(1.0, 2.0 * min(le, ge) / total)
    w_plus = sum(ranks[i] for i in range(n) if vals[i] > 0)
    w_minus = sum(ranks[i] for i in range(n) if vals[i] < 0)
    return w_plus, w_minus, p


def boot_ci(values, norm, seed, B):
    n = len(values)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(B, n))
    d = np.asarray(values)
    dn = np.asarray(norm)
    raw = d[idx].mean(axis=1)
    nrm = dn[idx].mean(axis=1)
    return (float(d.mean()), [float(x) for x in np.percentile(raw, [2.5, 97.5])],
            float(dn.mean() * 100), [float(x * 100) for x in np.percentile(nrm, [2.5, 97.5])])


def verify_battery(key, res, surfaces, do_highB=True):
    ds, norms = [], []
    for s in surfaces:
        c = per[s]["contrasts"][key]
        d = float(c["delta"])
        # independent cross-check: delta == arm mean difference
        arm_g = per[s]["arms"]["gated"]["mean_regret"]
        arm_b = per[s]["arms"]["always_proxy" if "proxy" in key else "always_fallback"]["mean_regret"]
        ck(f"{key}:{s}:delta_equals_arm_diff", abs(d - (arm_g - arm_b)) < 1e-9)
        rm = float(per[s]["random_mean_regret"])
        ds.append(d)
        norms.append(d / rm)
        row = next(r for r in table[key] if r["surface"] == s)
        ck(f"{key}:{s}:table_delta", row["delta"] == d)
        ck(f"{key}:{s}:table_norm", abs(row["d_norm_pp"] - 100 * d / rm) < 1e-9)
        expect_sign = "zero" if abs(d) <= ZERO_EPS else ("gated_better" if d < 0 else "gated_worse")
        ck(f"{key}:{s}:table_sign", row["sign"] == expect_sign)
        ck(f"{key}:{s}:table_frozen_ci", row["ci95_frozen"] == c["ci95"])
        ck(f"{key}:{s}:table_frozen_p", row["p_frozen"] == c["p"])
    nz = [d for d in ds if abs(d) > ZERO_EPS]
    nneg = sum(1 for d in nz if d < 0)
    npos = len(nz) - nneg
    ck(f"{key}:n_zero", res["n_zero"] == len(ds) - len(nz))
    ck(f"{key}:n_eff", res["n_eff"] == len(nz))
    ck(f"{key}:n_neg", res["n_neg_gated_better"] == nneg)
    ck(f"{key}:n_pos", res["n_pos_gated_worse"] == npos)
    p2, p1 = sign_test_fraction(nneg, npos)
    ck(f"{key}:sign_p_two_exact", res["sign_test"]["p_two_sided"] == p2)
    ck(f"{key}:sign_p_one_exact", res["sign_test"]["p_one_sided_gated_better"] == p1)
    wp, wm, pw = wilcoxon_dp(ds)
    ck(f"{key}:wilcoxon_W_plus", res["wilcoxon"]["W_plus"] == wp)
    ck(f"{key}:wilcoxon_W_minus", res["wilcoxon"]["W_minus"] == wm)
    ck(f"{key}:wilcoxon_p_exact", res["wilcoxon"]["p_two_sided"] == pw)
    mr, cir, mn, cin = boot_ci(ds, norms, 20261204, 10000)
    mc = res["mean_cluster_bootstrap"]
    ck(f"{key}:mean_raw", abs(mc["mean_raw"] - mr) < 1e-12)
    ck(f"{key}:mean_norm", abs(mc["mean_norm_pp"] - mn) < 1e-9)
    ck(f"{key}:ci_raw_stream", max(abs(a - b) for a, b in zip(mc["ci95_raw"], cir)) < 1e-9)
    ck(f"{key}:ci_norm_stream", max(abs(a - b) for a, b in zip(mc["ci95_norm_pp"], cin)) < 1e-9)
    ck(f"{key}:success_rule", res["success_net_gain"] == (p2 < 0.05 and nneg > npos))
    if do_highB:
        # independent cross-check stream (verification only, not the frozen caliber)
        mr2, cir2, mn2, cin2 = boot_ci(ds, norms, 20261205, 200000)
        wr = cir[1] - cir[0]
        wn = cin[1] - cin[0]
        dev_r = max(abs(a - b) for a, b in zip(cir, cir2))
        dev_n = max(abs(a - b) for a, b in zip(cin, cin2))
        ck(f"{key}:highB_ci_raw_within_10pct_width", dev_r <= 0.10 * wr + 1e-9)
        ck(f"{key}:highB_ci_norm_within_10pct_width", dev_n <= 0.10 * wn + 1e-9)
        print(f"  {key}: highB cross-check dev_raw={dev_r:.6g} (width {wr:.6g}), "
              f"dev_norm={dev_n:.6g} (width {wn:.6g})")


verify_battery("gated_minus_always_proxy", summ["gated_minus_always_proxy"], SURF)
verify_battery("gated_minus_always_fallback", summ["gated_minus_always_fallback"], SURF)
verify_battery("gated_minus_always_proxy", summ["sensitivity_loo_gb1_proxy"],
               [s for s in SURF if s != "scenario_gb1"])
verify_battery("gated_minus_always_proxy", summ["sensitivity_loo_etis_proxy"],
               [s for s in SURF if s != "etis_tie"])

# predictions / verdicts
ck("P1", summ["predictions"]["P1_proxy_aggregate_net_gain"]["met"]
   == summ["gated_minus_always_proxy"]["success_net_gain"])
ck("P2", summ["predictions"]["P2_fallback_aggregate_net_gain"]["met"]
   == summ["gated_minus_always_fallback"]["success_net_gain"])
ck("P3", summ["predictions"]["P3_gb1_loo_no_flip"]["met"]
   == (not summ["sensitivity_loo_gb1_proxy"]["success_net_gain"]))
ck("P4", summ["predictions"]["P4_etis_dominance"]["met"]
   == (summ["gated_minus_always_proxy"]["mean_cluster_bootstrap"]["mean_raw"] < 0
       and summ["sensitivity_loo_etis_proxy"]["mean_cluster_bootstrap"]["mean_raw"] > 0))
ck("verdict_proxy", summ["verdict_proxy"] == "no_aggregate_net_gain_claim_narrowed")
ck("verdict_fallback", summ["verdict_fallback"] == "net_gain")
ck("P5_branch", summ["predictions"]["P5_falsification_claim_rule"]["applied_branch"]
   == "claim_narrowed_to_harm_avoidance_plus_abstention")

n_fail = sum(1 for _, ok in checks if not ok)
res = {"round": "R2_remote_pure_python", "n_checks": len(checks), "n_fail": n_fail,
       "all_pass": n_fail == 0,
       "checks": [{"name": n, "pass": ok} for n, ok in checks]}
with open(OUT + "/results/round2_results.json", "w") as f:
    json.dump(res, f, indent=1, ensure_ascii=False, sort_keys=True)
    f.write("\n")
print(f"R2: {len(checks)} checks, {n_fail} failures")