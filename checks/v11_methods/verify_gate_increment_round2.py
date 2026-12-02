#!/usr/bin/env python3
"""Round 2 independent verification: pure-Python statistics (math.fsum mean, manual
linear-interpolation percentile matching np.percentile, manual sign_p counting) recomputed
from the SAME frozen bootstrap/regret arrays, compared to R1 per_surface.json. No numpy
percentile/sign_p used. Also re-derives oracle selection and all aggregates/predictions.
"""
import hashlib, json, math, os
import numpy as np

R = "/teams/HoulabData_1788502323/liucunyu/proxy_function_gap"
OUT = R + "/paper1_gate_increment_v1"
REPO = "/home/proxy-function-gap"
PROTO = REPO + "/checks/v11_methods/gate_increment_frozen_protocol.json"
B = 5000
checks = []


def ck(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": detail})


def sha256(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


proto = json.load(open(PROTO))
ck("protocol_sha", sha256(PROTO) == open(OUT + "/protocol/protocol_sha256.txt").read().strip())
per1 = json.load(open(OUT + "/results/per_surface.json"))
sum1 = json.load(open(OUT + "/results/summary.json"))
SURF = proto["surface_set"]["surfaces"]
GATED = proto["strategies"]["gated_arm_per_surface"]
UNC = proto["strategies"]["uncertainty_decisions"]
CAND = proto["surface_set"]["candidates"]
DEP = set(proto["surface_set"]["deployed"])


def fmean(a):
    return math.fsum(float(x) for x in a) / len(a)


def percentile_linear(sorted_vals, q):
    n = len(sorted_vals)
    rank = (n - 1) * q / 100.0
    lo = int(math.floor(rank))
    hi = min(lo + 1, n - 1)
    frac = rank - lo
    return sorted_vals[lo] + frac * (sorted_vals[hi] - sorted_vals[lo])


def sign_p_manual(dist):
    ge = sum(1 for x in dist if x >= 0)
    le = sum(1 for x in dist if x <= 0)
    return min(1.0, 2 * min((ge + 1) / (B + 1), (le + 1) / (B + 1)))


def contrast_manual(reg, boot, a, b):
    delta = fmean(reg[a]) - fmean(reg[b])
    dist = [float(x) - float(y) for x, y in zip(boot[a], boot[b])]
    sd = sorted(dist)
    ci = [percentile_linear(sd, 2.5), percentile_linear(sd, 97.5)]
    p = sign_p_manual(dist)
    return {"delta": delta, "ci95": ci, "p": p,
            "sig_improve_a_over_b": bool(ci[1] < 0 and p < 0.05),
            "sig_worse_a_vs_b": bool(ci[0] > 0 and p < 0.05)}


for s in CAND:
    spec = SURF[s]
    zb = np.load(spec["boot_npz"], allow_pickle=True)
    if spec["kind"] == "multi_arm":
        zr = np.load(spec["reg_npz"], allow_pickle=True)
        arms = spec["oracle_arm_set"] + ["random"]
        reg = {a: list(zr[spec["reg_keys"][a]]) for a in arms}
        boot = {a: list(zb[spec["boot_keys"][a]]) for a in arms}
        prim, fall = spec["primary"], spec["fallback"]
    else:
        reg = {a: list(zb[spec["reg_keys"][a]]) for a in ("primary", "fallback", "random")}
        boot = {a: list(zb[spec["boot_keys"][a]]) for a in ("primary", "fallback", "random")}
        prim, fall = "primary", "fallback"
    gated = GATED[s]
    if spec["kind"] == "multi_arm":
        gated = spec["primary"] if gated == "primary" else spec["fallback"]
    oracle = min(spec["oracle_arm_set"], key=lambda a: fmean(reg[a]))
    ck(s + ":oracle_arm", oracle == per1[s]["oracle_arm"], "%s vs %s" % (oracle, per1[s]["oracle_arm"]))
    strat = {"gated": gated, "always_proxy": prim, "always_fallback": fall, "oracle": oracle}
    if UNC[s]["trusts_primary"] is not None:
        strat["uncertainty"] = prim if UNC[s]["trusts_primary"] else fall
    if spec["kind"] == "multi_arm":
        strat["gated_deployed_S4"] = spec["gated_deployed_sensitivity_arm"]
    # arm means + rel
    rmean = fmean(reg["random"])
    for st, a in strat.items():
        m = fmean(reg[a])
        ck(s + ":" + st + ":mean", abs(m - per1[s]["arms"][st]["mean_regret"]) < 1e-9)
        rel = 100.0 * (rmean - m) / rmean
        ck(s + ":" + st + ":rel", abs(rel - per1[s]["arms"][st]["relative_regret_reduction_pct"]) < 1e-9)
    # contrasts
    reg_s = {st: reg[a] for st, a in strat.items()}
    boot_s = {st: boot[a] for st, a in strat.items()}
    reg_s["random"] = reg["random"]; boot_s["random"] = boot["random"]
    pairs = [(st, "random") for st in strat]
    pairs += [("gated", "always_proxy"), ("gated", "always_fallback"), ("gated", "oracle")]
    if "uncertainty" in strat:
        pairs.append(("gated", "uncertainty"))
    if "gated_deployed_S4" in strat:
        pairs += [("gated_deployed_S4", "oracle"), ("gated_deployed_S4", "always_proxy")]
    for a, b in pairs:
        key = a + "_minus_" + b
        cm = contrast_manual(reg_s, boot_s, a, b)
        c1 = per1[s]["contrasts"][key]
        ck(s + ":" + key + ":delta", abs(cm["delta"] - c1["delta"]) < 1e-9, "%.12g vs %.12g" % (cm["delta"], c1["delta"]))
        ck(s + ":" + key + ":ci", max(abs(x - y) for x, y in zip(cm["ci95"], c1["ci95"])) < 1e-9)
        ck(s + ":" + key + ":p", abs(cm["p"] - c1["p"]) == 0.0, "%.12g vs %.12g" % (cm["p"], c1["p"]))
        ck(s + ":" + key + ":sigflags", cm["sig_improve_a_over_b"] == c1["sig_improve_a_over_b"]
           and cm["sig_worse_a_vs_b"] == c1["sig_worse_a_vs_b"])

# aggregates re-derivation
dep = [s for s in CAND if s in DEP]
def c1cnt(key, flag):
    return sum(1 for s in dep if per1[s]["contrasts"][key][flag])
agg = sum1["aggregates"]
ck("agg:better_fallback", c1cnt("gated_minus_always_fallback", "sig_improve_a_over_b") == agg["n_deployed_gated_sig_better_always_fallback"])
ck("agg:better_proxy", c1cnt("gated_minus_always_proxy", "sig_improve_a_over_b") == agg["n_deployed_gated_sig_better_always_proxy"])
ck("agg:worse_proxy", c1cnt("gated_minus_always_proxy", "sig_worse_a_vs_b") == agg["n_deployed_gated_sig_worse_always_proxy"])
ck("agg:worse_fallback", c1cnt("gated_minus_always_fallback", "sig_worse_a_vs_b") == agg["n_deployed_gated_sig_worse_always_fallback"])
ck("agg:equals_oracle", sum(1 for s in dep if abs(per1[s]["contrasts"]["gated_minus_oracle"]["delta"]) < 1e-9) == agg["n_deployed_gated_equals_oracle"])
ck("agg:oracle_gap_sig", c1cnt("gated_minus_oracle", "sig_worse_a_vs_b") == agg["n_deployed_oracle_gap_sig"])
ck("agg:unc_defined", sum(1 for s in CAND if per1[s]["uncertainty_trusts_primary"] is not None) == agg["n_uncertainty_defined"])
ck("agg:gb1_in_worse_proxy", "scenario_gb1" in agg["gated_sig_worse_always_proxy_surfaces"])

nfail = sum(1 for c in checks if not c["pass"])
res = {"round": 2, "implementation": "pure-Python fsum mean + manual linear percentile + manual sign_p; independent oracle/aggregate re-derivation",
       "n_checks": len(checks), "n_fail": nfail, "checks": checks}
with open(OUT + "/results/round2_results.json", "w") as f:
    json.dump(res, f, indent=1, sort_keys=True); f.write("\n")
print("ROUND2: %d checks, %d fail" % (len(checks), nfail))
for c in checks:
    if not c["pass"]:
        print("FAIL", c["check"], c["detail"])