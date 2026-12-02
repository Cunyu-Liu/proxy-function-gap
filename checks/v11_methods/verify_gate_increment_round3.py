#!/usr/bin/env python3
"""Round 3 third-path verification:
 (a) independent Python sorted-key BoN selection from RAW frozen frames (not numpy lexsort)
     re-derives primary/fallback/random point means, anchored to frozen reg arrays and R1;
 (b) pandas round_trip TSV serialization path recomputes key contrasts (third numerical route);
 (c) independent sorted-key jitter guard confirms RBM20 one-hot id-artifact oracle flip;
 (d) disclosure / semantics guards on summary; aggregate re-count.
"""
import hashlib, json, math, os
import numpy as np
import pandas as pd

R = "/teams/HoulabData_1788502323/liucunyu/proxy_function_gap"
OUT = R + "/paper1_gate_increment_v1"
REPO = "/home/proxy-function-gap"
PROTO = REPO + "/checks/v11_methods/gate_increment_frozen_protocol.json"
TMP = OUT + "/results/_r3_tmp"
os.makedirs(TMP, exist_ok=True)
B = 5000
checks = []


def ck(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": detail})


proto = json.load(open(PROTO))
per1 = json.load(open(OUT + "/results/per_surface.json"))
sum1 = json.load(open(OUT + "/results/summary.json"))
SURF = proto["surface_set"]["surfaces"]
GATED = proto["strategies"]["gated_arm_per_surface"]
CAND = proto["surface_set"]["candidates"]


def sorted_key_mean(labels, scores, ids, seeds, jitter=0.0, round9=True):
    n = len(labels)
    ids = [str(x) for x in ids]
    lab = [float(x) for x in labels]
    # oracle: highest label, tie-break id then index
    oidx = sorted(range(n), key=lambda i: (-lab[i], ids[i], i))[0]
    ov = lab[oidx]
    s = [round(float(x), 9) for x in scores] if round9 else [float(x) for x in scores]
    if jitter:
        u = [int(hashlib.sha256(f"gateincr-perturb:{i}".encode()).hexdigest()[:16], 16) / 2**64 - 0.5 for i in ids]
        s = [float(scores[i]) + jitter * u[i] for i in range(n)]
    regs = []
    for sd in seeds:
        order = list(np.random.default_rng(sd).permutation(n))
        prefix = order[:16]
        chosen = sorted(prefix, key=lambda i: (-s[i], ids[i], i))[0]
        regs.append(ov - lab[chosen])
    return math.fsum(regs) / len(regs)


# (a) independent sorted-key point means from raw frames
for s in CAND:
    spec = SURF[s]
    if spec["kind"] == "multi_arm":
        continue  # HEK anchored via frozen reg in R1/R2; jitter via frozen guards
    z = np.load(spec["frame_npz"], allow_pickle=True)
    if spec["origin"] == "etis":
        m = z["split"] == "test"
        tl = z["label"][m]; ids = z["id"][m]; rp = z["s_cnn_raw"][m]; rf = z["s_ridge_raw"][m]
    else:
        tl = z["test_label"]; ids = z["test_id"]; rp = z["test_primary"]; rf = z["test_fallback"]
    seeds = list(range(spec["algorithm_seeds"][0], spec["algorithm_seeds"][1]))
    mp = sorted_key_mean(tl, rp, ids, seeds)
    mf = sorted_key_mean(tl, rf, ids, seeds)
    zb = np.load(spec["boot_npz"], allow_pickle=True)
    fp = float(zb[spec["reg_keys"]["primary"]].mean())
    ff = float(zb[spec["reg_keys"]["fallback"]].mean())
    ck(s + ":sortedkey_primary_anchor", abs(mp - fp) < 1e-9, "%.12g vs %.12g" % (mp, fp))
    ck(s + ":sortedkey_fallback_anchor", abs(mf - ff) < 1e-9, "%.12g vs %.12g" % (mf, ff))
    ck(s + ":sortedkey_primary_vs_R1", abs(mp - per1[s]["arms"]["always_proxy"]["mean_regret"]) < 1e-9)
    ck(s + ":sortedkey_fallback_vs_R1", abs(mf - per1[s]["arms"]["always_fallback"]["mean_regret"]) < 1e-9)

# (c) independent jitter guard RBM20 oracle flip
spec = SURF["rbm20_splice_esm"]
z = np.load(spec["frame_npz"], allow_pickle=True)
tl = z["test_label"]; ids = z["test_id"]; rp = z["test_primary"]; rf = z["test_fallback"]
seeds = list(range(spec["algorithm_seeds"][0], spec["algorithm_seeds"][1]))
base_p = sorted_key_mean(tl, rp, ids, seeds); base_f = sorted_key_mean(tl, rf, ids, seeds)
j12_p = sorted_key_mean(tl, rp, ids, seeds, jitter=1e-12, round9=False)
j12_f = sorted_key_mean(tl, rf, ids, seeds, jitter=1e-12, round9=False)
can_oracle = "primary" if base_p <= base_f else "fallback"
j_oracle = "primary" if j12_p <= j12_f else "fallback"
ck("rbm20:canonical_oracle_fallback_artifact", can_oracle == "fallback", "onehot lower mean is id artifact")
ck("rbm20:jitter1e-12_oracle_flip", j_oracle != can_oracle, "%s -> %s (onehot collapses)" % (can_oracle, j_oracle))
ck("rbm20:jitter_fallback_shift_large", abs(j12_f - base_f) > 0.05, "shift=%.4f" % (j12_f - base_f))

# (b) pandas round_trip serialization path for key contrasts
def pct_linear(vals, q):
    sv = sorted(vals); n = len(sv); rank = (n - 1) * q / 100.0
    lo = int(math.floor(rank)); hi = min(lo + 1, n - 1)
    return sv[lo] + (rank - lo) * (sv[hi] - sv[lo])


def sign_p_manual(d):
    ge = sum(1 for x in d if x >= 0); le = sum(1 for x in d if x <= 0)
    return min(1.0, 2 * min((ge + 1) / (B + 1), (le + 1) / (B + 1)))


for s in CAND:
    spec = SURF[s]
    zb = np.load(spec["boot_npz"], allow_pickle=True)
    if spec["kind"] == "multi_arm":
        zr = np.load(spec["reg_npz"], allow_pickle=True)
        arms = spec["oracle_arm_set"] + ["random"]
        boot = {a: zb[spec["boot_keys"][a]] for a in arms}
        reg = {a: zr[spec["reg_keys"][a]] for a in arms}
        prim, fall = spec["primary"], spec["fallback"]
    else:
        boot = {a: zb[spec["boot_keys"][a]] for a in ("primary", "fallback", "random")}
        reg = {a: zb[spec["reg_keys"][a]] for a in ("primary", "fallback", "random")}
        prim, fall = "primary", "fallback"
    gated = GATED[s]
    if spec["kind"] == "multi_arm":
        gated = spec["primary"] if gated == "primary" else spec["fallback"]
    oracle = min(spec["oracle_arm_set"], key=lambda a: float(reg[a].mean()))
    smap = {"gated": gated, "always_proxy": prim, "always_fallback": fall, "oracle": oracle}
    # serialize boot arrays to TSV full precision, reload round_trip
    cols = {}
    for st, a in smap.items():
        cols[st] = boot[a]
    df = pd.DataFrame(cols)
    pth = TMP + ("/%s_boot.tsv" % s)
    df.to_csv(pth, sep="\t", index=False, float_format="%.17g")
    dl = pd.read_csv(pth, sep="\t", float_precision="round_trip")
    for key, a, b in [("gated_minus_always_proxy", "gated", "always_proxy"),
                      ("gated_minus_oracle", "gated", "oracle"),
                      ("gated_minus_always_fallback", "gated", "always_fallback")]:
        dist = [float(x) - float(y) for x, y in zip(dl[a].tolist(), dl[b].tolist())]
        delta = float(reg[smap[a]].mean()) - float(reg[smap[b]].mean())
        ci = [pct_linear(dist, 2.5), pct_linear(dist, 97.5)]
        p = sign_p_manual(dist)
        c1 = per1[s]["contrasts"][key]
        ck(s + ":roundtrip:" + key + ":delta", abs(delta - c1["delta"]) < 1e-9)
        ck(s + ":roundtrip:" + key + ":ci", max(abs(x - y) for x, y in zip(ci, c1["ci95"])) < 1e-8)
        ck(s + ":roundtrip:" + key + ":p", abs(p - c1["p"]) == 0.0)

# (d) disclosure / semantics guards
disc = sum1["disclosures"]
ck("disclosures_count", len(disc) >= 8, str(len(disc)))
ck("nature_not_blind", "NOT a blind test" in sum1["nature"])
ck("nature_zero_new", "zero new bootstrap randomness" in sum1["nature"])
ck("oracle_upper_bound_disclosed", any("upper bound" in d for d in disc))
ck("gb1_negative_disclosed", any("GB1" in d for d in disc))
ck("rbm20_artifact_disclosed", any("RBM20" in d and "artifact" in d for d in disc))
ck("gck_degenerate_disclosed", any("GCK-full" in d and "degenerate" in d for d in disc))
ck("uncertainty_na_disclosed", any("undefined" in d for d in disc))
ck("abstain_semantics_disclosed", any("Abstain->fallback" in d for d in disc))
agg = sum1["aggregates"]
ck("unc_defined_8", agg["n_uncertainty_defined"] == 8, str(agg["n_uncertainty_defined"]))
ck("n_candidates_16", agg["n_candidates"] == 16)
ck("n_deployed_12", agg["n_deployed"] == 12)
ck("n_abstained_4", agg["n_abstained"] == 4)
# abstain->fallback coincidence
for s in ["gse349290", "gse304851_gck", "hek_n50_v4"]:
    fall_name = SURF[s]["fallback"] if SURF[s]["kind"] == "multi_arm" else "fallback"
    ck(s + ":abstain_gated_is_fallback", per1[s]["gated_arm"] == fall_name
       and abs(per1[s]["contrasts"]["gated_minus_always_fallback"]["delta"]) < 1e-9)
ck("rbm20:abstain_gated_fallback_differs_from_published_selected",
   per1["rbm20_splice_esm"]["gated_arm"] == "fallback" and per1["rbm20_splice_esm"]["oracle_arm"] == "fallback")

nfail = sum(1 for c in checks if not c["pass"])
res = {"round": 3, "implementation": "independent sorted-key selection from raw frames + pandas round_trip serialization path + disclosure guards",
       "n_checks": len(checks), "n_fail": nfail, "checks": checks}
with open(OUT + "/results/round3_results.json", "w") as f:
    json.dump(res, f, indent=1, sort_keys=True); f.write("\n")
print("ROUND3: %d checks, %d fail" % (len(checks), nfail))
for c in checks:
    if not c["pass"]:
        print("FAIL", c["check"], c["detail"])