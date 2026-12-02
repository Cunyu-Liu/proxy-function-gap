#!/usr/bin/env python3
"""R3 local macOS third-path verification.

Third numerical path: pandas round_trip TSV serialization of the frozen GB1 dev
frame and boot arrays, pure-Python sorted-key recall/BoN selection, math.fsum
means, manual linear-interpolation percentile + manual sign_p. Re-derives the GB1
focal repeated calibration, read-only contrasts, per-position/LOO diagnosis, and
cross-artifact sensitivity counts; disclosure guards. No heavy BLAS.
"""
import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd

STAGE = Path(__file__).resolve().parent.parent
FI = STAGE / "frozen_inputs"
RES = STAGE / "results"
AUD = STAGE / "audit"
PROTO = STAGE / "protocol/gb1_repeated_split_frozen_protocol.json"
V31 = Path(".pool_staging/rgs_v31_staging")
GI = Path(".pool_staging/gate_increment_staging/results/per_surface.json")
SEEDS = list(range(20261501, 20261521))
V1_SEEDS = list(range(20261129, 20261329))
PAT = re.compile(r"^([A-Z])([0-9]+)([A-Z])$")
CHECKS = []


def ck(name, ok):
    CHECKS.append((name, bool(ok)))
    if not ok:
        print("FAIL:", name, flush=True)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def positions(mid):
    return tuple(int(PAT.fullmatch(t).group(2)) for t in str(mid).split(":"))


def recall_v2(labels, scores):
    n = len(labels)
    k = max(3, math.ceil(0.1 * n))
    ptop = sorted(range(n), key=lambda i: (-scores[i], i))[:k]
    ttop = sorted(range(n), key=lambda i: (-labels[i], i))[:k]
    return len(set(ptop) & set(ttop)) / k


def bon(labels, scores, ids, seeds):
    n = len(labels)
    ov = labels[sorted(range(n), key=lambda i: (-labels[i], ids[i], i))[0]]
    regs = []
    for s in seeds:
        order = np.random.default_rng(s).permutation(n)
        idx = sorted(order[:16].tolist(), key=lambda i: (-scores[i], ids[i], i))[0]
        regs.append(ov - labels[idx])
    return math.fsum(regs) / len(regs)


def dual(labels, sp, sf, ids):
    rp = recall_v2(labels, sp)
    rf = recall_v2(labels, sf)
    gp = bon(labels, sp, ids, V1_SEEDS)
    gf = bon(labels, sf, ids, V1_SEEDS)
    return rp, rf, gp, gf, bool(rp > rf and gp < gf)


def percentile_linear(a, q):
    s = sorted(a)
    N = len(s)
    rank = (q / 100.0) * (N - 1)
    lo, hi = math.floor(rank), math.ceil(rank)
    return s[lo] + (s[hi] - s[lo]) * (rank - lo)


def sign_p_manual(dist):
    ge = sum(1 for x in dist if x >= 0)
    le = sum(1 for x in dist if x <= 0)
    return min(1.0, 2 * min((ge + 1) / 5001, (le + 1) / 5001))


def main():
    proto = json.loads(PROTO.read_text())
    summ = json.loads((RES / "summary.json").read_text())
    cal = json.loads((RES / "repeated_calibration.json").read_text())
    anch = json.loads((RES / "dev_audit_anchor.json").read_text())
    test = json.loads((RES / "gb1_test_readonly.json").read_text())
    da = json.loads((AUD / "gb1_dev_structure.json").read_text())
    gates = json.loads((V31 / "audit/gate_audit.json").read_text())["surfaces"]
    gi = json.loads(GI.read_text())["scenario_gb1"]

    # ---- third path: pandas round_trip dev frame ----
    z = np.load(FI / "gb1_dev_frame.npz", allow_pickle=True)
    clz = np.load(FI / "gb1_clusters.npz", allow_pickle=True)
    df = pd.DataFrame({"id": z["dev_id"].astype(str), "label": z["dev_label"].astype(float),
                       "primary": z["dev_primary"].astype(float), "fallback": z["dev_fallback"].astype(float),
                       "cluster": clz["dev_cluster"].astype(str)})
    tsv = STAGE / "_r3_dev.tsv"
    df.to_csv(tsv, sep="\t", index=False, float_format="%.17g")
    df = pd.read_csv(tsv, sep="\t", float_precision="round_trip")
    ids = df["id"].tolist()
    lab = df["label"].to_numpy()
    sp = df["primary"].to_numpy()
    sf = df["fallback"].to_numpy()
    cl = df["cluster"].to_numpy()
    n = len(df)
    ck("gb1:n_dev", n == 3705)
    u, cnt = np.unique(cl, return_counts=True)
    ck("gb1:n_clusters", len(u) == 25)
    ck("gb1:cluster_sizes_audit", {str(k): int(v) for k, v in zip(u, cnt)} ==
       {r["cluster"]: r["n"] for r in da["per_cluster"]})

    # full-dev dual anchor (frozen v3.1 gate audit, local)
    rp, rf, gp, gf, trusts = dual(lab, sp, sf, ids)
    g = gates["scenario_gb1"]
    ck("gb1:anchor_recall_p", abs(rp - g["frozen_recall_primary"]) < 1e-12)
    ck("gb1:anchor_recall_f", abs(rf - g["frozen_recall_fallback"]) < 1e-12)
    ck("gb1:anchor_regret_p", abs(gp - g["dev_regret_primary"]) < 1e-9)
    ck("gb1:anchor_regret_f", abs(gf - g["dev_regret_fallback"]) < 1e-9)
    ck("gb1:anchor_trusts", trusts == g["gate_v31_trusts"] == False)
    ck("gb1:r1_anchor", abs(anch["scenario_gb1"]["full_dev_dual"]["regret_p"] - gp) < 1e-9)

    # repeated calibration third path
    cl_set = sorted(set(cl.tolist()))
    n_cl = len(cl_set)
    votes = []
    fold_trust = 0
    r1s = {s["seed"]: s for s in cal["scenario_gb1"]["per_split"]}
    for s in SEEDS:
        ordered = sorted(cl_set, key=lambda c: hashlib.sha256(f"{s}:{c}".encode()).hexdigest())
        cut = (n_cl + 1) // 2
        fA = set(ordered[:cut])
        mA = np.asarray([c in fA for c in cl])
        mB = ~mA
        sA = dual(lab[mA], sp[mA], sf[mA], [ids[i] for i in np.flatnonzero(mA)])
        sB = dual(lab[mB], sp[mB], sf[mB], [ids[i] for i in np.flatnonzero(mB)])
        avg = tuple((a + b) / 2 for a, b in zip(sA[:4], sB[:4]))
        trust = bool(avg[0] > avg[1] and avg[2] < avg[3])
        votes.append(trust)
        fold_trust += int(sA[4]) + int(sB[4])
        ck(f"gb1:s{s}:foldA", r1s[s]["foldA_clusters"] == sorted(fA))
        ck(f"gb1:s{s}:avg", all(abs(a - b) < 1e-9 for a, b in zip(avg, r1s[s]["avg_stats"])))
        ck(f"gb1:s{s}:trust", r1s[s]["trust_split"] == trust)
    n_trust = sum(votes)
    ck("gb1:votes_0", n_trust == 0 and cal["scenario_gb1"]["n_trust_votes"] == 0)
    ck("gb1:fold_trust_0", fold_trust == 0 and cal["scenario_gb1"]["fold_trust_count_of_40"] == 0)
    ck("gb1:decision_reject", (n_trust > 10) == False and cal["scenario_gb1"]["repeated_decision"] == False)
    ck("gb1:summary_decision", summ["gb1"]["repeated_decision"] == False and summ["gb1"]["selected_arm"] == "fallback")

    # per-position + LOO diagnosis third path
    pos_of_cl = {c: sorted(set(p for mid in np.asarray(ids)[cl == c] for p in positions(mid))) for c in cl_set}
    allpos = sorted(set(p for ps in pos_of_cl.values() for p in ps))
    ck("gb1:positions", allpos == [231, 232, 234, 249, 256] and da["positions"] == allpos)
    nfav = 0
    for p in allpos:
        m = np.asarray([p in pos_of_cl[c] for c in cl])
        _, _, _, _, t = dual(lab[m], sp[m], sf[m], [ids[i] for i in np.flatnonzero(m)])
        nfav += int(not t)
    ck("gb1:4of5_favor_fallback", nfav == 4 and da["per_position"] and
       sum(1 for r in da["per_position"] if not r["trusts_within"]) == 4)
    loo_flips = 0
    for c in cl_set:
        m = cl != c
        _, _, _, _, t = dual(lab[m], sp[m], sf[m], [ids[i] for i in np.flatnonzero(m)])
        loo_flips += int(t)
    ck("gb1:loo_0", loo_flips == 0 and da["loo_flip_count"] == 0)

    # ---- GB1 read-only contrasts third path (round_trip boot arrays) ----
    bz = np.load(FI / "gb1_boot.npz")
    rdf = pd.DataFrame({"reg_proxy": bz["reg_proxy"], "reg_fallback": bz["reg_fallback"], "reg_random": bz["reg_random"]})
    bdf = pd.DataFrame({"boot_proxy": bz["boot_proxy"], "boot_fallback": bz["boot_fallback"], "boot_random": bz["boot_random"]})
    rtsv, btsv = STAGE / "_r3_reg.tsv", STAGE / "_r3_boot.tsv"
    rdf.to_csv(rtsv, sep="\t", index=False, float_format="%.17g")
    bdf.to_csv(btsv, sep="\t", index=False, float_format="%.17g")
    rdf = pd.read_csv(rtsv, sep="\t", float_precision="round_trip")
    bdf = pd.read_csv(btsv, sep="\t", float_precision="round_trip")
    reg = {a: rdf[f"reg_{a}"].tolist() for a in ("proxy", "fallback", "random")}
    boot = {a: bdf[f"boot_{a}"].tolist() for a in ("proxy", "fallback", "random")}
    mean = {a: math.fsum(v) / len(v) for a, v in reg.items()}

    def contrast(a, b):
        dist = [x - y for x, y in zip(boot[a], boot[b])]
        return {"delta": mean[a] - mean[b], "ci95": [percentile_linear(dist, 2.5), percentile_linear(dist, 97.5)],
                "p": sign_p_manual(dist)}

    c_pr, c_fr = contrast("proxy", "random"), contrast("fallback", "random")
    c_fp, c_pf = contrast("fallback", "proxy"), contrast("proxy", "fallback")
    for mine, key in ((c_pr, "always_proxy_minus_random"), (c_fr, "always_fallback_minus_random"), (c_fp, "gated_minus_always_proxy")):
        f = gi["contrasts"][key]
        ck(f"gb1:gi_{key}_delta", abs(mine["delta"] - f["delta"]) < 1e-9)
        ck(f"gb1:gi_{key}_ci", all(abs(x - y) < 1e-9 for x, y in zip(mine["ci95"], f["ci95"])))
        ck(f"gb1:gi_{key}_p", mine["p"] == f["p"])
    for key, mine in (("proxy_minus_random", c_pr), ("fallback_minus_random", c_fr),
                      ("fallback_minus_proxy", c_fp), ("proxy_minus_fallback", c_pf)):
        r1c = test["contrasts_readonly"][key]
        ck(f"gb1:r1_{key}", abs(mine["delta"] - r1c["delta"]) < 1e-9 and mine["p"] == r1c["p"]
           and all(abs(x - y) < 1e-9 for x, y in zip(mine["ci95"], r1c["ci95"])))
    ck("gb1:proxy_sig", c_pr["ci95"][1] < 0 and c_pr["p"] < 0.05)
    ck("gb1:success_false", test["success_rule_gb1"] == False and summ["gb1"]["success_rule_gb1"] == False)
    ck("gb1:rel_fallback", abs(test["repeated_gated_rel_pct"] - 100 * (mean["random"] - mean["fallback"]) / mean["random"]) < 1e-9)
    ck("gb1:cost_pp", abs((gi["arms"]["always_proxy"]["relative_regret_reduction_pct"] -
                          gi["arms"]["always_fallback"]["relative_regret_reduction_pct"]) - 30.765580514710017) < 1e-9)

    # ---- sensitivity cross-artifact (local frozen v3.1 results) ----
    rows = {r["surface"]: r for r in summ["rows"]}
    for name in ("defined_tcell_r2", "cao_pc3_upgrade"):
        r = json.loads((V31 / f"results/{name}.json").read_text())
        ck(f"sens:{name}:frozen_sig", r["significant_benefit_v31"] == True and r["gate"]["gate_v31_trusts"] == True)
        ck(f"sens:{name}:broken", rows[name]["broken"] == True and rows[name]["repeated_decision"] == False)
        ck(f"sens:{name}:p", abs(rows[name]["frozen_test_p"] - r["contrasts"]["rgs_v31_minus_random"]["p"]) < 1e-12)
    for name in ("defined_tcell_r1", "defined_hepg2_r1", "ogden", "scenario_aav9"):
        ck(f"sens:{name}:robust", rows[name]["repeated_decision"] == True and rows[name]["n_trust_votes"] == 20 and not rows[name]["broken"])
    ck("sens:broken_set", sorted(summ["broken_surfaces"]) == ["cao_pc3_upgrade", "defined_tcell_r2"])
    ck("sens:n_broken", summ["n_broken"] == 2)
    ck("sens:hek_flip", rows["n50_hek293t_r1"]["flip_vs_v31"] and rows["n50_hek293t_r1"]["repeated_decision"]
       and not rows["n50_hek293t_r1"]["frozen_test_significant"])
    ck("sens:etis_reject", rows["etis_tie"]["repeated_decision"] == False and rows["etis_tie"]["n_trust_votes"] == 0)
    ck("sens:gck_locked", rows["gse304851_gck"]["degeneracy_locked"] and rows["gse304851_gck"]["repeated_decision"] == False
       and rows["gse304851_gck"]["n_trust_votes"] == 19)
    # predictions re-derivation
    p = summ["predictions"]
    ck("pred:P1_false", p["P1_gb1_repeated_selects_proxy"] == False)
    ck("pred:P2_true", p["P2_gb1_proxy_frozen_significant"] == True)
    ck("pred:P3_false", p["P3_no_significant_trust_surface_breaks"] == False)
    ck("pred:P4_true", p["P4_degenerate_branch_locked"] == True)
    ck("pred:P5_true", p["P5_diagnostic_expectation"] == True)
    ck("pred:all_met_false", summ["all_predictions_met"] == False)

    # ---- disclosure guards ----
    nd = proto["nature_disclosure"]
    ck("guard:non_blind", nd["retrospective_non_blind"] == True and "NOT a blind test" in nd["statement"])
    ck("guard:zero_new", "Zero retraining" in nd["statement"] and "zero new test evaluation" in nd["statement"]
       and "zero new bootstrap randomness" in nd["statement"])
    ck("guard:no_k_tuning", "K is NOT adjusted" in nd["no_k_tuning"])
    ck("guard:K20_seeds", proto["K"] == 20 and proto["hash_split_seeds"] == SEEDS)
    ck("guard:tie_rule", "10:10 tie" in proto["gate_decision"]["tie_rule"] and "reject" in proto["gate_decision"]["tie_rule"])
    ck("guard:degeneracy_locked", "LOCKED" in proto["gate_decision"]["degeneracy_branch"])
    ck("guard:success_both", proto["success_rule_gb1"]["both_directions_binding"] == True)
    ck("guard:test_zero", test["zero_new_test_evaluation"] == True and test["zero_new_bootstrap_randomness"] == True)
    ck("guard:negative_retained", summ["negative_results_retained"] == True)
    ck("guard:interpretation", "FALSIFIED" in summ["gb1_diagnosis"]["interpretation"]
       and "composition shift" in summ["gb1_diagnosis"]["interpretation"] and "K was NOT tuned" in summ["gb1_diagnosis"]["interpretation"])
    ck("guard:nature_summary", "non-blind" in summ["nature"])

    # ---- local frozen input hashes vs protocol ----
    mapping = {"gb1_boot.npz": "paper1_rgs_v3/results/boot/scenario_gb1.npz",
               "gb1_dev_frame.npz": "paper1_rgs_v3/results/frames/scenario_gb1.npz",
               "gb1_clusters.npz": "paper1_exchangeability_note_v1/scenario_gb1_clusters.npz"}
    for local, rem in mapping.items():
        key = str(TEAMS_PATH / rem)
        ck(f"hash:{local}", proto["input_hashes"].get(key) == sha(FI / local))
    ck("hash:audit", proto["input_hashes"].get(str(TEAMS_PATH / "paper1_gb1_repeated_split_v1/audit/gb1_dev_structure.json")) == sha(AUD / "gb1_dev_structure.json"))

    for tmp in (tsv, rtsv, btsv):
        tmp.unlink(missing_ok=True)
    n_fail = sum(1 for _, ok in CHECKS if not ok)
    out = {"round": 3, "implementation": "local macOS pandas round_trip + sorted-key + math.fsum + manual percentile/sign_p",
           "n_checks": len(CHECKS), "n_fail": n_fail, "all_pass": n_fail == 0,
           "failed": [name for name, ok in CHECKS if not ok]}
    (RES / "round3_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: out[k] for k in ("n_checks", "n_fail", "all_pass", "failed")}, indent=1))


TEAMS_PATH = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")

if __name__ == "__main__":
    main()