#!/usr/bin/env python3
"""R2 independent verification (remote, pure-Python statistical path).

Does NOT import the origin caliber modules. Re-implements tail-recall (stable-row
vs sorted-key per origin), BoN-16 sorted-key selection, math.fsum means, manual
linear-interpolation percentile, manual sign_p. numpy used only for RNG permutations
and round9 (caliber definitions). Recomputes full-dev anchors, all 17 repeated
calibrations, GB1 read-only contrasts, and summary predictions; compares to R1.
"""
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_gb1_repeated_split_v1"
HERE = Path(__file__).resolve().parent
PROTO = HERE / "gb1_repeated_split_frozen_protocol.json"
OLD14 = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden",
         "n50_hek293t_r1", "cao_pc3", "gse349290", "gse304851_gck",
         "scenario_gb1", "scenario_gfp", "scenario_aav9", "cao_pc3_upgrade",
         "gba1_esm", "rad51d_esm"]
NEW2 = ["gck_missense_esm", "rbm20_splice_esm"]
S17 = OLD14 + NEW2 + ["etis_tie"]
FOCAL = "scenario_gb1"
V1_SEEDS = list(range(20261129, 20261329))
ESM_SEEDS = list(range(20261130, 20261330))
ETIS_SEEDS = list(range(20261201, 20261401))
SEEDS = list(range(20261501, 20261521))
CHECKS = []


def ck(name, ok):
    CHECKS.append((name, bool(ok)))
    if not ok:
        print("FAIL:", name, flush=True)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def load_frame(name):
    if name in OLD14:
        z = np.load(TEAMS / f"paper1_rgs_v3/results/frames/{name}.npz", allow_pickle=True)
    elif name in NEW2:
        z = np.load(TEAMS / f"paper1_rgs_v3/v3_1/results/frames/{name}.npz", allow_pickle=True)
    else:
        z = np.load(TEAMS / "paper1_etis_quasiprospective_v1/results/scores_all.npz", allow_pickle=True)
        m = z["split"].astype(str) == "dev"
        return {"origin": "etis", "dev_id": z["id"].astype(str)[m], "dev_label": z["label"].astype(float)[m],
                "dev_primary": z["s_cnn_raw"].astype(float)[m], "dev_fallback": z["s_ridge_raw"].astype(float)[m]}
    fr = {k: z[k] for k in z.files}
    fr["origin"] = str(fr["origin"])
    return fr


def clusters(name):
    z = np.load(TEAMS / f"paper1_exchangeability_note_v1/{name}_clusters.npz", allow_pickle=True)
    return z["dev_cluster"].astype(str)


def recall(labels, scores, ids, origin):
    n = len(labels)
    k = max(3, math.ceil(0.1 * n))
    if origin in ("v1", "v2"):
        ptop = sorted(range(n), key=lambda i: (-scores[i], i))[:k]
        ttop = sorted(range(n), key=lambda i: (-labels[i], i))[:k]
    else:
        ptop = sorted(range(n), key=lambda i: (-scores[i], ids[i], i))[:k]
        ttop = sorted(range(n), key=lambda i: (-labels[i], ids[i], i))[:k]
    return len(set(ptop) & set(ttop)) / k


def bon_regret(labels, scores, ids, seeds):
    n = len(labels)
    ov = labels[sorted(range(n), key=lambda i: (-labels[i], ids[i], i))[0]]
    regs = []
    for s in seeds:
        order = np.random.default_rng(s).permutation(n)
        if scores is None:
            idx = int(order[0])
        else:
            idx = sorted(order[:16].tolist(), key=lambda i: (-scores[i], ids[i], i))[0]
        regs.append(ov - labels[idx])
    return math.fsum(regs) / len(regs)


def stats(fr, mask=None):
    if mask is None:
        mask = np.ones(len(fr["dev_label"]), dtype=bool)
    dl = fr["dev_label"][mask]
    dp = fr["dev_primary"][mask]
    df = fr["dev_fallback"][mask]
    dids = fr["dev_id"][mask].tolist()
    o = fr["origin"]
    if o in ("v1", "v2"):
        seeds = V1_SEEDS
        sp, sf = dp, df
    elif o == "esm":
        seeds = ESM_SEEDS
        sp, sf = np.round(dp, 9), np.round(df, 9)
    else:
        seeds = ETIS_SEEDS
        sp, sf = np.round(dp, 9), np.round(df, 9)
    rp = recall(dl, sp, dids, o)
    rf = recall(dl, sf, dids, o)
    gp = bon_regret(dl, sp, dids, seeds)
    gf = bon_regret(dl, sf, dids, seeds)
    return rp, rf, gp, gf


def degenerate(scores):
    r9 = np.round(scores, 9)
    _, cnt = np.unique(r9, return_counts=True)
    return bool(cnt.max() / len(r9) >= 0.5)


def percentile_linear(a, q):
    s = sorted(a)
    N = len(s)
    rank = (q / 100.0) * (N - 1)
    lo = math.floor(rank)
    hi = math.ceil(rank)
    frac = rank - lo
    return s[lo] + (s[hi] - s[lo]) * frac


def sign_p_manual(dist):
    ge = sum(1 for x in dist if x >= 0)
    le = sum(1 for x in dist if x <= 0)
    return min(1.0, 2 * min((ge + 1) / 5001, (le + 1) / 5001))


def main():
    proto = json.loads(PROTO.read_text())
    ck("protocol_sha", (ROOT / "protocol/protocol_sha256.txt").read_text().strip() == sha(PROTO))
    ck("K20", proto["K"] == 20 and proto["hash_split_seeds"] == SEEDS)
    r1_anchor = json.loads((ROOT / "results/dev_audit_anchor.json").read_text())
    r1_cal = json.loads((ROOT / "results/repeated_calibration.json").read_text())
    r1_test = json.loads((ROOT / "results/gb1_test_readonly.json").read_text())
    r1_sum = json.loads((ROOT / "results/summary.json").read_text())
    gates = json.loads((TEAMS / "paper1_rgs_v3/v3_1/audit/gate_audit.json").read_text())["surfaces"]
    etis_gate = json.loads((TEAMS / "paper1_etis_quasiprospective_v1/results/gate_audit.json").read_text())

    # ---- full-dev anchors + repeated calibration, all 17 ----
    my_decisions = {}
    my_votes = {}
    for name in S17:
        fr = load_frame(name)
        cl = clusters(name)
        n = len(fr["dev_label"])
        ck(f"{name}:len", len(cl) == n)
        rp, rf, gp, gf = stats(fr)
        if name == "etis_tie":
            fg = {"recall_p": etis_gate["dev_tail_recall"]["cnn"], "recall_f": etis_gate["dev_tail_recall"]["ridge"],
                  "regret_p": etis_gate["dev_bon16_regret"]["cnn"], "regret_f": etis_gate["dev_bon16_regret"]["ridge"],
                  "deg_p": etis_gate["degeneracy"]["cnn"]["degenerate"], "deg_f": etis_gate["degeneracy"]["ridge"]["degenerate"],
                  "trusts": etis_gate["gate_trusts_primary"]}
        else:
            g = gates[name]
            fg = {"recall_p": g["frozen_recall_primary"], "recall_f": g["frozen_recall_fallback"],
                  "regret_p": g["dev_regret_primary"], "regret_f": g["dev_regret_fallback"],
                  "deg_p": g["degeneracy_primary"]["degenerate"], "deg_f": g["degeneracy_fallback"]["degenerate"],
                  "trusts": g["gate_v31_trusts"]}
        ck(f"{name}:anchor_recall_p", abs(rp - fg["recall_p"]) < 1e-12)
        ck(f"{name}:anchor_recall_f", abs(rf - fg["recall_f"]) < 1e-12)
        ck(f"{name}:anchor_regret_p", abs(gp - fg["regret_p"]) < 1e-9)
        ck(f"{name}:anchor_regret_f", abs(gf - fg["regret_f"]) < 1e-9)
        dp_deg = degenerate(fr["dev_primary"])
        df_deg = degenerate(fr["dev_fallback"])
        ck(f"{name}:deg_p", dp_deg == fg["deg_p"])
        ck(f"{name}:deg_f", df_deg == fg["deg_f"])
        dual = bool(rp > rf and gp < gf)
        if dp_deg and df_deg:
            v31 = False
        elif dp_deg:
            v31 = False
        elif df_deg:
            v31 = True
        else:
            v31 = dual
        ck(f"{name}:v31_decision", v31 == fg["trusts"])
        ck(f"{name}:r1_anchor_match", abs(r1_anchor[name]["full_dev_dual"]["regret_p"] - gp) < 1e-9
           and r1_anchor[name]["v31_trusts"] == v31)

        # repeated calibration
        cl_set = sorted(set(cl.tolist()))
        n_cl = len(cl_set)
        votes = []
        fold_trust = 0
        r1_splits = {s["seed"]: s for s in r1_cal[name]["per_split"]}
        for s in SEEDS:
            ordered = sorted(cl_set, key=lambda c: hashlib.sha256(f"{s}:{c}".encode()).hexdigest())
            cut = (n_cl + 1) // 2
            fA = set(ordered[:cut])
            mA = np.asarray([c in fA for c in cl])
            mB = ~mA
            ck(f"{name}:s{s}:nonempty", bool(mA.any() and mB.any()))
            sA = stats(fr, mA)
            sB = stats(fr, mB)
            avg = tuple((a + b) / 2 for a, b in zip(sA, sB))
            trust = bool(avg[0] > avg[1] and avg[2] < avg[3])
            votes.append(trust)
            fold_trust += int(sA[0] > sA[1] and sA[2] < sA[3]) + int(sB[0] > sB[1] and sB[2] < sB[3])
            r1s = r1_splits[s]
            ck(f"{name}:s{s}:foldA_clusters", r1s["foldA_clusters"] == sorted(fA))
            ck(f"{name}:s{s}:nrows", r1s["n_rows_A"] == int(mA.sum()) and r1s["n_rows_B"] == int(mB.sum()))
            for j, key in enumerate(("stats_A", "stats_B", "avg_stats")):
                mine = (sA, sB, avg)[j]
                ck(f"{name}:s{s}:{key}", all(abs(a - b) < 1e-9 for a, b in zip(mine, r1s[key])))
            ck(f"{name}:s{s}:trust", r1s["trust_split"] == trust)
        n_trust = sum(votes)
        dual_dec = n_trust > 10
        locked = dp_deg or df_deg
        decision = v31 if locked else dual_dec
        my_decisions[name] = decision
        my_votes[name] = n_trust
        ck(f"{name}:votes", r1_cal[name]["n_trust_votes"] == n_trust)
        ck(f"{name}:fold_trust", r1_cal[name]["fold_trust_count_of_40"] == fold_trust)
        ck(f"{name}:dual_dec", r1_cal[name]["repeated_decision_dual"] == dual_dec)
        ck(f"{name}:locked", r1_cal[name]["degeneracy_locked"] == locked)
        ck(f"{name}:decision", r1_cal[name]["repeated_decision"] == decision)
        ck(f"{name}:flip", r1_cal[name]["flip_vs_v31"] == (decision != v31))

    # ---- GB1 read-only contrasts (independent numeric path) ----
    gi = json.loads((TEAMS / "paper1_gate_increment_v1/results/per_surface.json").read_text())[FOCAL]
    z = np.load(TEAMS / "paper1_rgs_v3/results/boot/scenario_gb1.npz")
    reg = {"proxy": z["reg_proxy"].tolist(), "fallback": z["reg_fallback"].tolist(), "random": z["reg_random"].tolist()}
    boot = {"proxy": z["boot_proxy"].tolist(), "fallback": z["boot_fallback"].tolist(), "random": z["boot_random"].tolist()}
    mean = {a: math.fsum(v) / len(v) for a, v in reg.items()}

    def contrast(a, b):
        delta = mean[a] - mean[b]
        dist = [x - y for x, y in zip(boot[a], boot[b])]
        ci = [percentile_linear(dist, 2.5), percentile_linear(dist, 97.5)]
        p = sign_p_manual(dist)
        return {"delta": delta, "ci95": ci, "p": p}

    c_pr = contrast("proxy", "random")
    c_fr = contrast("fallback", "random")
    c_fp = contrast("fallback", "proxy")
    c_pf = contrast("proxy", "fallback")
    for mine, key in ((c_pr, "always_proxy_minus_random"), (c_fr, "always_fallback_minus_random"), (c_fp, "gated_minus_always_proxy")):
        f = gi["contrasts"][key]
        ck(f"gb1:{key}:delta", abs(mine["delta"] - f["delta"]) < 1e-9)
        ck(f"gb1:{key}:ci", all(abs(x - y) < 1e-9 for x, y in zip(mine["ci95"], f["ci95"])))
        ck(f"gb1:{key}:p", mine["p"] == f["p"])
    for key, mine in (("proxy_minus_random", c_pr), ("fallback_minus_random", c_fr),
                      ("fallback_minus_proxy", c_fp), ("proxy_minus_fallback", c_pf)):
        r1c = r1_test["contrasts_readonly"][key]
        ck(f"gb1:r1_{key}_delta", abs(mine["delta"] - r1c["delta"]) < 1e-9)
        ck(f"gb1:r1_{key}_ci", all(abs(x - y) < 1e-9 for x, y in zip(mine["ci95"], r1c["ci95"])))
        ck(f"gb1:r1_{key}_p", mine["p"] == r1c["p"])
    ck("gb1:sign_transform_delta", abs(c_pf["delta"] + c_fp["delta"]) < 1e-12)
    ck("gb1:sign_transform_p", c_pf["p"] == c_fp["p"])
    ck("gb1:decision", r1_test["repeated_decision"] == my_decisions[FOCAL])
    ck("gb1:success_rule", r1_test["success_rule_gb1"] == (my_decisions[FOCAL] and c_pr["ci95"][1] < 0 and c_pr["p"] < 0.05))
    ck("gb1:rel", abs(r1_test["repeated_gated_rel_pct"] - (100 * (mean["random"] - mean["fallback" if not my_decisions[FOCAL] else "proxy"]) / mean["random"])) < 1e-9)

    # ---- summary re-derivation ----
    broken = [n for n in S17 if r1_anchor[n]["v31_trusts"] and r1_sum["rows"][S17.index(n)]["frozen_test_significant"] and not my_decisions[n]]
    ck("summary:broken", sorted(broken) == sorted(r1_sum["broken_surfaces"]))
    flips = [n for n in S17 if my_decisions[n] != r1_anchor[n]["v31_trusts"]]
    ck("summary:flips", sorted(flips) == sorted(f["surface"] for f in r1_sum["flips"]))
    ck("summary:P1", r1_sum["predictions"]["P1_gb1_repeated_selects_proxy"] == my_decisions[FOCAL])
    ck("summary:P2", r1_sum["predictions"]["P2_gb1_proxy_frozen_significant"] == (c_pr["ci95"][1] < 0 and c_pr["p"] < 0.05))
    ck("summary:P3", r1_sum["predictions"]["P3_no_significant_trust_surface_breaks"] == (len(broken) == 0))
    locked_names = [n for n in S17 if r1_cal[n]["degeneracy_locked"]]
    ck("summary:P4", r1_sum["predictions"]["P4_degenerate_branch_locked"] == all(my_decisions[n] == r1_anchor[n]["v31_trusts"] for n in locked_names))
    da = json.loads((ROOT / "audit/gb1_dev_structure.json").read_text())
    nfav = sum(1 for r in da["per_position"] if not r["trusts_within"])
    ck("summary:P5", r1_sum["predictions"]["P5_diagnostic_expectation"] == (da["loo_flip_count"] == 0 and nfav >= 4))
    ck("summary:gb1_votes", r1_sum["gb1"]["n_trust_votes"] == my_votes[FOCAL])
    ck("summary:n_broken", r1_sum["n_broken"] == len(broken))

    # ---- input drift ----
    for p, h in proto["input_hashes"].items():
        ck(f"input:{Path(p).name}", sha(p) == h)

    n_fail = sum(1 for _, ok in CHECKS if not ok)
    out = {"round": 2, "implementation": "pure-Python sorted-key + math.fsum + manual percentile/sign_p (no origin module import)",
           "n_checks": len(CHECKS), "n_fail": n_fail, "all_pass": n_fail == 0,
           "failed": [name for name, ok in CHECKS if not ok]}
    (ROOT / "results/round2_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: out[k] for k in ("n_checks", "n_fail", "all_pass", "failed")}, indent=1))


if __name__ == "__main__":
    main()