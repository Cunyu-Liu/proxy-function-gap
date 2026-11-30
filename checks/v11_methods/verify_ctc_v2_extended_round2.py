#!/usr/bin/env python3
"""Round-2 independent verification of paper1_ctc_v2_extended (remote).

Independent implementation: NO import of the runner. Ranks and elite sets are
computed by the COUNTING definition (rank_i = 1 + #{s_j > s_i} + #{s_j == s_i
and tie-key_j < tie-key_i}) via chunked numpy broadcasting, not argsort/lexsort.
Quantiles use fractions.Fraction exact arithmetic; regrets use pure-Python
min-key selection and sequential summation. Degeneracy, tie-break sensitivity
and the MC immunity test are recomputed from the same frozen artifacts under
the same preregistered RNG protocol and compared to the round-1 JSONs.
"""
import hashlib
import json
import math
import os
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_ctc_v2_extended"
REPO = Path("/home/proxy-function-gap")
PROTOCOL_PATH = REPO / "checks/v11_methods/ctc_v2_extended_frozen_protocol.json"
SEEDS_V2MS = list(range(20261129, 20261329))
SEEDS_ESM = list(range(20261130, 20261330))
MC_SEED = 20261141
MC_B = 2000
TIE_HASH_SALT = "20261142ctctie:"
JITTER_SALT = "20261143ctcjitter:"
TOL = 1e-9


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def tie_matrix(ids, family, variant):
    """T[i, j] = True iff tie-key of j precedes tie-key of i (counting definition)."""
    n = len(ids)
    row = np.arange(n)
    ids = np.asarray(ids)
    if variant == "frozen":
        if family == "v2_multisurface":
            return row[None, :] < row[:, None]
        return (ids[None, :] < ids[:, None]) | ((ids[None, :] == ids[:, None]) & (row[None, :] < row[:, None]))
    if variant == "row_reverse":
        return row[None, :] > row[:, None]
    if variant == "idhash":
        hh = np.asarray([hashlib.sha256((TIE_HASH_SALT + x).encode()).hexdigest() for x in ids])
        return (hh[None, :] < hh[:, None]) | ((hh[None, :] == hh[:, None]) & (row[None, :] < row[:, None]))
    raise ValueError(variant)


def counting_ranks(scores, T):
    """rank_i = 1 + #{j: s_j > s_i} + #{j: s_j == s_i and T[i, j]}; chunked broadcast."""
    n = len(scores)
    s = np.asarray(scores, dtype=float)
    ranks = np.empty(n, dtype=np.int64)
    for start in range(0, n, 512):
        stop = min(start + 512, n)
        si = s[start:stop, None]
        sj = s[None, :]
        ranks[start:stop] = 1 + (sj > si).sum(axis=1) + ((sj == si) & T[start:stop]).sum(axis=1)
    return ranks


def jitter_values(ids, scale):
    hh = [hashlib.sha256((JITTER_SALT + x).encode()).hexdigest() for x in ids]
    return np.asarray([int(h[:16], 16) / 2**64 for h in hh]) * scale


def quantile_exact(elite_ranks, alpha_frac, cap):
    er = sorted(int(x) for x in elite_ranks)
    m = len(er)
    q = math.ceil(alpha_frac * (m + 1))
    if cap and q > m:
        return None, m, q
    q = min(q, m)
    return er[q - 1], m, q


FRAC_V2 = Fraction(19, 20)   # 1 - 0.05
FRAC_V1 = Fraction(9, 10)    # 1 - 0.1


def gate(t_p, t_f):
    if t_p is None:
        return False
    if t_f is None:
        return True
    return t_p <= t_f


def topk_by_ranks(ranks, k):
    return set(np.flatnonzero(ranks <= k).tolist())


def bon_regret_seq(labels, scores, ids, perms):
    n = len(labels)
    oracle_i = min(range(n), key=lambda i: (-labels[i], ids[i], i))
    ov = float(labels[oracle_i])
    acc = 0.0
    for order in perms:
        if scores is None:
            idx = int(order[0])
        else:
            idx = min((int(i) for i in order[:16]), key=lambda i: (-scores[i], ids[i], i))
        acc += ov - float(labels[idx])
    return acc / len(perms)


def load_data(spec):
    fam = spec["family"]
    if fam == "v2_multisurface":
        z = np.load(TEAMS / spec["score_source"], allow_pickle=True)
        split = z["split"].astype(str)
        lab = z["label"].astype(float)
        ids = z["id"].astype(str).tolist()
        raw = {"primary": z["proxy"].astype(float), "fallback": z["ridge"].astype(float)}
        ev = raw
        out = {}
        for h, m in [("dev", split == "dev"), ("test", split == "test")]:
            out[h] = {"labels": lab[m], "ids": [ids[i] for i in np.flatnonzero(m)],
                      "ev": {a: v[m] for a, v in ev.items()},
                      "raw": {a: v[m] for a, v in raw.items()}}
        return out
    if fam == "esm_tie_robust":
        z = np.load(TEAMS / spec["score_source"], allow_pickle=False)
        out = {}
        for h, lk, ik, ek, ok in [("dev", "dev_labels", "dev_ids", "s_esm_dev", "s_onehot_dev"),
                                  ("test", "test_labels", "test_ids", "s_esm", "s_onehot")]:
            raw = {"primary": z[ek].astype(float), "fallback": z[ok].astype(float)}
            out[h] = {"labels": z[lk].astype(float), "ids": z[ik].astype(str).tolist(),
                      "ev": {a: np.round(v, 9) for a, v in raw.items()}, "raw": raw}
        return out
    cal = spec["caliber"]
    base = TEAMS / "paper1_gse304851_missense_v1/results"
    out = {}
    for h, fn in [("dev", f"dev_frame_{cal}.tsv.gz"), ("test", f"test_frame_{cal}.tsv.gz")]:
        fr = pd.read_csv(base / fn, sep="\t", float_precision="round_trip")
        arms = {"primary": "s_esm", "fallback": "s_onehot", "kmer": "s_kmer"}
        out[h] = {"labels": fr["label"].to_numpy(dtype=float), "ids": fr["id"].astype(str).tolist(),
                  "ev": {a: fr[c + "_r9"].to_numpy(dtype=float) for a, c in arms.items()},
                  "raw": {a: fr[c + "_raw"].to_numpy(dtype=float) for a, c in arms.items()}}
    return out


def main():
    protocol = json.loads(PROTOCOL_PATH.read_text())
    recorded = (ROOT / "protocol/protocol_sha256.txt").read_text().strip()
    assert sha256(PROTOCOL_PATH) == recorded, "protocol changed after freeze"
    for rel, expected in protocol["frozen_inputs_sha256"].items():
        p = REPO / rel if rel.startswith("checks/") else TEAMS / rel
        assert sha256(p) == expected, f"input hash mismatch {rel}"
    r1 = {s: json.loads((ROOT / "results" / f"{s}.json").read_text()) for s in protocol["surfaces_order"]}
    specs = {s["surface"]: s for s in protocol["surfaces"]}
    checks, failures = {}, []
    max_regret_dev = 0.0
    for name in protocol["surfaces_order"]:
        spec = specs[name]
        fam = spec["family"]
        data = load_data(spec)
        dev, test = data["dev"], data["test"]
        nd, nt = len(dev["labels"]), len(test["labels"])
        arms = ["primary", "fallback"] + spec["reference_arms"]
        seeds = SEEDS_V2MS if fam == "v2_multisurface" else SEEDS_ESM
        k = max(3, math.ceil(Fraction(1, 10) * nd))
        c = {}
        c["n_match"] = (nd == spec["n_dev_expected"] and nt == spec["n_test_expected"])
        # elite by counting label ranks (same tie convention as scores)
        lab = dev["labels"]
        lids = dev["ids"]
        T_frozen = tie_matrix(lids, fam, "frozen")
        lab_ranks = counting_ranks(lab, T_frozen)
        elite = np.flatnonzero(lab_ranks <= k)
        c["k_match"] = (k == r1[name]["k_dev"])
        c["m_match"] = (len(elite) == r1[name]["m"])
        # certificates
        ts = {}
        for a in arms:
            ranks = counting_ranks(dev["ev"][a], T_frozen)
            er = ranks[elite]
            t2, m2, q2 = quantile_exact(er, FRAC_V2, cap=True)
            ts[a] = (t2, m2, q2)
            if a in ("primary", "fallback"):
                t1, _, _ = quantile_exact(er, FRAC_V1, cap=False)
                c[f"t_{a}_v2_match"] = (t2 == r1[name][f"t_{a}"])
                c[f"q_{a}_match"] = (q2 == r1[name]["q_v2"])
                if spec["anchors"]["ctc_v1"] is not None:
                    c[f"t_{a}_v1_anchor"] = (t1 == spec["anchors"]["ctc_v1"][f"t_{a}"])
        trusts = gate(ts["primary"][0], ts["fallback"][0])
        c["trusts_match"] = (trusts == r1[name]["ctc_v2_trusts"])
        # dev recall + regret anchors (sequential sum)
        dperms = [np.random.default_rng(s).permutation(nd) for s in seeds]
        rec, dreg = {}, {}
        for a in arms:
            ranks = counting_ranks(dev["ev"][a], T_frozen)
            rec[a] = len(topk_by_ranks(ranks, k) & set(elite.tolist())) / k
            dreg[a] = bon_regret_seq(dev["labels"], dev["ev"][a], dev["ids"], dperms)
        a_dev = spec["anchors"]["dev"]
        devs = [abs(rec["primary"] - a_dev["proxy_recall"]), abs(rec["fallback"] - a_dev["ridge_recall"]),
                abs(dreg["primary"] - a_dev["proxy_dev_regret"]), abs(dreg["fallback"] - a_dev["ridge_dev_regret"])]
        if "kmer" in arms:
            devs += [abs(rec["kmer"] - a_dev["kmer_recall"]), abs(dreg["kmer"] - a_dev["kmer_dev_regret"])]
        # test regret anchors
        tperms = [np.random.default_rng(s).permutation(nt) for s in seeds]
        treg = {a: bon_regret_seq(test["labels"], test["ev"][a], test["ids"], tperms) for a in arms}
        treg["random"] = bon_regret_seq(test["labels"], None, test["ids"], tperms)
        tmap = {"primary": "blind_proxy", "fallback": "ridge"}
        for a, key in tmap.items():
            devs.append(abs(treg[a] - spec["anchors"]["test_mean_regret"][key]))
        devs.append(abs(treg["random"] - spec["anchors"]["test_mean_regret"]["random"]))
        if "kmer" in arms:
            devs.append(abs(treg["kmer"] - spec["anchors"]["test_mean_regret"]["kmer"]))
        c["anchors_pass"] = max(devs) <= TOL
        c["max_anchor_dev"] = max(devs)
        max_regret_dev = max(max_regret_dev, max(devs))
        # degeneracy classes
        cls_ok = True
        for a in arms:
            for h in ("dev", "test"):
                r9 = np.round(data[h]["raw"][a], 9) if fam != "gck_missense_stabilized" else data[h]["ev"][a]
                n9 = int(np.unique(r9).size)
                u9, c9 = np.unique(r9, return_counts=True)
                frac9 = float(c9.max() / len(r9))
                cls = "degenerate" if n9 <= 1 else ("layered" if n9 <= 10 and frac9 >= 0.5 else "non_degenerate")
                cls_ok &= (cls == r1[name]["degeneracy"][a][h]["class"])
                cls_ok &= (n9 == r1[name]["degeneracy"][a][h]["n_unique_round9"])
        c["degeneracy_match"] = cls_ok
        # sensitivity
        sens_ok = True
        for variant in ["frozen", "row_reverse", "idhash", "jitter_1e-12", "jitter_1e-10"]:
            tv = {}
            for a in ("primary", "fallback"):
                s = dev["ev"][a]
                if variant.startswith("jitter"):
                    scale = 1e-12 if variant == "jitter_1e-12" else 1e-10
                    s = s + jitter_values(dev["ids"], scale)
                    T = T_frozen
                elif variant == "frozen":
                    T = T_frozen
                else:
                    T = tie_matrix(dev["ids"], fam, variant)
                ranks = counting_ranks(s, T)
                t2, _, _ = quantile_exact(ranks[elite], FRAC_V2, cap=True)
                tv[a] = t2
            exp = r1[name]["tie_break_sensitivity"][variant]
            sens_ok &= (tv["primary"] == exp["t_primary"] and tv["fallback"] == exp["t_fallback"]
                        and gate(tv["primary"], tv["fallback"]) == exp["trusts"])
        c["sensitivity_match"] = sens_ok
        # MC (same preregistered RNG protocol)
        mc_ok = True
        if r1[name]["mc_fallback_immunity"] is not None:
            rng = np.random.default_rng(MC_SEED)
            q = ts["fallback"][2]
            elite_set = set(elite.tolist())
            tperms_mc = np.empty(MC_B)
            rperms = np.empty(MC_B)
            ranks = np.empty(nd, dtype=np.int64)
            for b in range(MC_B):
                perm = rng.permutation(nd)
                ranks[perm] = np.arange(1, nd + 1)
                er = sorted(int(x) for x in ranks[elite])
                tperms_mc[b] = er[q - 1] if q <= len(er) else np.inf
                rperms[b] = len(set(perm[:k].tolist()) & elite_set) / k
            mc1 = r1[name]["mc_fallback_immunity"]
            tp = float(ts["primary"][0]) if ts["primary"][0] is not None else np.inf
            mc_ok &= abs(float((tperms_mc <= tp).mean()) - mc1["P_t_perm_le_t_primary_frozen"]) < 1e-12
            mc_ok &= abs(float((rperms >= rec["primary"]).mean()) - mc1["P_recall_perm_ge_recall_primary_frozen"]) < 1e-12
            mc_ok &= abs(float((rperms > rec["primary"]).mean()) - mc1["P_recall_perm_gt_recall_primary_frozen"]) < 1e-12
            if ts["fallback"][0] is not None:
                mc_ok &= abs(float((tperms_mc <= ts["fallback"][0]).mean()) - mc1["actual_t_fallback_percentile_in_MC"]) < 1e-12
        c["mc_match"] = mc_ok
        # decision semantics
        fr = spec["anchors"]["test_mean_regret"]
        mech = "primary" if fr["blind_proxy"] <= fr["ridge"] else "fallback"
        sel = "primary" if trusts else "fallback"
        c["mech_better_match"] = (mech == r1[name]["mechanical_better_arm"])
        c["selected_better_match"] = ((sel == mech) == r1[name]["selected_better_arm_mechanical"])
        checks[name] = c
        bad = [kk for kk, vv in c.items() if isinstance(vv, bool) and not vv]
        if bad:
            failures.append(f"{name}: {bad}")
        print(json.dumps({name: {"passed": not bad, "max_anchor_dev": c["max_anchor_dev"],
                                 "t_p": ts["primary"][0], "t_f": ts["fallback"][0], "trusts": trusts}}), flush=True)
    result = {"round": 2, "passed": not failures, "failures": failures,
              "max_regret_anchor_deviation": max_regret_dev,
              "implementation": "counting ranks (chunked broadcast) + Fraction exact quantile + sequential-sum regrets; no runner import",
              "per_surface": checks}
    (ROOT / "verification").mkdir(exist_ok=True)
    (ROOT / "verification/round2_results.json").write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps({"passed": result["passed"], "failures": failures, "max_dev": max_regret_dev}, indent=1))
    return 0 if not failures else 1


if __name__ == "__main__":
    sys.exit(main())
