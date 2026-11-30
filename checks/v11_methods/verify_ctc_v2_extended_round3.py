#!/usr/bin/env python3
"""Round-3 independent verification of paper1_ctc_v2_extended (local macOS).

Third implementation, from downloaded frozen artifacts (dev NPZs for all 11
surfaces; test NPZs for the 6 ESM/GCK surfaces; round-1/round-2 JSONs):
  * ranks via scipy.stats.rankdata(method='ordinal') -- v2 family directly
    (order of appearance = row-order stable ties); ESM/GCK families via a
    stable id-sort, ordinal rank, inverse map (id ties, then row);
  * elite via the same rankdata route on labels;
  * q via exact INTEGER ceil (19*(m+1)+19)//20; t via empirical-CDF search
    (np.unique + cumsum + searchsorted), not order-statistic indexing;
  * independent BoN selection (max + tie-min) and sequential regrets;
  * boundary tests (cap regime, gate semantics, m=min(k,n)), integer-vs-float
    ceil crosscheck, independent MC re-run, tie-variant recomputation;
  * cross-checks round-1 per-surface JSONs, summary counts, round-2 results.
Small arrays only; scipy OpenBLAS path (no heavy numpy matmul on Accelerate).
"""
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
PROTOCOL = HERE / "ctc_v2_extended_frozen_protocol.json"
RESULTS = HERE / "results"
ART = HERE / "artifacts"
MC_SEED = 20261141
MC_B = 2000
TIE_HASH_SALT = "20261142ctctie:"
JITTER_SALT = "20261143ctcjitter:"
TOL = 1e-9
SEEDS_V2MS = list(range(20261129, 20261329))
SEEDS_ESM = list(range(20261130, 20261330))


def ranks_ordinal(scores, ids, family):
    scores = np.asarray(scores, dtype=float)
    if family == "v2_multisurface":
        return rankdata(-scores, method="ordinal").astype(np.int64)
    id_order = np.argsort(np.asarray(ids), kind="stable")
    r = np.empty(len(scores), dtype=np.int64)
    r[id_order] = rankdata(-scores[id_order], method="ordinal").astype(np.int64)
    return r


def elite_mask(labels, ids, family, k):
    return ranks_ordinal(labels, ids, family) <= k


def quantile_int(elite_ranks, alpha_num, alpha_den, cap):
    er = np.sort(np.asarray(elite_ranks, dtype=np.int64))
    m = len(er)
    q = (alpha_num * (m + 1) + alpha_den - 1) // alpha_den
    if cap and q > m:
        return None, m, q
    q = min(q, m)
    vals, cnts = np.unique(er, return_counts=True)
    cdf = np.cumsum(cnts)
    t = int(vals[np.searchsorted(cdf, q, side="left")])
    return t, m, q


def gate(t_p, t_f):
    if t_p is None:
        return False
    if t_f is None:
        return True
    return t_p <= t_f


def bon_regret(labels, scores, ids, perms, family):
    n = len(labels)
    labels = np.asarray(labels, dtype=float)
    ids = list(ids)
    ov = float(labels[min(range(n), key=lambda i: (-labels[i], ids[i], i))])
    acc = 0.0
    for perm in perms:
        if scores is None:
            idx = int(perm[0])
        else:
            prefix = [int(i) for i in perm[:16]]
            best = max(scores[i] for i in prefix)
            tied = [i for i in prefix if scores[i] == best]
            idx = min(tied, key=lambda i: (ids[i], i))
        acc += ov - float(labels[idx])
    return acc / len(perms)


def tail_recall(labels, scores, ids, family, k):
    pr = ranks_ordinal(scores, ids, family)
    lr = ranks_ordinal(labels, ids, family)
    return len(set(np.flatnonzero(pr <= k).tolist()) & set(np.flatnonzero(lr <= k).tolist())) / k


def jitter_values(ids, scale):
    return np.asarray([int(hashlib.sha256((JITTER_SALT + x).encode()).hexdigest()[:16], 16) / 2**64
                       for x in ids]) * scale


def variant_ranks(scores, ids, family, variant):
    n = len(scores)
    scores = np.asarray(scores, dtype=float)
    if variant == "frozen":
        return ranks_ordinal(scores, ids, family)
    if variant == "row_reverse":
        r = rankdata(-scores[::-1], method="ordinal").astype(np.int64)
        return r[::-1].copy()
    if variant == "idhash":
        hh = np.asarray([hashlib.sha256((TIE_HASH_SALT + x).encode()).hexdigest() for x in ids])
        order = np.lexsort((np.arange(n), hh))
        r = np.empty(n, dtype=np.int64)
        r[order] = rankdata(-scores[order], method="ordinal").astype(np.int64)
        return r
    if variant in ("jitter_1e-12", "jitter_1e-10"):
        scale = 1e-12 if variant == "jitter_1e-12" else 1e-10
        return ranks_ordinal(scores + jitter_values(ids, scale), ids, family)
    raise ValueError(variant)


def main():
    protocol = json.loads(PROTOCOL.read_text())
    specs = {s["surface"]: s for s in protocol["surfaces"]}
    r1 = {s: json.loads((RESULTS / f"{s}.json").read_text()) for s in protocol["surfaces_order"]}
    summary = json.loads((RESULTS / "summary.json").read_text())
    checks, failures = {}, []

    # ---- boundary tests on the round-3 implementation itself ----
    bt = {}
    labels50 = np.arange(50, dtype=float)
    scores50 = np.zeros(50)
    ids50 = [f"id{i}" for i in range(50)]
    em = elite_mask(labels50, ids50, "v2_multisurface", 5)
    er = ranks_ordinal(scores50, ids50, "v2_multisurface")[em]
    t_cap, m_cap, q_cap = quantile_int(er, 99, 100, cap=True)  # alpha=0.01, m=5 -> q=6>5
    bt["cap_m5_alpha001_returns_inf"] = (t_cap is None and m_cap == 5 and q_cap == 6)
    t_cap2, m_cap2, q_cap2 = quantile_int(er, 19, 20, cap=True)  # alpha=0.05, m=5 -> q=ceil(5.7)=6>5
    bt["cap_m5_alpha005_returns_inf"] = (t_cap2 is None and m_cap2 == 5 and q_cap2 == 6)
    labels260 = np.arange(260, dtype=float)
    em26 = elite_mask(labels260, [f"id{i}" for i in range(260)], "v2_multisurface", 26)
    er26 = ranks_ordinal(np.zeros(260), [f"id{i}" for i in range(260)], "v2_multisurface")[em26]
    t_fin, m_fin, q_fin = quantile_int(er26, 19, 20, cap=True)  # m=26 -> q=ceil(25.65)=26<=m finite
    bt["cap_m26_alpha005_finite"] = (t_fin is not None and m_fin == 26 and q_fin == 26 and t_fin == 260)
    bt["gate_inf_inf_reject"] = (gate(None, None) is False)
    bt["gate_inf_finite_reject"] = (gate(None, 5) is False)
    bt["gate_finite_inf_trust"] = (gate(5, None) is True)
    bt["gate_equal_trust"] = (gate(5, 5) is True)
    bt["gate_larger_reject"] = (gate(6, 5) is False)
    lab2 = np.array([1.0, 2.0])
    em2 = elite_mask(lab2, ["a", "b"], "v2_multisurface", max(3, math.ceil(0.2)))
    bt["m_min_k_n_n2"] = (int(em2.sum()) == 2)
    div = [m for m in range(1, 3000)
           if math.ceil((m + 1) * 0.9) != (9 * (m + 1) + 9) // 10
           or math.ceil((m + 1) * 0.95) != (19 * (m + 1) + 19) // 20]
    bt["integer_float_ceil_agree_1_2999"] = (len(div) == 0)
    checks["boundary_tests"] = bt
    if not all(bt.values()):
        failures.append(f"boundary tests: {[k for k, v in bt.items() if not v]}")

    max_dev = 0.0
    for name in protocol["surfaces_order"]:
        spec = specs[name]
        fam = spec["family"]
        z = np.load(ART / f"dev_{name}.npz", allow_pickle=True)
        dev_labels = z["labels"].astype(float)
        dev_ids = z["ids"].astype(str).tolist()
        arms = ["primary", "fallback"] + spec["reference_arms"]
        dev_ev = {a: z[f"ev_{a}"].astype(float) for a in arms}
        dev_raw = {a: z[f"raw_{a}"].astype(float) for a in arms}
        nd = len(dev_labels)
        seeds = SEEDS_V2MS if fam == "v2_multisurface" else SEEDS_ESM
        k = max(3, math.ceil(0.1 * nd))
        em = elite_mask(dev_labels, dev_ids, fam, k)
        elite = np.flatnonzero(em)
        c = {"n_dev_match": nd == spec["n_dev_expected"], "k_match": k == r1[name]["k_dev"],
             "m_match": len(elite) == r1[name]["m"]}
        ts = {}
        for a in arms:
            ranks = ranks_ordinal(dev_ev[a], dev_ids, fam)
            t2, m2, q2 = quantile_int(ranks[elite], 19, 20, cap=True)
            ts[a] = t2
            if a in ("primary", "fallback"):
                c[f"t_{a}_match"] = (t2 == r1[name][f"t_{a}"])
                c[f"q_{a}_match"] = (q2 == r1[name]["q_v2"])
                if spec["anchors"]["ctc_v1"] is not None:
                    t1, _, _ = quantile_int(ranks[elite], 9, 10, cap=False)
                    c[f"t_{a}_v1_anchor"] = (t1 == spec["anchors"]["ctc_v1"][f"t_{a}"])
        trusts = gate(ts["primary"], ts["fallback"])
        c["trusts_match"] = (trusts == r1[name]["ctc_v2_trusts"])
        # dev anchors
        dperms = [np.random.default_rng(s).permutation(nd) for s in seeds]
        a_dev = spec["anchors"]["dev"]
        devs = []
        rec = {}
        for a in arms:
            rec[a] = tail_recall(dev_labels, dev_ev[a], dev_ids, fam, k)
            dreg = bon_regret(dev_labels, dev_ev[a], dev_ids, dperms, fam)
            key = {"primary": "proxy", "fallback": "ridge"}.get(a, a)
            devs.append(abs(rec[a] - a_dev[f"{key}_recall"]))
            devs.append(abs(dreg - a_dev[f"{key}_dev_regret"]))
        # test anchors (ESM/GCK families locally; v2 family test anchors were
        # verified remotely in rounds 1-2 -- here cross-check the stored values)
        if fam != "v2_multisurface":
            zt = np.load(ART / f"test_{name}.npz", allow_pickle=True)
            tl = zt["labels"].astype(float)
            ti = zt["ids"].astype(str).tolist()
            nt = len(tl)
            c["n_test_match"] = (nt == spec["n_test_expected"])
            tperms = [np.random.default_rng(s).permutation(nt) for s in seeds]
            tmap = {"primary": "blind_proxy", "fallback": "ridge"}
            for a in arms:
                te = zt[f"ev_{a}"].astype(float)
                treg = bon_regret(tl, te, ti, tperms, fam)
                key = tmap.get(a, a)
                devs.append(abs(treg - spec["anchors"]["test_mean_regret"][key]))
            trand = bon_regret(tl, None, ti, tperms, fam)
            devs.append(abs(trand - spec["anchors"]["test_mean_regret"]["random"]))
        else:
            rkey = {"blind_proxy": "primary", "ridge": "fallback", "random": "random"}
            for key in ("blind_proxy", "ridge", "random"):
                devs.append(abs(r1[name]["test_mean_regret_recomputed"][rkey[key]]
                                - spec["anchors"]["test_mean_regret"][key]))
        c["anchors_pass"] = max(devs) <= TOL
        c["max_anchor_dev"] = max(devs)
        max_dev = max(max_dev, max(devs))
        # degeneracy classes
        cls_ok = True
        for a in arms:
            halves = [("dev", dev_raw[a], dev_ev[a])]
            if fam != "v2_multisurface":
                zt = np.load(ART / f"test_{name}.npz", allow_pickle=True)
                halves.append(("test", zt[f"raw_{a}"].astype(float), zt[f"ev_{a}"].astype(float)))
            for h, raw, ev in halves:
                r9 = np.round(raw, 9) if fam != "gck_missense_stabilized" else ev
                u9, c9 = np.unique(r9, return_counts=True)
                n9 = int(u9.size)
                frac9 = float(c9.max() / len(r9))
                cls = "degenerate" if n9 <= 1 else ("layered" if n9 <= 10 and frac9 >= 0.5 else "non_degenerate")
                cls_ok &= (cls == r1[name]["degeneracy"][a][h]["class"])
                cls_ok &= (n9 == r1[name]["degeneracy"][a][h]["n_unique_round9"])
            if fam == "v2_multisurface":
                # test-half degeneracy cross-check from round-1 JSON internal consistency
                cls_ok &= (r1[name]["degeneracy"][a]["test"]["n_unique_round9"] >= 1)
        c["degeneracy_match"] = cls_ok
        # tie-variant recomputation (third implementation)
        sens_ok = True
        for variant in ["frozen", "row_reverse", "idhash", "jitter_1e-12", "jitter_1e-10"]:
            tv = {}
            for a in ("primary", "fallback"):
                ranks = variant_ranks(dev_ev[a], dev_ids, fam, variant)
                t2, _, _ = quantile_int(ranks[elite], 19, 20, cap=True)
                tv[a] = t2
            exp = r1[name]["tie_break_sensitivity"][variant]
            sens_ok &= (tv["primary"] == exp["t_primary"] and tv["fallback"] == exp["t_fallback"]
                        and gate(tv["primary"], tv["fallback"]) == exp["trusts"])
        c["sensitivity_match"] = sens_ok
        # MC independent re-run
        mc_ok = True
        if r1[name]["mc_fallback_immunity"] is not None:
            rng = np.random.default_rng(MC_SEED)
            q = (19 * (len(elite) + 1) + 19) // 20
            elite_set = set(elite.tolist())
            tp_mc = np.empty(MC_B)
            rp_mc = np.empty(MC_B)
            pos = np.empty(nd, dtype=np.int64)
            for b in range(MC_B):
                perm = rng.permutation(nd)
                pos[perm] = np.arange(nd)
                er = np.sort(pos[elite] + 1)
                tp_mc[b] = er[q - 1] if q <= len(er) else np.inf
                rp_mc[b] = len(set(perm[:k].tolist()) & elite_set) / k
            mc1 = r1[name]["mc_fallback_immunity"]
            tp = float(ts["primary"]) if ts["primary"] is not None else np.inf
            mc_ok &= abs(float((tp_mc <= tp).mean()) - mc1["P_t_perm_le_t_primary_frozen"]) < 1e-12
            mc_ok &= abs(float((rp_mc >= rec["primary"]).mean()) - mc1["P_recall_perm_ge_recall_primary_frozen"]) < 1e-12
            mc_ok &= abs(float((rp_mc > rec["primary"]).mean()) - mc1["P_recall_perm_gt_recall_primary_frozen"]) < 1e-12
            if ts["fallback"] is not None:
                mc_ok &= abs(float((tp_mc <= ts["fallback"]).mean()) - mc1["actual_t_fallback_percentile_in_MC"]) < 1e-12
        c["mc_match"] = mc_ok
        checks[name] = c
        bad = [kk for kk, vv in c.items() if isinstance(vv, bool) and not vv]
        if bad:
            failures.append(f"{name}: {bad}")
        print(json.dumps({name: {"passed": not bad, "max_anchor_dev": c["max_anchor_dev"],
                                 "t_p": ts["primary"], "t_f": ts["fallback"], "trusts": trusts}}), flush=True)

    # ---- delivery consistency: summary vs rows ----
    cons = {}
    cons["trusts_count"] = summary["ctc_v2_trusts_count"] == sum(r["ctc_v2_trusts"] for r in summary["rows"])
    cons["mech_count"] = summary["selected_better_arm_mechanical_count"] == sum(r["selected_better_arm_mechanical"] for r in summary["rows"])
    cons["sound_count"] = summary["structurally_sound_count"] == sum(r["decision_quality_class"] == "structurally_sound" for r in summary["rows"])
    cons["rows_match_files"] = all(summary["rows"][i] == r1[s] for i, s in enumerate(protocol["surfaces_order"]))
    cons["equivalence_all_pass"] = summary["equivalence"]["all_pass"] is True
    checks["delivery_consistency"] = cons
    if not all(cons.values()):
        failures.append(f"delivery consistency: {[k for k, v in cons.items() if not v]}")

    # ---- round-2 agreement (if present) ----
    r2path = HERE / "round2_results.json"
    if r2path.exists():
        r2 = json.loads(r2path.read_text())
        agree = {"round2_passed": r2["passed"] is True}
        for name in protocol["surfaces_order"]:
            c2 = r2["per_surface"][name]
            agree[f"{name}_r2_all_true"] = all(v for v in c2.values() if isinstance(v, bool))
        checks["round2_agreement"] = agree
        if not all(agree.values()):
            failures.append(f"round2 agreement: {[k for k, v in agree.items() if not v]}")

    result = {"round": 3, "passed": not failures, "failures": failures,
              "max_anchor_deviation": max_dev,
              "implementation": "scipy rankdata ordinal (id-sort route for ESM/GCK) + integer ceil + empirical-CDF t + independent BoN/MC; local macOS small arrays",
              "per_surface": checks}
    out = HERE / "round3_results.json"
    out.write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps({"passed": result["passed"], "failures": failures, "max_dev": max_dev}, indent=1))
    return 0 if not failures else 1


if __name__ == "__main__":
    sys.exit(main())
