#!/usr/bin/env python3
"""HEK N50 v4 verification round 2: independent implementation + independent streams.

Differences from the main run:
- BoN winner via Python min() over candidate keys (main: precomputed priority + argmin;
  v3 literal: sorted()).
- Priority via np.lexsort (main: Python sorted with tuple keys).
- Bootstrap selection via running-minimum loop over the 16 candidate slots
  (main: axis argmin).
- Independent bootstrap streams: cluster 20261282 / construct 20261292
  (main/v3: 20261262 / 20261272); same-stream bitwise reconstruction also performed.
- Manual percentile via sorted array + (n-1)q interpolation with numpy-style lerp;
  manual sign-p via Python counting.
Requires: per-seed regret diffs == 0 at K=1000 and K=200, point estimates bitwise,
significance verdicts identical across streams.
"""
import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
V3 = TEAMS / "paper1_hek_n50_v3"
ROOT = TEAMS / "paper1_hek_n50_v4"
REPO = Path("/home/proxy-function-gap")
SEEDS = list(range(20261129, 20262129))
SEED_SPLIT = 20261252
REPLICATES = 5000
SCORE_ARMS = ["blind_proxy", "onehot_ridge", "kmer_ridge", "cnn_trainonly",
              "ensemble_fallback", "ceiling_cnn_trainplusdev"]
ARM_NAMES = ["random", "blind_proxy", "onehot_ridge", "kmer_ridge", "cnn_trainonly",
             "ensemble_fallback", "rgs_v3", "ceiling_cnn_trainplusdev"]
CHECKS = []


def check(name, ok, detail=None):
    CHECKS.append({"name": name, "pass": bool(ok), "detail": detail})
    if not ok:
        print(f"FAIL: {name} {detail}", flush=True)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def order_for_seed(n, seed):
    return np.random.default_rng(seed).permutation(n)


def lexsort_priority(scores, ids):
    ids_arr = np.asarray(ids)
    order = np.lexsort((np.arange(len(ids)), ids_arr, -scores))
    prio = np.empty(len(ids), dtype=np.int64)
    prio[order] = np.arange(len(ids), dtype=np.int64)
    return prio


def min_winner_regrets(labels, scores, ids, perms, cap=16):
    """Independent literal selection: Python min() (not sorted, not argmin)."""
    oracle = float(max(labels.tolist()))
    out = np.empty(len(perms))
    if scores is None:
        for k, order in enumerate(perms):
            out[k] = oracle - labels[int(order[0])]
        return out
    sc = scores.tolist()
    for k, order in enumerate(perms):
        cand = order[:cap].tolist()
        win = min(cand, key=lambda i: (-sc[i], ids[i], i))
        out[k] = oracle - labels[win]
    return out


def running_min_boot(unit, seed_boot, labels, cluster_rows, prios, perms, replicates=REPLICATES):
    """Independent bootstrap vectorization: running minimum over candidate slots."""
    cand = perms[:, :16]
    rng = np.random.default_rng(seed_boot)
    boot = {n: np.empty(replicates) for n in prios}
    n_units = len(cluster_rows) if unit == "cluster" else len(labels)
    for b in range(replicates):
        if unit == "cluster":
            sampled = rng.integers(0, n_units, size=n_units)
            indices = np.concatenate([cluster_rows[i] for i in sampled])
        else:
            indices = rng.integers(0, n_units, size=n_units)
        b_labels = labels[indices]
        oracle = float(b_labels.max())
        boot["random"][b] = (oracle - b_labels[perms[:, 0]]).mean()
        for name, prio in prios.items():
            if name == "random":
                continue
            best_p = None
            best_row = None
            for j in range(16):
                col = indices[cand[:, j]]
                p = prio[col]
                if best_p is None:
                    best_p = p.copy()
                    best_row = col.copy()
                else:
                    better = p < best_p
                    best_p[better] = p[better]
                    best_row[better] = col[better]
            boot[name][b] = (oracle - labels[best_row]).mean()
    return boot


def manual_percentile(values, q):
    s = np.sort(values)
    n = len(s)
    h = (n - 1) * (q / 100.0)
    lo = int(math.floor(h))
    hi = min(lo + 1, n - 1)
    t = h - lo
    a, b = float(s[lo]), float(s[hi])
    diff = b - a
    if t >= 0.5:
        return b - diff * (1.0 - t)
    return a + diff * t


def manual_sign_p(values, replicates):
    ge = sum(1 for v in values.tolist() if v >= 0)
    le = sum(1 for v in values.tolist() if v <= 0)
    return min(1.0, 2 * min((ge + 1) / (replicates + 1), (le + 1) / (replicates + 1)))


def contrast_from(boot, a, b, arm_regrets):
    point = float(arm_regrets[b].mean() - arm_regrets[a].mean())
    dist = boot[b] - boot[a]
    ci = [manual_percentile(dist, 2.5), manual_percentile(dist, 97.5)]
    p = manual_sign_p(dist, REPLICATES)
    return {"delta": point, "ci95": ci, "p": p,
            "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}


def main():
    t0 = time.time()
    protocol = json.loads((REPO / "checks/v11_methods/hek_n50_v4_frozen_protocol.json").read_text())
    digest = sha256(ROOT / "protocol/hek_n50_v4_frozen_protocol.json")
    check("protocol_hash", digest == sha256(REPO / "checks/v11_methods/hek_n50_v4_frozen_protocol.json")
          and digest == (ROOT / "protocol/hek_n50_v4_protocol_sha256.txt").read_text().strip(), digest)
    for rel, expected in protocol["readonly_inputs"]["files"].items():
        check(f"input_hash:{rel}", sha256(V3 / rel) == expected)

    summary = json.loads((ROOT / "results/summary.json").read_text())
    scores = pd.read_csv(V3 / "results/all_scores.tsv.gz", sep="\t", float_precision="round_trip")
    labels_frame = pd.read_csv(V3 / "surface/labels.tsv.gz", sep="\t", float_precision="round_trip")
    check("labels_scores_rowwise", scores["id"].tolist() == labels_frame["sequence_id"].tolist()
          and float(np.max(np.abs(scores["label"].to_numpy() - labels_frame["measured_rl"].to_numpy()))) == 0.0)

    # independent split recomputation: (hexdigest, pool) tuple sort
    pools = sorted(set(scores["cluster"]), key=lambda c: (hashlib.sha256(f"{SEED_SPLIT}:{c}".encode()).hexdigest(), c))
    check("split_tuplesort", sorted(pools[12:]) == sorted(protocol["split"]["test_pools_expected"])
          and sorted(pools[8:12]) == sorted(protocol["split"]["dev_pools_expected"])
          and sorted(pools[:8]) == sorted(protocol["split"]["train_pools_expected"]))

    test = scores.loc[scores["split"] == "test"]
    labels_t = test["label"].to_numpy(dtype=float)
    ids_t = test["id"].astype(str).tolist()
    clusters_t = test["cluster"].tolist()
    cluster_list = sorted(set(clusters_t))
    cluster_rows = [np.asarray([i for i, c in enumerate(clusters_t) if c == cl], dtype=int) for cl in cluster_list]
    perms = np.stack([order_for_seed(len(labels_t), s) for s in SEEDS])
    gate_arm = summary["gate"]["selected_arm"]
    test_scores = {n: test[n].to_numpy(dtype=float) for n in SCORE_ARMS}
    test_scores["rgs_v3"] = test_scores[gate_arm]

    # ---- per-seed regrets via min(), bitwise vs main npz (K=1000) and v3 npz (K=200) ----
    main_regrets = np.load(ROOT / "results/test_arm_regrets_k1000.npz")
    v3_regrets = np.load(V3 / "results/test_arm_regrets.npz")
    for name in ARM_NAMES:
        sc = None if name == "random" else test_scores[name]
        rebuilt = min_winner_regrets(labels_t, sc, ids_t, perms)
        d1000 = float(np.max(np.abs(rebuilt - main_regrets[name])))
        d200 = float(np.max(np.abs(rebuilt[:200] - v3_regrets[name])))
        check(f"per_seed_regrets:{name}", d1000 == 0.0 and d200 == 0.0,
              {"max_diff_k1000": d1000, "max_diff_k200_vs_v3": d200})
    print(f"per-seed regrets verified (min() path), elapsed={time.time() - t0:.1f}s", flush=True)

    arm_regrets = {n: main_regrets[n] for n in ARM_NAMES}
    prios = {n: (None if n == "random" else lexsort_priority(test_scores[n], ids_t)) for n in ARM_NAMES}

    # ---- same-stream bitwise reconstruction of the v4 bootstrap npz ----
    for unit, seed_boot, fname in [("cluster", 20261262, "bootstrap_cluster.npz"),
                                   ("construct", 20261272, "bootstrap_construct.npz")]:
        boot = running_min_boot(unit, seed_boot, labels_t, cluster_rows, prios, perms)
        frozen = np.load(ROOT / "results" / fname)
        diffs = {n: float(np.max(np.abs(boot[n] - frozen[n]))) for n in ARM_NAMES}
        check(f"same_stream_bootstrap_bitwise:{unit}", all(d == 0.0 for d in diffs.values()), diffs)
        print(f"same-stream {unit} bootstrap bitwise verified, elapsed={time.time() - t0:.1f}s", flush=True)

    # ---- independent streams + manual quantiles: verdicts must match ----
    verdicts = {}
    for unit, seed_boot in [("cluster", 20261282), ("construct", 20261292)]:
        boot = running_min_boot(unit, seed_boot, labels_t, cluster_rows, prios, perms)
        np.savez(ROOT / "results" / f"verify_round2_bootstrap_{unit}.npz", **boot)
        c = contrast_from(boot, "random", "rgs_v3", arm_regrets)
        ref = summary["primary_cluster_bootstrap" if unit == "cluster" else "secondary_construct_bootstrap"]
        ref_c = ref["contrasts"]["rgs_v3_minus_random"]
        verdicts[unit] = c
        check(f"independent_stream_verdict:{unit}",
              c["significant"] == ref_c["significant"] and (c["delta"] < 0) == (ref_c["delta"] < 0)
              and c["delta"] == ref_c["delta"],
              {"delta": c["delta"], "ci95": c["ci95"], "p": c["p"], "significant": c["significant"]})
        # all arm-minus-random verdicts
        for n in ARM_NAMES:
            if n == "random":
                continue
            cn = contrast_from(boot, "random", n, arm_regrets)
            rn = ref["contrasts"][f"{n}_minus_random"]
            check(f"independent_stream_arm_verdict:{unit}:{n}", cn["significant"] == rn["significant"],
                  {"p": cn["p"], "significant": cn["significant"]})
        print(f"independent-stream {unit} (seed {seed_boot}) done, elapsed={time.time() - t0:.1f}s", flush=True)

    # ---- manual percentile equivalence on the frozen distributions ----
    frozen_cluster = np.load(ROOT / "results/bootstrap_cluster.npz")
    dist = frozen_cluster["rgs_v3"] - frozen_cluster["random"]
    ci_manual = [manual_percentile(dist, 2.5), manual_percentile(dist, 97.5)]
    ci_np = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
    check("manual_percentile_bitwise", ci_manual == ci_np, {"manual": ci_manual, "numpy": ci_np})
    p_manual = manual_sign_p(dist, REPLICATES)
    check("manual_sign_p", p_manual == summary["primary_cluster_bootstrap"]["contrasts"]["rgs_v3_minus_random"]["p"],
          {"manual": p_manual})

    # ---- SE evolution independent recomputation ----
    delta_seeds = arm_regrets["rgs_v3"] - arm_regrets["random"]
    ev = summary["evolution_v3_to_v4"]
    for tag, arr, K in [("K200", delta_seeds[:200], 200), ("K1000", delta_seeds, 1000)]:
        mean = float(sum(arr.tolist()) / K)
        sd = math.sqrt(sum((x - mean) ** 2 for x in arr.tolist()) / (K - 1))
        se = sd / math.sqrt(K)
        check(f"se_evolution:{tag}", abs(sd - ev[tag]["per_seed_sd"]) <= 1e-12
              and abs(se - ev[tag]["per_seed_SE"]) <= 1e-12,
              {"sd": sd, "se": se})

    # ---- per-pool deltas independent (min() path, within-pool perms) ----
    pool_ref = json.loads((ROOT / "results/pool_deltas_k1000.json").read_text())
    for pid, g in test.groupby("cluster"):
        lab = g["label"].to_numpy(dtype=float)
        pid_ids = g["id"].astype(str).tolist()
        pool_perms = np.stack([order_for_seed(len(lab), s) for s in SEEDS])
        rand = min_winner_regrets(lab, None, pid_ids, pool_perms)
        rgs = min_winner_regrets(lab, g[gate_arm].to_numpy(dtype=float), pid_ids, pool_perms)
        d1000 = float(rgs.mean() - rand.mean())
        d200 = float(rgs[:200].mean() - rand[:200].mean())
        check(f"pool_delta:{pid}", d1000 == pool_ref[pid]["arms"]["rgs_v3"]["delta_k1000"]
              and d200 == pool_ref[pid]["arms"]["rgs_v3"]["delta_k200"],
              {"delta_k1000": d1000, "delta_k200": d200})

    # ---- guards independent re-derivation (regret identity) ----
    id_jitter = np.array([int(hashlib.sha256(i.encode()).hexdigest()[:16], 16) / 2 ** 64 - 0.5 for i in ids_t])
    for tag, transform in [("round9", lambda s: np.round(s, 9)),
                           ("jitter_1e-10", lambda s: s + 1e-10 * id_jitter),
                           ("jitter_1e-12", lambda s: s + 1e-12 * id_jitter)]:
        sc = transform(test_scores["rgs_v3"])
        reg = min_winner_regrets(labels_t, sc, ids_t, perms)
        d = float(np.max(np.abs(reg - arm_regrets["rgs_v3"])))
        check(f"guard_regret_identity:{tag}", d == 0.0
              and summary["tie_robust_guards"][tag]["verdict_invariant"], {"max_diff": d})

    # ---- census independent (running-min over 256 resamples) ----
    census_ref = summary["cluster_resample_census"]
    deltas = []
    cand = perms[:, :16]
    import itertools
    for sampled in itertools.product(range(4), repeat=4):
        indices = np.concatenate([cluster_rows[i] for i in sampled])
        b_labels = labels_t[indices]
        oracle = float(b_labels.max())
        best_p, best_row = None, None
        for j in range(16):
            col = indices[cand[:, j]]
            p = prios["rgs_v3"][col]
            if best_p is None:
                best_p, best_row = p.copy(), col.copy()
            else:
                better = p < best_p
                best_p[better] = p[better]
                best_row[better] = col[better]
        rgs_mean = float((oracle - labels_t[best_row]).mean())
        rand_mean = float((oracle - b_labels[perms[:, 0]]).mean())
        deltas.append(rgs_mean - rand_mean)
    check("census", sum(1 for d in deltas if d >= 0) == census_ref["nonnegative"]
          and abs(min(deltas) - census_ref["min_delta"]) <= 1e-12
          and abs(max(deltas) - census_ref["max_delta"]) <= 1e-12,
          {"nonnegative": sum(1 for d in deltas if d >= 0), "min": min(deltas), "max": max(deltas)})

    n_fail = sum(1 for c in CHECKS if not c["pass"])
    out = {"round": 2, "pass": n_fail == 0, "n_checks": len(CHECKS), "n_fail": n_fail,
           "independent_streams": {"cluster": 20261282, "construct": 20261292},
           "verdicts_independent_streams": verdicts,
           "checks": CHECKS, "elapsed_seconds": float(time.time() - t0)}
    (ROOT / "results/verify_round2.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({"pass": out["pass"], "n_checks": len(CHECKS), "n_fail": n_fail,
                      "elapsed_seconds": out["elapsed_seconds"]}, indent=1), flush=True)
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())