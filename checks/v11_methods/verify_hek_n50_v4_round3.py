#!/usr/bin/env python3
"""HEK N50 v4 verification round 3: third implementation path + third streams.

Differences from main run and round 2:
- BoN winner via heapq.nsmallest(1, ...) per seed (main: priority+argmin; R2: min()).
- Bootstrap selection via argsort + take_along_axis (main: argmin; R2: running-min).
- Independent bootstrap streams: cluster 20261283 / construct 20261293;
  same-stream bitwise reconstruction also performed.
- Quantiles via independent sorted-list interpolation a*(1-t)+b*t (tolerance 1e-12
  vs the frozen numpy-percentile values); sign-p via independent Python counting.
- round9 guard re-derived with Python round() per element (main/R2: np.round).
- Deterministic rebuild of the summary numeric core from the saved npz arrays.
"""
import hashlib
import heapq
import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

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


def heap_winner_regrets(labels, scores, ids, perms, cap=16):
    oracle = float(max(labels.tolist()))
    out = np.empty(len(perms))
    if scores is None:
        for k, order in enumerate(perms):
            out[k] = oracle - labels[int(order[0])]
        return out
    sc = scores.tolist()
    for k, order in enumerate(perms):
        cand = order[:cap].tolist()
        win = heapq.nsmallest(1, cand, key=lambda i: (-sc[i], ids[i], i))[0]
        out[k] = oracle - labels[win]
    return out


def argsort_boot(unit, seed_boot, labels, cluster_rows, prios, perms, replicates=REPLICATES):
    """Third bootstrap vectorization: argsort candidates by priority, take first."""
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
        orig = indices[cand]
        for name, prio in prios.items():
            if name == "random":
                continue
            order = np.argsort(prio[orig], axis=1, kind="stable")
            win = np.take_along_axis(orig, order[:, :1], axis=1)[:, 0]
            boot[name][b] = (oracle - labels[win]).mean()
    return boot


def r3_percentile(values, q):
    s = sorted(values.tolist())
    n = len(s)
    h = (q / 100.0) * (n - 1)
    lo = int(math.floor(h))
    hi = min(lo + 1, n - 1)
    t = h - lo
    return s[lo] * (1.0 - t) + s[hi] * t


def r3_sign_p(values, replicates):
    ge = sum(1 for v in values.tolist() if v >= 0)
    le = sum(1 for v in values.tolist() if v <= 0)
    return min(1.0, 2 * min((ge + 1) / (replicates + 1), (le + 1) / (replicates + 1)))


def r3_contrast(boot, a, b, arm_regrets):
    point = float(arm_regrets[b].mean() - arm_regrets[a].mean())
    dist = boot[b] - boot[a]
    ci = [r3_percentile(dist, 2.5), r3_percentile(dist, 97.5)]
    p = r3_sign_p(dist, REPLICATES)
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
    main_regrets = np.load(ROOT / "results/test_arm_regrets_k1000.npz")
    arm_regrets = {n: main_regrets[n] for n in ARM_NAMES}

    # ---- third-path per-seed regrets (heapq), bitwise vs main npz ----
    for name in ARM_NAMES:
        sc = None if name == "random" else test_scores[name]
        rebuilt = heap_winner_regrets(labels_t, sc, ids_t, perms)
        d = float(np.max(np.abs(rebuilt - main_regrets[name])))
        check(f"heap_per_seed_regrets:{name}", d == 0.0, {"max_diff": d})
    print(f"heapq per-seed regrets verified, elapsed={time.time() - t0:.1f}s", flush=True)

    # priority via a third route: rank by counting strictly-smaller keys
    prios = {"random": None}
    for name in ARM_NAMES:
        if name == "random":
            continue
        sc = test_scores[name]
        keys = [(-float(sc[i]), ids_t[i], i) for i in range(len(ids_t))]
        order = sorted(range(len(ids_t)), key=keys.__getitem__)
        prio = np.empty(len(ids_t), dtype=np.int64)
        prio[order] = np.arange(len(ids_t), dtype=np.int64)
        prios[name] = prio

    # ---- same-stream bitwise reconstruction of v4 bootstrap npz (argsort path) ----
    for unit, seed_boot, fname in [("cluster", 20261262, "bootstrap_cluster.npz"),
                                   ("construct", 20261272, "bootstrap_construct.npz")]:
        boot = argsort_boot(unit, seed_boot, labels_t, cluster_rows, prios, perms)
        frozen = np.load(ROOT / "results" / fname)
        diffs = {n: float(np.max(np.abs(boot[n] - frozen[n]))) for n in ARM_NAMES}
        check(f"same_stream_bootstrap_bitwise:{unit}", all(d == 0.0 for d in diffs.values()), diffs)
        print(f"same-stream {unit} argsort bootstrap bitwise verified, elapsed={time.time() - t0:.1f}s", flush=True)

    # ---- third streams: verdicts must match ----
    for unit, seed_boot in [("cluster", 20261283), ("construct", 20261293)]:
        boot = argsort_boot(unit, seed_boot, labels_t, cluster_rows, prios, perms)
        np.savez(ROOT / "results" / f"verify_round3_bootstrap_{unit}.npz", **boot)
        ref = summary["primary_cluster_bootstrap" if unit == "cluster" else "secondary_construct_bootstrap"]
        c = r3_contrast(boot, "random", "rgs_v3", arm_regrets)
        ref_c = ref["contrasts"]["rgs_v3_minus_random"]
        check(f"third_stream_verdict:{unit}",
              c["significant"] == ref_c["significant"] and c["delta"] == ref_c["delta"],
              {"delta": c["delta"], "ci95": c["ci95"], "p": c["p"], "significant": c["significant"]})
        for n in ARM_NAMES:
            if n == "random":
                continue
            cn = r3_contrast(boot, "random", n, arm_regrets)
            rn = ref["contrasts"][f"{n}_minus_random"]
            check(f"third_stream_arm_verdict:{unit}:{n}", cn["significant"] == rn["significant"],
                  {"p": cn["p"], "significant": cn["significant"]})
        print(f"third-stream {unit} (seed {seed_boot}) done, elapsed={time.time() - t0:.1f}s", flush=True)

    # ---- deterministic rebuild of summary numeric core from saved npz ----
    frozen_cluster = np.load(ROOT / "results/bootstrap_cluster.npz")
    frozen_construct = np.load(ROOT / "results/bootstrap_construct.npz")
    random_regret = float(arm_regrets["random"].mean())
    for tag, boot, section in [("primary", frozen_cluster, "primary_cluster_bootstrap"),
                               ("secondary", frozen_construct, "secondary_construct_bootstrap")]:
        ref = summary[section]
        for n in ARM_NAMES:
            reg = float(arm_regrets[n].mean())
            arm_ref = ref["arms"][n]
            ci = [r3_percentile(boot[n], 2.5), r3_percentile(boot[n], 97.5)]
            check(f"rebuild_arm:{tag}:{n}",
                  reg == arm_ref["mean_regret"]
                  and float(100 * (random_regret - reg) / random_regret) == arm_ref["relative_regret_reduction_pct"]
                  and all(abs(a - b) <= 1e-12 for a, b in zip(ci, arm_ref["regret_ci95"])),
                  {"mean_regret": reg, "ci95": ci})
        for cname, cref in ref["contrasts"].items():
            a, b = cname.split("_minus_")
            c = r3_contrast(boot, b, a, arm_regrets)
            check(f"rebuild_contrast:{tag}:{cname}",
                  c["delta"] == cref["delta"] and c["p"] == cref["p"]
                  and c["significant"] == cref["significant"]
                  and all(abs(x - y) <= 1e-12 for x, y in zip(c["ci95"], cref["ci95"])),
                  {"delta": c["delta"], "ci95": c["ci95"], "p": c["p"]})

    # ---- evolution / predictions rebuild ----
    delta_seeds = arm_regrets["rgs_v3"] - arm_regrets["random"]
    ev = summary["evolution_v3_to_v4"]
    sd1000 = math.sqrt(sum((x - float(delta_seeds.mean())) ** 2 for x in delta_seeds.tolist()) / 999)
    check("rebuild_se1000", abs(sd1000 / math.sqrt(1000) - ev["K1000"]["per_seed_SE"]) <= 1e-12,
          {"se1000": sd1000 / math.sqrt(1000)})
    check("rebuild_P4", all(d < 0 for d in summary["predictions"]["P4_all_pool_deltas_negative"]["deltas_k1000"])
          == summary["predictions"]["P4_all_pool_deltas_negative"]["met"])

    # ---- guards re-derived with Python round() + independent jitter; full primary bootstrap ----
    id_jitter = np.array([int(hashlib.sha256(i.encode()).hexdigest()[:16], 16) / 2 ** 64 - 0.5 for i in ids_t])
    for tag, transform in [("round9", lambda s: np.array([round(float(x), 9) for x in s])),
                           ("jitter_1e-10", lambda s: s + 1e-10 * id_jitter),
                           ("jitter_1e-12", lambda s: s + 1e-12 * id_jitter)]:
        g_prios = {"random": None}
        g_regrets = {"random": arm_regrets["random"]}
        for n in ARM_NAMES:
            if n == "random":
                continue
            sc = transform(test_scores[n])
            reg = heap_winner_regrets(labels_t, sc, ids_t, perms)
            d = float(np.max(np.abs(reg - arm_regrets[n])))
            check(f"guard_regret_identity:{tag}:{n}", d == 0.0, {"max_diff": d})
            keys = [(-float(sc[i]), ids_t[i], i) for i in range(len(ids_t))]
            order = sorted(range(len(ids_t)), key=keys.__getitem__)
            prio = np.empty(len(ids_t), dtype=np.int64)
            prio[order] = np.arange(len(ids_t), dtype=np.int64)
            g_prios[n] = prio
            g_regrets[n] = reg
        g_boot = argsort_boot("cluster", 20261262, labels_t, cluster_rows, g_prios, perms)
        gc = r3_contrast(g_boot, "random", "rgs_v3", g_regrets)
        gref = summary["tie_robust_guards"][tag]
        check(f"guard_primary:{tag}",
              gc["significant"] == gref["rgs_primary_significant"]
              and gc["p"] == gref["rgs_primary_p"]
              and gc["delta"] == gref["rgs_primary_delta"]
              and all(abs(x - y) <= 1e-12 for x, y in zip(gc["ci95"], gref["rgs_primary_ci95"])),
              {"delta": gc["delta"], "ci95": gc["ci95"], "p": gc["p"], "significant": gc["significant"]})
        print(f"guard {tag} re-derived (full bootstrap), elapsed={time.time() - t0:.1f}s", flush=True)

    # ---- exchangeability recompute ----
    td = scores.loc[scores["split"].isin(["train", "dev"])]
    kw = stats.kruskal(*[g["label"].to_numpy() for _, g in td.groupby("cluster")])
    check("exchangeability", abs(float(kw.statistic) - summary["exchangeability_train_dev"]["kruskal_H"]) <= 1e-9
          and abs(float(kw.pvalue) - summary["exchangeability_train_dev"]["p"]) <= 1e-9,
          {"H": float(kw.statistic), "p": float(kw.pvalue)})

    n_fail = sum(1 for c in CHECKS if not c["pass"])
    out = {"round": 3, "pass": n_fail == 0, "n_checks": len(CHECKS), "n_fail": n_fail,
           "independent_streams": {"cluster": 20261283, "construct": 20261293},
           "checks": CHECKS, "elapsed_seconds": float(time.time() - t0)}
    (ROOT / "results/verify_round3.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({"pass": out["pass"], "n_checks": len(CHECKS), "n_fail": n_fail,
                      "elapsed_seconds": out["elapsed_seconds"]}, indent=1), flush=True)
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())