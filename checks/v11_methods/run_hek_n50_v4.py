#!/usr/bin/env python3
"""HEK N50 v4 evaluation-precision amendment (frozen protocol hek_n50_v4_frozen_protocol.json).

ONLY change vs v3: BoN proposal algorithm seeds 200 -> 1000 (prefix-superset common
random numbers). All models/splits/scores are reused READ-ONLY from the frozen v3
artifacts. Before any K=1000 test computation, four identity audits reconstruct the
frozen v3 per-seed regrets, both bootstrap distributions, the dev gate prefix and the
pool diagnostic BITWISE from the frozen scores, proving the vectorized v4 estimator is
exactly the v3 estimator. Primary inference: 4-pool cluster bootstrap (seed 20261262,
paired with v3); secondary: construct bootstrap (seed 20261272). CPU only, no torch.
"""
import hashlib
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy import stats

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
V3 = TEAMS / "paper1_hek_n50_v3"
ROOT = TEAMS / "paper1_hek_n50_v4"
REPO = Path("/home/proxy-function-gap")
SEEDS = list(range(20261129, 20262129))          # 1000, prefix superset of v3
SEEDS_V3 = SEEDS[:200]                            # == range(20261129, 20261329)
SEED_SPLIT = 20261252
BOOT_CLUSTER_SEED = 20261262
BOOT_CONSTRUCT_SEED = 20261272
REPLICATES = 5000
SCORE_ARMS = ["blind_proxy", "onehot_ridge", "kmer_ridge", "cnn_trainonly",
              "ensemble_fallback", "ceiling_cnn_trainplusdev"]
PREFERENCE = ["ensemble_fallback", "onehot_ridge", "cnn_trainonly", "kmer_ridge", "blind_proxy"]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


# ---- literal v3 selection code (verbatim from run_hek_n50_v3.py; used for audits) ----

def order_for_seed(n, seed):
    return np.random.default_rng(seed).permutation(n)


def oracle_index(labels, ids):
    return sorted(range(len(labels)), key=lambda i: (-labels[i], ids[i], i))[0]


def choose(order, scores, ids, cap=16):
    return sorted(order[:cap], key=lambda i: (-scores[i], ids[i], int(i)))[0]


def selected_regrets(labels, scores, ids, perms, cap=16):
    oracle_value = labels[oracle_index(labels, ids)]
    regrets = np.empty(len(perms))
    for k, order in enumerate(perms):
        index = int(order[0]) if scores is None else choose(order, scores, ids, cap)
        regrets[k] = oracle_value - labels[index]
    return regrets


def tail_recall(labels, scores):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    proxy_top = set(np.argsort(-scores, kind="stable")[:k].tolist())
    true_top = set(np.argsort(-labels, kind="stable")[:k].tolist())
    return len(proxy_top & true_top) / k


def tie_aware_recall_ceiling(labels):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    cutoff = np.sort(labels)[::-1][k - 1]
    above = int((labels > cutoff).sum())
    tied = int((labels == cutoff).sum())
    need = k - above
    return (above + need * (need / tied)) / k


def sign_p(values, replicates):
    return min(1.0, 2 * min(((values >= 0).sum() + 1) / (replicates + 1),
                            ((values <= 0).sum() + 1) / (replicates + 1)))


# ---- vectorized estimator (regret-equivalent to the literal code; audited bitwise) ----

def priority_vector(scores, ids):
    order = sorted(range(len(ids)), key=lambda i: (-scores[i], ids[i], i))
    prio = np.empty(len(ids), dtype=np.int64)
    prio[order] = np.arange(len(ids), dtype=np.int64)
    return prio


def vec_regrets(labels, prio, perms, cap=16):
    oracle = float(labels.max())
    if prio is None:
        sel = perms[:, 0]
    else:
        cand = perms[:, :cap]
        sel = cand[np.arange(len(perms)), np.argmin(prio[cand], axis=1)]
    return oracle - labels[sel]


def run_bootstrap(unit, seed_boot, labels, cluster_rows, arm_prio, perms, replicates=REPLICATES):
    """arm_prio: {name: priority_vector or None for random}; returns {name: boot array}."""
    n_test = len(labels)
    cand = perms[:, :16]
    rows_k = np.arange(len(perms))
    rng = np.random.default_rng(seed_boot)
    boot = {n: np.empty(replicates) for n in arm_prio}
    n_units = len(cluster_rows) if unit == "cluster" else n_test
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
        for name, prio in arm_prio.items():
            if name == "random":
                continue
            win = orig[rows_k, np.argmin(prio[orig], axis=1)]
            boot[name][b] = (oracle - labels[win]).mean()
    return boot


def summarize(arm_regrets, boot, arm_names, replicates=REPLICATES):
    random_regret = float(arm_regrets["random"].mean())

    def arm_summary(n):
        reg = float(arm_regrets[n].mean())
        return {"mean_regret": reg,
                "relative_regret_reduction_pct": float(100 * (random_regret - reg) / random_regret),
                "regret_ci95": [float(x) for x in np.percentile(boot[n], [2.5, 97.5])]}

    def contrast(a, b):
        point = float(arm_regrets[b].mean() - arm_regrets[a].mean())
        dist = boot[b] - boot[a]
        ci = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
        p = float(sign_p(dist, replicates))
        return {"delta": point, "ci95": ci, "p": p,
                "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}

    contrasts = {f"{n}_minus_random": contrast("random", n) for n in arm_names if n != "random"}
    contrasts["rgs_v3_minus_blind_proxy"] = contrast("blind_proxy", "rgs_v3")
    contrasts["ensemble_fallback_minus_onehot_ridge"] = contrast("onehot_ridge", "ensemble_fallback")
    contrasts["cnn_trainonly_minus_onehot_ridge"] = contrast("onehot_ridge", "cnn_trainonly")
    return {"arms": {n: arm_summary(n) for n in arm_names}, "contrasts": contrasts}


def main():
    t0 = time.time()
    protocol_path = REPO / "checks/v11_methods/hek_n50_v4_frozen_protocol.json"
    protocol = json.loads(protocol_path.read_text())
    proto_dir = ROOT / "protocol"
    proto_dir.mkdir(parents=True, exist_ok=True)
    frozen_copy = proto_dir / "hek_n50_v4_frozen_protocol.json"
    if not frozen_copy.exists():
        frozen_copy.write_bytes(protocol_path.read_bytes())
    recorded = proto_dir / "hek_n50_v4_protocol_sha256.txt"
    digest = sha256(frozen_copy)
    if recorded.exists():
        assert recorded.read_text().strip() == digest, "protocol hash mismatch"
    else:
        recorded.write_text(digest + "\n")
    assert sha256(protocol_path) == digest
    run_dir = ROOT / "results"
    run_dir.mkdir(parents=True, exist_ok=True)
    if (run_dir / "summary.json").exists():
        raise RuntimeError("one-shot guard: v4 summary.json already exists; refusing re-evaluation")

    # ---- read-only input hash assertions ----
    input_hashes = {}
    for rel, expected in protocol["readonly_inputs"]["files"].items():
        actual = sha256(V3 / rel)
        assert actual == expected, f"read-only input hash mismatch: {rel}"
        input_hashes[rel] = actual
    print(f"INPUT hashes verified: {len(input_hashes)} files", flush=True)

    scores = pd.read_csv(V3 / "results/all_scores.tsv.gz", sep="\t", float_precision="round_trip")
    labels_frame = pd.read_csv(V3 / "surface/labels.tsv.gz", sep="\t", float_precision="round_trip")
    v3_summary = json.loads((V3 / "results/summary.json").read_text())
    v3_gate = json.loads((V3 / "results/gate_audit.json").read_text())
    v3_diag = json.loads((V3 / "results/pool_heterogeneity_diagnostic.json").read_text())
    assert len(scores) == 65536 and len(labels_frame) == 65536
    assert scores["id"].tolist() == labels_frame["sequence_id"].tolist()
    assert scores["cluster"].tolist() == labels_frame["pool_id"].tolist()
    assert float(np.max(np.abs(scores["label"].to_numpy() - labels_frame["measured_rl"].to_numpy()))) == 0.0

    # ---- split recomputation (identical scheme/seed to v1/v2/v3) ----
    clusters_sorted = sorted(scores["cluster"].unique(),
                             key=lambda c: hashlib.sha256(f"{SEED_SPLIT}:{c}".encode()).hexdigest())
    train_clusters = clusters_sorted[:8]
    dev_clusters = clusters_sorted[8:12]
    test_clusters = clusters_sorted[12:]
    assert sorted(train_clusters) == sorted(protocol["split"]["train_pools_expected"])
    assert sorted(dev_clusters) == sorted(protocol["split"]["dev_pools_expected"])
    assert sorted(test_clusters) == sorted(protocol["split"]["test_pools_expected"])
    split_recomputed = np.where(scores["cluster"].isin(set(train_clusters)), "train",
                                np.where(scores["cluster"].isin(set(dev_clusters)), "dev", "test"))
    assert (split_recomputed == scores["split"].to_numpy()).all()

    test = scores.loc[scores["split"] == "test"]
    dev = scores.loc[scores["split"] == "dev"]
    labels_t = test["label"].to_numpy(dtype=float)
    ids_t = test["id"].astype(str).tolist()
    clusters_t = test["cluster"].tolist()
    labels_d = dev["label"].to_numpy(dtype=float)
    ids_d = dev["id"].astype(str).tolist()
    n_test = len(labels_t)
    assert n_test == 16384 and len(labels_d) == 16384
    cluster_list = sorted(set(clusters_t))
    cluster_rows = [np.asarray([i for i, c in enumerate(clusters_t) if c == cl], dtype=int)
                    for cl in cluster_list]
    assert v3_summary["gate"]["selected_arm"] == "cnn_trainonly"

    perms_test = np.stack([order_for_seed(n_test, s) for s in SEEDS])
    perms_dev = np.stack([order_for_seed(len(labels_d), s) for s in SEEDS])
    print(f"PERMS generated: {perms_test.shape}, elapsed={time.time() - t0:.1f}s", flush=True)

    test_scores = {n: test[n].to_numpy(dtype=float) for n in SCORE_ARMS}
    test_scores["rgs_v3"] = test_scores["cnn_trainonly"]  # v3 frozen gate arm (audits A/B/D)
    arm_names = ["random", "blind_proxy", "onehot_ridge", "kmer_ridge", "cnn_trainonly",
                 "ensemble_fallback", "rgs_v3", "ceiling_cnn_trainplusdev"]

    # ---- Audit A: literal v3 per-seed test regrets, bitwise vs frozen npz ----
    frozen_regrets = np.load(V3 / "results/test_arm_regrets.npz")
    perms_v3_list = list(perms_test[:200])
    audit_a = {}
    for name in arm_names:
        sc = None if name == "random" else test_scores[name]
        rebuilt = selected_regrets(labels_t, sc, ids_t, perms_v3_list)
        diff = float(np.max(np.abs(rebuilt - frozen_regrets[name])))
        audit_a[name] = {"max_abs_diff": diff, "pass": bool(diff == 0.0)}
    assert all(a["pass"] for a in audit_a.values()), f"audit A failed: {audit_a}"
    print("AUDIT A pass: v3 per-seed test regrets rebuilt bitwise (8 arms x 200 seeds)", flush=True)

    # ---- Audit B: vectorized bootstrap at K=200, bitwise vs frozen bootstrap npz ----
    prio_v3 = {n: (None if n == "random" else priority_vector(test_scores[n], ids_t)) for n in arm_names}
    audit_b = {}
    for unit, seed_boot, fname in [("cluster", BOOT_CLUSTER_SEED, "bootstrap_cluster.npz"),
                                   ("construct", BOOT_CONSTRUCT_SEED, "bootstrap_construct.npz")]:
        boot200 = run_bootstrap(unit, seed_boot, labels_t, cluster_rows, prio_v3, perms_test[:200])
        frozen_boot = np.load(V3 / "results" / fname)
        diffs = {n: float(np.max(np.abs(boot200[n] - frozen_boot[n]))) for n in arm_names}
        audit_b[unit] = {"max_abs_diff_per_arm": diffs, "pass": bool(all(d == 0.0 for d in diffs.values()))}
        assert audit_b[unit]["pass"], f"audit B failed: {audit_b[unit]}"
        print(f"AUDIT B pass ({unit}): v3 bootstrap distribution rebuilt bitwise (5000 reps x 8 arms)", flush=True)

    # ---- Audit C: 200-seed dev gate prefix, bitwise vs frozen gate_audit ----
    dev_scores = {n: dev[n].to_numpy(dtype=float) for n in PREFERENCE}
    perms_dev_v3 = list(perms_dev[:200])
    random_dev_200 = float(selected_regrets(labels_d, None, ids_d, perms_dev_v3).mean())
    audit_c = {"random": {"rebuilt": random_dev_200, "frozen": v3_gate["dev_random_regret"],
                          "max_abs_diff": abs(random_dev_200 - v3_gate["dev_random_regret"])}}
    for name in PREFERENCE:
        reg = float(selected_regrets(labels_d, dev_scores[name], ids_d, perms_dev_v3).mean())
        frozen = v3_gate["arms"][name]["dev_regret"]
        audit_c[name] = {"rebuilt": reg, "frozen": frozen, "max_abs_diff": abs(reg - frozen)}
    audit_c["pass"] = bool(all(a["max_abs_diff"] == 0.0 for k, a in audit_c.items() if k != "pass"))
    assert audit_c["pass"], f"audit C failed: {audit_c}"
    print("AUDIT C pass: v3 dev gate prefix rebuilt bitwise", flush=True)

    # ---- Audit D: within-pool BoN-16 at K=200, bitwise vs frozen pool diagnostic ----
    audit_d = {}
    pool_perms_v3 = {}
    for pid, g in test.groupby("cluster"):
        lab = g["label"].to_numpy(dtype=float)
        pid_ids = g["id"].astype(str).tolist()
        pool_perms_v3[pid] = [order_for_seed(len(lab), s) for s in SEEDS_V3]
        rand_reg = float(selected_regrets(lab, None, pid_ids, pool_perms_v3[pid]).mean())
        frozen_pool = v3_diag["pools"][pid]
        diffs = {"random": abs(rand_reg - frozen_pool["random_bon1_regret"])}
        for name in SCORE_ARMS:
            reg = float(selected_regrets(lab, g[name].to_numpy(dtype=float), pid_ids, pool_perms_v3[pid]).mean())
            diffs[name] = abs(reg - frozen_pool["arms"][name]["bon16_regret"])
        audit_d[pid] = {"max_abs_diff_per_arm": diffs, "pass": bool(all(d == 0.0 for d in diffs.values()))}
    assert all(a["pass"] for a in audit_d.values()), f"audit D failed: {audit_d}"
    print("AUDIT D pass: v3 pool diagnostic rebuilt bitwise (4 pools x 7 arms x 200 seeds)", flush=True)
    dump_json({"A_per_seed_regrets": audit_a, "B_bootstrap": audit_b, "C_gate_prefix": audit_c,
               "D_pool_diagnostic": audit_d,
               "all_pass": True, "input_hashes": input_hashes,
               "note": "all audits use only frozen v3 quantities; run BEFORE any K=1000 test computation"},
              run_dir / "identity_audits.json")

    # ---- dev gate at K=1000 (rule unchanged), frozen before any v4 test computation ----
    prio_dev = {n: priority_vector(dev_scores[n], ids_d) for n in PREFERENCE}
    random_dev = float(vec_regrets(labels_d, None, perms_dev).mean())
    dev_audit = {}
    for name in PREFERENCE:
        reg = float(vec_regrets(labels_d, prio_dev[name], perms_dev).mean())
        dev_audit[name] = {"dev_regret": reg,
                           "dev_rel_reduction_pct": float(100 * (random_dev - reg) / random_dev),
                           "dev_tail_recall": float(tail_recall(labels_d, dev_scores[name])),
                           "dev_spearman": float(stats.spearmanr(dev_scores[name], labels_d).statistic),
                           "dev_score_std": float(np.std(dev_scores[name]))}
    best_regret = min(a["dev_regret"] for a in dev_audit.values())
    tied = [n for n in PREFERENCE if abs(dev_audit[n]["dev_regret"] - best_regret) <= 1e-12]
    gate_arm = tied[0]
    gate = {"selected_arm": gate_arm, "K": 1000, "dev_random_regret": random_dev, "arms": dev_audit,
            "prefix_200_audit": audit_c, "v3_selected_arm": v3_summary["gate"]["selected_arm"],
            "selection_unchanged": bool(gate_arm == v3_summary["gate"]["selected_arm"]),
            "frozen_before_test": True}
    dump_json(gate, run_dir / "gate_audit.json")
    print(f"GATE (K=1000): {gate_arm} (unchanged={gate['selection_unchanged']}), "
          f"dev_regrets={ {n: round(a['dev_regret'], 4) for n, a in dev_audit.items()} }", flush=True)

    # ---- exchangeability precondition (train+dev labels; must reproduce v3) ----
    td = scores.loc[scores["split"].isin(["train", "dev"])]
    kw = stats.kruskal(*[g["label"].to_numpy() for _, g in td.groupby("cluster")])
    exchangeability = {"kruskal_H": float(kw.statistic), "p": float(kw.pvalue),
                       "n_pools": int(td["cluster"].nunique())}
    assert abs(exchangeability["kruskal_H"] - v3_summary["exchangeability_train_dev"]["kruskal_H"]) <= 1e-9
    assert abs(exchangeability["p"] - v3_summary["exchangeability_train_dev"]["p"]) <= 1e-9

    # ---- K=1000 frozen-test evaluation (single evaluation) ----
    test_scores["rgs_v3"] = test_scores[gate_arm]
    prio = {n: (None if n == "random" else priority_vector(test_scores[n], ids_t)) for n in arm_names}
    arm_regrets = {n: vec_regrets(labels_t, prio[n], perms_test) for n in arm_names}
    np.savez(run_dir / "test_arm_regrets_k1000.npz", **arm_regrets)
    random_regret = float(arm_regrets["random"].mean())
    print(f"TEST K=1000: random_regret={random_regret:.6f} elapsed={time.time() - t0:.1f}s", flush=True)

    boot_cluster = run_bootstrap("cluster", BOOT_CLUSTER_SEED, labels_t, cluster_rows, prio, perms_test)
    boot_construct = run_bootstrap("construct", BOOT_CONSTRUCT_SEED, labels_t, cluster_rows, prio, perms_test)
    np.savez(run_dir / "bootstrap_cluster.npz", **boot_cluster)
    np.savez(run_dir / "bootstrap_construct.npz", **boot_construct)
    print(f"BOOTSTRAP done (2 x {REPLICATES} reps x 8 arms x 1000 seeds), elapsed={time.time() - t0:.1f}s", flush=True)

    primary = summarize(arm_regrets, boot_cluster, arm_names)
    secondary = summarize(arm_regrets, boot_construct, arm_names)
    rgs_primary = primary["contrasts"]["rgs_v3_minus_random"]
    rgs_secondary = secondary["contrasts"]["rgs_v3_minus_random"]
    if rgs_primary["significant"] and rgs_primary["delta"] < 0:
        verdict = "success_precision_repair"
    elif rgs_secondary["significant"] and rgs_secondary["delta"] < 0:
        verdict = "partial_assumption_dependent"
    else:
        verdict = "null_boundary"

    # ---- tie-robust guards: round9 + sha256(id)-keyed jitter 1e-10 / 1e-12 ----
    id_jitter = np.array([int(hashlib.sha256(i.encode()).hexdigest()[:16], 16) / 2 ** 64 - 0.5
                          for i in ids_t])
    guards = {}
    for tag, transform in [("round9", lambda s: np.round(s, 9)),
                           ("jitter_1e-10", lambda s: s + 1e-10 * id_jitter),
                           ("jitter_1e-12", lambda s: s + 1e-12 * id_jitter)]:
        g_prio = {"random": None}
        g_regrets = {"random": arm_regrets["random"]}
        max_diffs = {"random": 0.0}
        for n in arm_names:
            if n == "random":
                continue
            sc = transform(test_scores[n])
            g_prio[n] = priority_vector(sc, ids_t)
            g_regrets[n] = vec_regrets(labels_t, g_prio[n], perms_test)
            max_diffs[n] = float(np.max(np.abs(g_regrets[n] - arm_regrets[n])))
        g_boot = run_bootstrap("cluster", BOOT_CLUSTER_SEED, labels_t, cluster_rows, g_prio, perms_test)
        g_summary = summarize(g_regrets, g_boot, arm_names)
        g_contrast = g_summary["contrasts"]["rgs_v3_minus_random"]
        guards[tag] = {"max_per_seed_regret_diff_per_arm": max_diffs,
                       "rgs_primary_delta": g_contrast["delta"], "rgs_primary_ci95": g_contrast["ci95"],
                       "rgs_primary_p": g_contrast["p"], "rgs_primary_significant": g_contrast["significant"],
                       "verdict_invariant": bool(g_contrast["significant"] == rgs_primary["significant"])}
        print(f"GUARD {tag}: max_diff={max(max_diffs.values()):.3e} significant={g_contrast['significant']} "
              f"invariant={guards[tag]['verdict_invariant']}", flush=True)
    dump_json(guards, run_dir / "tie_robust_guards.json")

    # ---- per-pool seed-averaged deltas (v3 diagnostic convention) at K=200 / K=1000 ----
    per_pool = {}
    for pid, g in test.groupby("cluster"):
        lab = g["label"].to_numpy(dtype=float)
        pid_ids = g["id"].astype(str).tolist()
        pool_perms = np.stack([order_for_seed(len(lab), s) for s in SEEDS])
        p_prio = {n: (None if n == "random" else priority_vector(g[n].to_numpy(dtype=float), pid_ids))
                  for n in arm_names if n != "rgs_v3"}
        p_prio["rgs_v3"] = p_prio[gate_arm]
        p_reg = {n: vec_regrets(lab, p_prio[n], pool_perms) for n in arm_names}
        rand200 = float(p_reg["random"][:200].mean())
        rand1000 = float(p_reg["random"].mean())
        entry = {"n": len(lab), "random_bon1_regret_k200": rand200, "random_bon1_regret_k1000": rand1000,
                 "arms": {}}
        for n in arm_names:
            if n == "random":
                continue
            r200 = float(p_reg[n][:200].mean())
            r1000 = float(p_reg[n].mean())
            entry["arms"][n] = {
                "bon16_regret_k200": r200, "bon16_regret_k1000": r1000,
                "delta_k200": float(r200 - rand200), "delta_k1000": float(r1000 - rand1000),
                "rel_reduction_pct_k200": float(100 * (rand200 - r200) / rand200),
                "rel_reduction_pct_k1000": float(100 * (rand1000 - r1000) / rand1000)}
        per_pool[pid] = entry
    p4_deltas = [per_pool[p]["arms"]["rgs_v3"]["delta_k1000"] for p in sorted(per_pool)]
    dump_json(per_pool, run_dir / "pool_deltas_k1000.json")

    # ---- exhaustive 4^4 = 256 ordered cluster-resample sign census (K=1000) ----
    census = {"total": 0, "nonnegative": 0, "deltas": []}
    for sampled in itertools.product(range(len(cluster_list)), repeat=len(cluster_list)):
        indices = np.concatenate([cluster_rows[i] for i in sampled])
        b_labels = labels_t[indices]
        oracle = float(b_labels.max())
        cand = perms_test[:, :16]
        orig = indices[cand]
        rows_k = np.arange(len(perms_test))
        win_rgs = orig[rows_k, np.argmin(prio["rgs_v3"][orig], axis=1)]
        rgs_mean = float((oracle - labels_t[win_rgs]).mean())
        rand_mean = float((oracle - b_labels[perms_test[:, 0]]).mean())
        delta = rgs_mean - rand_mean
        census["total"] += 1
        census["nonnegative"] += int(delta >= 0)
        census["deltas"].append(delta)
    census["min_delta"] = float(min(census["deltas"]))
    census["max_delta"] = float(max(census["deltas"]))
    census["sign_p_floor_if_all_negative"] = float(2 * 1 / (REPLICATES + 1))
    del census["deltas"]
    dump_json(census, run_dir / "cluster_resample_census.json")
    print(f"CENSUS: {census['nonnegative']}/{census['total']} resamples with delta>=0, "
          f"range [{census['min_delta']:.4f}, {census['max_delta']:.4f}]", flush=True)

    # ---- budget sweep (descriptive, K=1000) ----
    budget = {}
    oracle_value = float(labels_t.max())
    for cap in (1, 4, 16, 64):
        sel = vec_regrets(labels_t, prio["rgs_v3"], perms_test, cap=cap)
        oracle_b = oracle_value - labels_t[perms_test[:, :cap]].max(axis=1)
        budget[str(cap)] = {"rgs_v3_mean_regret": float(sel.mean()),
                            "rgs_v3_rel_reduction_pct": float(100 * (random_regret - sel.mean()) / random_regret),
                            "oracle_B_mean_regret": float(oracle_b.mean()),
                            "oracle_B_rel_reduction_pct": float(100 * (random_regret - oracle_b.mean()) / random_regret)}

    # ---- SE / CI / p evolution v3(200) -> v4(1000) ----
    delta_seeds = arm_regrets["rgs_v3"] - arm_regrets["random"]
    sd200 = float(np.std(delta_seeds[:200], ddof=1))
    sd1000 = float(np.std(delta_seeds, ddof=1))
    se200 = sd200 / np.sqrt(200)
    se1000 = sd1000 / np.sqrt(1000)
    v3_rgs_primary = v3_summary["primary_cluster_bootstrap"]["contrasts"]["rgs_v3_minus_random"]
    v3_rgs_secondary = v3_summary["secondary_construct_bootstrap"]["contrasts"]["rgs_v3_minus_random"]
    evolution = {
        "K200": {"delta": float(arm_regrets["rgs_v3"][:200].mean() - arm_regrets["random"][:200].mean()),
                 "per_seed_sd": sd200, "per_seed_SE": float(se200),
                 "primary_ci95": v3_rgs_primary["ci95"], "primary_p": v3_rgs_primary["p"],
                 "primary_significant": v3_rgs_primary["significant"],
                 "secondary_p": v3_rgs_secondary["p"], "verdict": v3_summary["verdict"]},
        "K1000": {"delta": rgs_primary["delta"], "per_seed_sd": sd1000, "per_seed_SE": float(se1000),
                  "primary_ci95": rgs_primary["ci95"], "primary_p": rgs_primary["p"],
                  "primary_significant": rgs_primary["significant"],
                  "secondary_p": rgs_secondary["p"], "verdict": verdict},
        "SE_ratio_200_over_1000": float(se200 / se1000),
        "sqrt5_expected": float(np.sqrt(5)),
        "paired_note": "v4 seeds are a prefix superset of v3 seeds and bootstrap resampling seeds are identical; the K200 delta recomputed here equals the frozen v3 delta bitwise (audit A)",
    }
    assert evolution["K200"]["delta"] == v3_rgs_primary["delta"]

    predictions = {
        "P1_SE_scaling": {"se1000": float(se1000), "interval": [0.11, 0.17],
                          "ratio": float(se200 / se1000), "ratio_interval": [1.9, 2.6],
                          "met": bool(0.11 <= se1000 <= 0.17 and 1.9 <= se200 / se1000 <= 2.6)},
        "P2_gate_unchanged": {"gate_arm": gate_arm, "met": bool(gate_arm == "cnn_trainonly")},
        "P3_primary_significant": {"met": bool(verdict == "success_precision_repair")},
        "P4_all_pool_deltas_negative": {"deltas_k1000": p4_deltas,
                                        "met": bool(all(d < 0 for d in p4_deltas))},
    }

    tie_ceiling = float(tie_aware_recall_ceiling(labels_t))
    test_spearman = {n: float(stats.spearmanr(test_scores[n], labels_t).statistic)
                     for n in arm_names if n != "random"}
    summary = {"analysis_id": protocol["analysis_id"], "protocol_sha256": digest,
               "surface": protocol["surface"],
               "amendment_class": protocol["amendment_class"],
               "amendment_disclosure": protocol["amendment_disclosure"],
               "K": 1000, "algorithm_seeds": {"start": SEEDS[0], "stop_exclusive": SEEDS[-1] + 1,
                                              "prefix_superset_of_v3": True},
               "readonly_input_hashes": input_hashes,
               "identity_audits_all_pass": True,
               "gate": gate, "exchangeability_train_dev": exchangeability,
               "test_constructs": n_test, "test_clusters": len(cluster_list),
               "tie_aware_recall_ceiling_test": tie_ceiling,
               "test_spearman": test_spearman,
               "primary_cluster_bootstrap": primary, "secondary_construct_bootstrap": secondary,
               "tie_robust_guards": guards,
               "per_pool_deltas": per_pool,
               "cluster_resample_census": census,
               "budget_sweep_descriptive": budget,
               "evolution_v3_to_v4": evolution,
               "predictions": predictions,
               "verdict": verdict,
               "compute": {"device": "cpu", "torch_used": False,
                           "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__},
               "elapsed_seconds": float(time.time() - t0),
               "negative_results_retained": True}
    dump_json(summary, run_dir / "summary.json")
    print(json.dumps({"verdict": verdict, "gate_arm": gate_arm,
                      "rgs_primary": rgs_primary, "rgs_secondary": rgs_secondary,
                      "rgs_rel_pct": primary["arms"]["rgs_v3"]["relative_regret_reduction_pct"],
                      "evolution": evolution, "predictions": predictions,
                      "elapsed_seconds": time.time() - t0}, indent=1), flush=True)


if __name__ == "__main__":
    sys.exit(main())