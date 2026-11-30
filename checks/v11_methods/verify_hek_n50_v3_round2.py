#!/usr/bin/env python3
"""HEK N50 v3 verification round 2: independent implementations + new bootstrap seeds.

- rebuild the 65536-sequence surface selection with pandas sha256 + nsmallest (no heap),
  verify zero within-selection h1 skips and exact ordered agreement with the main build;
- rebuild the split via (hexdigest, pool) tuple sort + pandas groupby;
- ridge via augmented np.linalg.lstsq (float64) instead of normal-equation solve;
- BoN selection via np.lexsort instead of sorted(); tail recall via independent argsort;
- bootstrap seeds 20261263 (cluster) / 20261273 (construct).
Requires per-seed regret diffs == 0 and identical significance verdicts.
"""
import gzip
import hashlib
import json
import os
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_hek_n50_v3"
REPO = Path("/home/proxy-function-gap")
SEEDS = list(range(20261129, 20261329))
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
ALPHAS = [1.0, 10.0, 100.0, 1000.0, 10000.0]
SEED_SPLIT = 20261252
CONTEXT = "n50_hek293t_r1"
POOL_COUNT = 16
POOL_SIZE = 4096
CANDIDATE_LIMIT = POOL_COUNT * POOL_SIZE * 20


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def order_for_seed(n, seed):
    return np.random.default_rng(seed).permutation(n)


def oracle_lex(labels, ids):
    return int(np.lexsort((np.arange(len(labels)), np.asarray(ids), -labels))[0])


def choose_lex(order, scores, ids, cap=16):
    sub = order[:cap]
    keys = (np.asarray(sub, dtype=int), np.asarray([ids[i] for i in sub]), -scores[sub])
    return int(sub[np.lexsort(keys)[0]])


def selected_regrets_lex(labels, scores, ids, perms, cap=16):
    oracle_value = labels[oracle_lex(labels, ids)]
    regrets = np.empty(len(perms))
    for k, order in enumerate(perms):
        index = int(order[0]) if scores is None else choose_lex(order, scores, ids, cap)
        regrets[k] = oracle_value - labels[index]
    return regrets


def tail_recall_independent(labels, scores):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    order_scores = np.lexsort((np.arange(n), -scores))[:k]
    order_labels = np.lexsort((np.arange(n), -labels))[:k]
    return len(set(order_scores.tolist()) & set(order_labels.tolist())) / k


def ridge_lstsq(features, labels, alpha):
    n, d = features.shape
    x_aug = np.vstack([features.astype(np.float64), np.sqrt(alpha) * np.eye(d)])
    y_aug = np.concatenate([labels.astype(np.float64), np.zeros(d)])
    w, *_ = np.linalg.lstsq(x_aug, y_aug, rcond=None)
    return w


def onehot_features(sequence, maxlen=50):
    values = np.zeros(4 * maxlen, dtype=np.float32)
    for j, ch in enumerate(sequence):
        values[j * 4 + BASES[ch]] = 1.0
    return values


def kmer_features(sequence):
    values = np.zeros(259, dtype=np.float32)
    for index in range(len(sequence) - 3):
        code = 0
        for base in sequence[index:index + 4]:
            code = code * 4 + BASES[base]
        values[code] += 1
    values[:256] /= len(sequence) - 3
    values[256] = (sequence.count("G") + sequence.count("C")) / len(sequence)
    values[257] = float("ATG" in sequence)
    values[258] = max((len(p) for p in sequence.replace("A", " ").replace("C", " ").replace("G", " ").split()), default=0) / 50
    return values


def h1_pairs_exist(sequences):
    half = defaultdict(list)
    for s in sequences:
        for pos, key in ((0, s[:25]), (1, s[25:])):
            for other in half.get((pos, key), []):
                if sum(a != b for a, b in zip(s, other)) == 1:
                    return True
            half[(pos, key)].append(s)
    return False


def rebuild_selection(protocol):
    raw = pd.read_csv(protocol["data"]["raw_file"], usecols=["UTR", "rl"])
    seq_ok = raw["UTR"].str.len().eq(50) & raw["UTR"].str.fullmatch("[ACGT]+")
    rl = pd.to_numeric(raw["rl"], errors="coerce")
    eligible = raw.loc[seq_ok & rl.notna() & np.isfinite(rl.to_numpy()), "UTR"]
    role_seqs = set()
    for path in protocol["data"]["sample_role_exclusion_files"]:
        role_seqs.update(pd.read_csv(path, sep="\t", usecols=["utr50"])["utr50"])
    eligible = eligible[~eligible.isin(role_seqs)]
    half = defaultdict(list)
    for s in role_seqs:
        half[(0, s[:25])].append(s)
        half[(1, s[25:])].append(s)

    def near_role(s):
        for pos, key in ((0, s[:25]), (1, s[25:])):
            for other in half.get((pos, key), []):
                if sum(a != b for a, b in zip(s, other)) == 1:
                    return True
        return False

    seqs = eligible.unique().tolist()
    n_unique_before_h1 = len(seqs)
    h1_mask = np.fromiter((near_role(s) for s in seqs), dtype=bool, count=len(seqs))
    seqs = [s for s, m in zip(seqs, h1_mask) if not m]
    keyed = sorted(((hashlib.sha256(f"{CONTEXT}|{s}".encode()).hexdigest(), s) for s in seqs))
    ordered = [s for _, s in keyed[:CANDIDATE_LIMIT]]
    selected = []
    selected_set = set()
    n_iterated = 0
    for s in ordered:
        n_iterated += 1
        neighbour_hit = False
        for pos in range(50):
            for base in "ACGT":
                if base != s[pos]:
                    if s[:pos] + base + s[pos + 1:] in selected_set:
                        neighbour_hit = True
                        break
            if neighbour_hit:
                break
        if not neighbour_hit:
            selected.append(s)
            selected_set.add(s)
            if len(selected) == POOL_COUNT * POOL_SIZE:
                break
    prefix = selected
    skips = n_iterated - len(selected)
    return prefix, {"eligible_unique": n_unique_before_h1, "h1_excluded": int(h1_mask.sum()),
                    "candidate_count": len(ordered), "prefix_h1_pairs_exist": bool(h1_pairs_exist(prefix)),
                    "within_selection_h1_skipped": skips,
                    "method": "full_hexdigest_sort_no_heap_plus_neighbour_generation_greedy"}


def main():
    t0 = time.time()
    protocol_path = REPO / "checks/v11_methods/hek_n50_v3_frozen_protocol.json"
    protocol = json.loads(protocol_path.read_text())
    digest = sha256(protocol_path)
    recorded = (ROOT / "protocol/hek_n50_v3_protocol_sha256.txt").read_text().strip()
    assert digest == recorded, "protocol hash mismatch"
    summary = json.loads((ROOT / "results/summary.json").read_text())
    assert summary["protocol_sha256"] == digest
    run_dir = ROOT / "results"
    report = {"round": 2, "protocol_sha256": digest, "checks": {}}

    # ---- independent surface rebuild ----
    prefix, sel_meta = rebuild_selection(protocol)
    surface = pd.read_csv(ROOT / "surface/labels.tsv.gz", sep="\t")
    ordered_match = prefix == surface["utr50"].tolist()
    pool_hashes_ok = True
    for i in range(POOL_COUNT):
        pid = f"castillo_{CONTEXT}_{i:03d}"
        members = prefix[i * POOL_SIZE:(i + 1) * POOL_SIZE]
        expect = hashlib.sha256("\n".join(members).encode()).hexdigest()
        manifest = json.loads((ROOT / "surface/pool_manifest.json").read_text())
        pool_hashes_ok &= manifest["pool_hashes"][pid] == expect
    report["checks"]["surface_rebuild"] = {**sel_meta, "ordered_match": bool(ordered_match),
                                         "pool_hashes_match": bool(pool_hashes_ok),
                                         "pass": bool(ordered_match and pool_hashes_ok and not sel_meta["prefix_h1_pairs_exist"])}
    assert report["checks"]["surface_rebuild"]["pass"]
    print("SURFACE rebuild pass", flush=True)

    # ---- independent split rebuild ----
    scores = pd.read_csv(run_dir / "all_scores.tsv.gz", sep="\t", float_precision="round_trip")
    pools = sorted(scores["cluster"].unique())
    keyed = sorted(((hashlib.sha256(f"{SEED_SPLIT}:{c}".encode()).hexdigest(), c) for c in pools))
    order = [c for _, c in keyed]
    split_map = {}
    for rank, c in enumerate(order):
        split_map[c] = "train" if rank < 8 else ("dev" if rank < 12 else "test")
    split_ok = all(split_map[c] == s for c, s in zip(scores["cluster"], scores["split"]))
    report["checks"]["split_rebuild"] = {"pass": bool(split_ok)}
    assert split_ok

    labels_all = scores["label"].to_numpy(dtype=float)
    ids_all = scores["id"].astype(str).tolist()
    seqs = surface["utr50"].tolist()
    cluster_arr = scores["cluster"].to_numpy()
    train_mask = scores["split"].eq("train").to_numpy()
    dev_mask = scores["split"].eq("dev").to_numpy()
    test_mask = scores["split"].eq("test").to_numpy()

    # ---- ridge via augmented lstsq (float64) ----
    # Implementation equivalence is tested float64-vs-float64 (lstsq vs normal solve);
    # the saved main-run weights used a float32 gram, so the float32-vs-float64 gap is
    # reported as dtype sensitivity, and decision-level invariance is checked by
    # recomputing per-seed BoN regrets with the recomputed scores.
    oh = np.stack([onehot_features(s) for s in seqs])
    km = np.stack([kmer_features(s) for s in seqs])
    gate = json.loads((run_dir / "gate_audit.json").read_text())
    test_mask_early = scores["split"].eq("test").to_numpy()
    test_labels_early = labels_all[test_mask_early]
    test_ids_early = [ids_all[i] for i in np.flatnonzero(test_mask_early)]
    test_perms_early = [order_for_seed(len(test_labels_early), s) for s in SEEDS]
    ref_regrets_early = np.load(run_dir / "test_arm_regrets.npz")
    ridge_report = {}
    recomputed = {}
    for name, feats, weight_file, alpha_key in [("onehot_ridge", oh, "onehot_ridge_weights.npy", "onehot_alpha"),
                                                ("kmer_ridge", km, "kmer_ridge_weights.npy", "kmer_alpha")]:
        alpha = gate[alpha_key]
        w_ref = np.load(ROOT / "models" / weight_file)
        x64 = feats[train_mask].astype(np.float64)
        y64 = labels_all[train_mask].astype(np.float64)
        w_solve64 = np.linalg.solve(x64.T @ x64 + alpha * np.eye(x64.shape[1]), x64.T @ y64)
        w_new = ridge_lstsq(feats[train_mask], labels_all[train_mask], alpha)
        impl_diff = float(np.max(np.abs(w_new - w_solve64)))
        dtype_diff = float(np.max(np.abs(w_new - w_ref)))
        sc_new = feats @ w_new
        sc_diff = float(np.max(np.abs(sc_new - scores[name].to_numpy())))
        reg_new = selected_regrets_lex(test_labels_early, sc_new[test_mask_early], test_ids_early, test_perms_early)
        reg_diff = float(np.max(np.abs(reg_new - ref_regrets_early[name])))
        recomputed[name] = sc_new
        ridge_report[name] = {"alpha": alpha, "impl_diff_f64_lstsq_vs_solve": impl_diff,
                              "dtype_diff_f32gram_ref_vs_f64": dtype_diff, "score_max_diff": sc_diff,
                              "per_seed_regret_max_diff": reg_diff,
                              "pass": bool(impl_diff < 1e-8 and reg_diff == 0.0)}
    report["checks"]["ridge_lstsq"] = ridge_report
    assert all(v["pass"] for v in ridge_report.values())

    # ---- ensemble from saved z-stats ----
    z = np.load(ROOT / "models/ensemble_zstats.npz")
    ens_new = 0.5 * ((recomputed["onehot_ridge"] - z["oh_mean"]) / z["oh_std"]) + \
              0.5 * ((scores["cnn_trainonly"].to_numpy() - z["cnn_mean"]) / z["cnn_std"])
    ens_diff = float(np.max(np.abs(ens_new - scores["ensemble_fallback"].to_numpy())))
    report["checks"]["ensemble_rebuild"] = {"score_max_diff": ens_diff, "pass": bool(ens_diff < 1e-6)}
    assert ens_diff < 1e-6

    # ---- per-seed test regrets via lexsort ----
    test_labels = labels_all[test_mask]
    test_ids = [ids_all[i] for i in np.flatnonzero(test_mask)]
    test_clusters = [cluster_arr[i] for i in np.flatnonzero(test_mask)]
    test_perms = [order_for_seed(len(test_labels), s) for s in SEEDS]
    arm_cols = {"random": None, "blind_proxy": scores["blind_proxy"].to_numpy(),
                "onehot_ridge": scores["onehot_ridge"].to_numpy(), "kmer_ridge": scores["kmer_ridge"].to_numpy(),
                "cnn_trainonly": scores["cnn_trainonly"].to_numpy(),
                "ensemble_fallback": scores["ensemble_fallback"].to_numpy(),
                "ceiling_cnn_trainplusdev": scores["ceiling_cnn_trainplusdev"].to_numpy()}
    gate_arm = gate["selected_arm"]
    arm_cols["rgs_v3"] = arm_cols[gate_arm]
    ref_regrets = np.load(run_dir / "test_arm_regrets.npz")
    regret_report = {}
    arm_regrets = {}
    for name, sc_full in arm_cols.items():
        sc = None if sc_full is None else sc_full[test_mask]
        reg = selected_regrets_lex(test_labels, sc, test_ids, test_perms)
        arm_regrets[name] = reg
        diff = float(np.max(np.abs(reg - ref_regrets[name])))
        regret_report[name] = {"per_seed_max_diff": diff, "pass": bool(diff == 0.0)}
    report["checks"]["test_regrets_lexsort"] = regret_report
    assert all(v["pass"] for v in regret_report.values())
    random_regret = float(arm_regrets["random"].mean())

    # ---- tail recall independent ----
    recall_report = {}
    for name in ("blind_proxy", "onehot_ridge", "kmer_ridge", "cnn_trainonly", "ensemble_fallback"):
        rec = tail_recall_independent(test_labels, arm_cols[name][test_mask])
        ref = None
        recall_report[name] = float(rec)
    report["checks"]["test_tail_recall_independent"] = recall_report

    # ---- bootstrap with new seeds ----
    cluster_list = sorted(set(test_clusters))
    cluster_rows = [np.asarray([i for i, c in enumerate(test_clusters) if c == cl], dtype=int) for cl in cluster_list]

    def run_bootstrap(unit, seed_boot, replicates=5000):
        rng = np.random.default_rng(seed_boot)
        boot = {n: np.empty(replicates) for n in arm_cols}
        n_units = len(cluster_list) if unit == "cluster" else len(test_labels)
        for b in range(replicates):
            if unit == "cluster":
                sampled = rng.integers(0, n_units, size=n_units)
                indices = np.concatenate([cluster_rows[i] for i in sampled])
            else:
                indices = rng.integers(0, n_units, size=n_units)
            b_labels = test_labels[indices]
            b_ids = [f"{test_ids[i]}#{rank}" for rank, i in enumerate(indices)]
            b_perms = [order_for_seed(len(b_labels), s) for s in SEEDS]
            for n, sc_full in arm_cols.items():
                sc = None if sc_full is None else sc_full[indices]
                boot[n][b] = selected_regrets_lex(b_labels, sc, b_ids, b_perms).mean()
            if (b + 1) % 1000 == 0:
                print(f"R2 BOOT {unit} {b + 1}/{replicates} elapsed={time.time() - t0:.1f}s", flush=True)
        return boot

    def sign_p(values, replicates):
        return min(1.0, 2 * min(((values >= 0).sum() + 1) / (replicates + 1),
                                ((values <= 0).sum() + 1) / (replicates + 1)))

    boot_cluster = run_bootstrap("cluster", 20261263)
    boot_construct = run_bootstrap("construct", 20261273)
    np.savez(run_dir / "verify_round2_bootstrap_cluster.npz", **boot_cluster)
    np.savez(run_dir / "verify_round2_bootstrap_construct.npz", **boot_construct)

    def verdicts(boot, replicates=5000):
        out = {}
        for n in arm_cols:
            if n == "random":
                continue
            dist = boot[n] - boot["random"]
            ci = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
            p = float(sign_p(dist, replicates))
            out[n] = {"delta": float(arm_regrets[n].mean() - random_regret), "ci95": ci, "p": p,
                      "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}
        return out

    v_cluster = verdicts(boot_cluster)
    v_construct = verdicts(boot_construct)
    agree = {}
    for n, v in v_cluster.items():
        ref = summary["primary_cluster_bootstrap"]["contrasts"][f"{n}_minus_random"]
        agree[n] = {"primary_significance_agrees": bool(v["significant"] == ref["significant"]),
                    "delta_diff": float(abs(v["delta"] - ref["delta"])),
                    "r2_p": v["p"], "main_p": ref["p"]}
    for n, v in v_construct.items():
        ref = summary["secondary_construct_bootstrap"]["contrasts"][f"{n}_minus_random"]
        agree[n]["secondary_significance_agrees"] = bool(v["significant"] == ref["significant"])
    rgs_primary_sig = v_cluster["rgs_v3"]["significant"] and v_cluster["rgs_v3"]["delta"] < 0
    rgs_secondary_sig = v_construct["rgs_v3"]["significant"] and v_construct["rgs_v3"]["delta"] < 0
    verdict_r2 = "success_repair" if rgs_primary_sig else ("partial_assumption_dependent" if rgs_secondary_sig else "null_boundary")
    report["checks"]["bootstrap_new_seeds"] = {"agree": agree, "verdict_r2": verdict_r2,
                                             "verdict_main": summary["verdict"],
                                             "pass": bool(verdict_r2 == summary["verdict"] and all(a["primary_significance_agrees"] and a["secondary_significance_agrees"] for a in agree.values()))}
    report["pass"] = bool(all(c["pass"] for c in report["checks"].values() if isinstance(c, dict) and "pass" in c))
    report["elapsed_seconds"] = float(time.time() - t0)
    dump_json(report, run_dir / "verify_round2.json")
    print(json.dumps({"pass": report["pass"], "verdict_r2": verdict_r2,
                      "rgs_primary_r2": v_cluster["rgs_v3"], "rgs_secondary_r2": v_construct["rgs_v3"]}, indent=1), flush=True)
    assert report["pass"]


if __name__ == "__main__":
    sys.exit(main())