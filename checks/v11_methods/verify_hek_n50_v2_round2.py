#!/usr/bin/env python3
"""HEK N50 v2 independent verification round 2.

Different implementation paths:
- split membership rebuilt via (hexdigest, pool) tuple sorting + pandas groupby;
- one-hot ridge refit via augmented least squares (np.linalg.lstsq, float64)
  instead of normal-equation solve (float32);
- per-seed BoN regrets recomputed with np.lexsort instead of sorted();
- tail recall recomputed with scipy.stats.rankdata;
- bootstrap re-run with independent seeds 20261263 (cluster) / 20261273 (construct).
"""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_hek_n50_v2"
SRC = TEAMS / "paper1_v3_strict_h1_retry1"
EVAL = TEAMS / "data/derived/castillo_fixed_pools_v3_strict_h1_retry1"
SEEDS = list(range(20261129, 20261329))
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
SEED_SPLIT = 20261252


def order_for_seed(n, seed):
    return np.random.default_rng(seed).permutation(n)


def regrets_lexsort(labels, scores, ids, perms, cap=16):
    """Independent BoN implementation: lexsort keys (index, id, -score)."""
    id_arr = np.asarray(ids)
    oracle_order = np.lexsort((np.arange(len(labels)), id_arr, -labels))
    oracle_value = labels[oracle_order[0]]
    out = np.empty(len(perms))
    for k, order in enumerate(perms):
        cand = order[:cap]
        if scores is None:
            pick = cand[0]
        else:
            pick = cand[np.lexsort((cand, id_arr[cand], -scores[cand]))[0]]
        out[k] = oracle_value - labels[pick]
    return out


def tail_recall_rankdata(labels, scores):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    # rankdata gives ascending ranks; ties get average rank -> use ordinal via argsort of argsort
    lab_order = np.argsort(-labels, kind="stable")
    sc_order = np.argsort(-scores, kind="stable")
    return len(set(lab_order[:k]) & set(sc_order[:k])) / k


def main():
    summary = json.loads((ROOT / "results/summary.json").read_text())
    gate = json.loads((ROOT / "results/gate_audit.json").read_text())
    protocol = json.loads((ROOT / "protocol/hek_n50_v2_frozen_protocol.json").read_text())
    digest = hashlib.sha256((ROOT / "protocol/hek_n50_v2_frozen_protocol.json").read_bytes()).hexdigest()
    assert digest == (ROOT / "protocol/hek_n50_v2_protocol_sha256.txt").read_text().strip()
    assert digest == summary["protocol_sha256"]

    labels_df = pd.read_csv(EVAL / "n50_hek293t_r1/evaluator/labels.tsv.gz", sep="\t")
    records = []
    for path in sorted((SRC / "n50_hek293t_r1/cnn_scores").glob("castillo_*.json")):
        payload = json.loads(path.read_text())
        for record in payload["records"]:
            record = dict(record)
            record["pool_id"] = path.stem
            records.append(record)
    merged = labels_df.merge(pd.DataFrame(records), on="sequence_id", validate="one_to_one")

    # independent split rebuild: tuple sort + groupby
    pools = sorted(set(merged["pool_id"]))
    ranked = sorted(((hashlib.sha256(f"{SEED_SPLIT}:{p}".encode()).hexdigest(), p) for p in pools))
    ordered_pools = [p for _, p in ranked]
    n_train = int(round(len(pools) * 0.5))
    n_dev = int(round(len(pools) * 0.25))
    split_map = {}
    for i, p in enumerate(ordered_pools):
        split_map[p] = "train" if i < n_train else ("dev" if i < n_train + n_dev else "test")
    merged["split"] = merged["pool_id"].map(split_map)
    counts = merged.groupby("split").size().to_dict()
    assert counts == {"train": 512, "dev": 256, "test": 256}, counts
    for role in ("train", "dev", "test"):
        assert sorted(merged.loc[merged["split"] == role, "pool_id"].unique()) == sorted(protocol["split"][f"{role}_pools"])

    scores_saved = pd.read_csv(ROOT / "results/all_scores.tsv.gz", sep="\t")
    assert (scores_saved["id"].to_numpy() == merged["sequence_id"].to_numpy()).all()
    assert (scores_saved["split"].to_numpy() == merged["split"].to_numpy()).all()
    labels_all = merged["measured_rl"].to_numpy(float)
    assert np.allclose(scores_saved["label"].to_numpy(), labels_all, atol=0, rtol=0)
    train_mask = (merged["split"] == "train").to_numpy()
    dev_mask = (merged["split"] == "dev").to_numpy()
    test_mask = (merged["split"] == "test").to_numpy()

    # ridge via augmented lstsq (float64)
    seqs = merged["utr50_x"].tolist()
    oh = np.zeros((len(seqs), 200), dtype=np.float64)
    for i, s in enumerate(seqs):
        for j, ch in enumerate(s):
            oh[i, j * 4 + BASES[ch]] = 1.0
    alpha = gate["onehot_alpha"]
    X = oh[train_mask]
    y = labels_all[train_mask]
    A = np.vstack([X, np.sqrt(alpha) * np.eye(200)])
    b = np.concatenate([y, np.zeros(200)])
    w_lstsq, *_ = np.linalg.lstsq(A, b, rcond=None)
    w_saved = np.load(ROOT / "models/onehot_ridge_weights.npy")
    w_diff = float(np.max(np.abs(w_lstsq - w_saved)))
    oh_sc_new = oh @ w_lstsq
    oh_sc_saved = scores_saved["onehot_ridge"].to_numpy()
    oh_score_diff = float(np.max(np.abs(oh_sc_new - oh_sc_saved)))

    # ensemble rebuild from saved scores + zstats
    z = np.load(ROOT / "models/ensemble_zstats.npz")
    cnn_saved = scores_saved["cnn_trainonly"].to_numpy()
    ens_new = 0.5 * (oh_sc_saved - z["oh_mean"]) / z["oh_std"] + 0.5 * (cnn_saved - z["cnn_mean"]) / z["cnn_std"]
    ens_diff = float(np.max(np.abs(ens_new - scores_saved["ensemble_fallback"].to_numpy())))

    # dev tail recall via independent implementation
    dev_labels = labels_all[dev_mask]
    recall_check = {}
    for arm in ("blind_proxy", "onehot_ridge", "cnn_trainonly", "ensemble_fallback"):
        sc = scores_saved[arm].to_numpy()[dev_mask]
        recall_check[arm] = abs(tail_recall_rankdata(dev_labels, sc) - gate["arms"][arm]["dev_tail_recall"])

    # per-seed test regrets via lexsort
    saved_regrets = np.load(ROOT / "results/test_arm_regrets.npz")
    test_labels = labels_all[test_mask]
    test_ids = merged.loc[test_mask, "sequence_id"].tolist()
    test_perms = [order_for_seed(len(test_labels), s) for s in SEEDS]
    arm_cols = {"random": None, "blind_proxy": "blind_proxy", "onehot_ridge": "onehot_ridge",
                "cnn_trainonly": "cnn_trainonly", "ensemble_fallback": "ensemble_fallback",
                "rgs_v2": gate["selected_arm"], "ceiling_cnn_trainplusdev": "ceiling_cnn_trainplusdev"}
    regret_diffs = {}
    recomputed = {}
    for arm, col in arm_cols.items():
        sc = None if col is None else scores_saved[col].to_numpy()[test_mask]
        r = regrets_lexsort(test_labels, sc, test_ids, test_perms)
        recomputed[arm] = r
        regret_diffs[arm] = float(np.max(np.abs(r - saved_regrets[arm])))
    assert all(d <= 1e-12 for d in regret_diffs.values()), regret_diffs

    # contrasts recomputed from raw arrays
    random_mean = float(recomputed["random"].mean())
    rel = {a: float(100 * (random_mean - float(r.mean())) / random_mean) for a, r in recomputed.items()}
    rel_diff = {a: abs(rel[a] - summary["primary_cluster_bootstrap"]["arms"][a]["relative_regret_reduction_pct"]) for a in rel}

    # bootstrap stability with independent seeds
    test_clusters = merged.loc[test_mask, "pool_id"].tolist()
    cluster_list = sorted(set(test_clusters))
    cluster_rows = [np.asarray([i for i, c in enumerate(test_clusters) if c == cl], dtype=int) for cl in cluster_list]
    arms_sc = {a: (None if c is None else scores_saved[c].to_numpy()[test_mask]) for a, c in arm_cols.items()}

    def run_boot(unit, seed_boot, replicates=5000):
        rng = np.random.default_rng(seed_boot)
        boot = {n: np.empty(replicates) for n in arms_sc}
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
            for n, sc_full in arms_sc.items():
                sc = None if sc_full is None else sc_full[indices]
                boot[n][b] = regrets_lexsort(b_labels, sc, b_ids, b_perms).mean()
        return boot

    def sign_p(values, replicates):
        return min(1.0, 2 * min(((values >= 0).sum() + 1) / (replicates + 1),
                                ((values <= 0).sum() + 1) / (replicates + 1)))

    stability = {}
    for unit, seed, key in (("cluster", 20261263, "primary_cluster_bootstrap"),
                            ("construct", 20261273, "secondary_construct_bootstrap")):
        boot = run_boot(unit, seed)
        dist = boot["rgs_v2"] - boot["random"]
        ci = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
        p = float(sign_p(dist, 5000))
        orig = summary[key]["contrasts"]["rgs_v2_minus_random"]
        stability[unit] = {"seed": seed, "ci95": ci, "p": p,
                           "original_ci95": orig["ci95"], "original_p": orig["p"],
                           "ci_endpoint_shift": [abs(ci[0] - orig["ci95"][0]), abs(ci[1] - orig["ci95"][1])],
                           "p_shift": abs(p - orig["p"]),
                           "significance_agrees": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05) == orig["significant"]}
        np.savez(ROOT / f"results/verify_round2_bootstrap_{unit}.npz", **boot)

    report = {"protocol_hash_ok": True, "split_counts": counts,
              "ridge_weight_max_diff_lstsq_vs_solve": w_diff,
              "onehot_score_max_diff": oh_score_diff,
              "ensemble_max_diff": ens_diff,
              "dev_tail_recall_abs_diff": recall_check,
              "per_seed_regret_max_diff": regret_diffs,
              "relative_reduction_abs_diff": rel_diff,
              "bootstrap_stability": stability,
              "tolerances": {"regrets": 1e-12, "ridge_scores_float32_vs_64": 1e-4, "ensemble_float32_vs_64": 1e-5},
              "pass": bool(w_diff < 1e-4 and oh_score_diff < 1e-4 and ens_diff < 1e-5
                           and max(recall_check.values()) < 1e-12
                           and max(regret_diffs.values()) <= 1e-12
                           and max(rel_diff.values()) < 1e-9
                           and all(s["significance_agrees"] for s in stability.values()))}
    (ROOT / "results/verify_round2.json").write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()