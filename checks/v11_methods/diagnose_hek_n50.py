#!/usr/bin/env python3
"""HEK N50 v2 diagnosis: TRAIN/DEV only. No test labels or test scores touched.

Reproduces the v1 within-surface cluster split (seed_split=20261252) and compares
candidate train-only fallbacks on dev, plus label-granularity / pool-exchangeability
diagnostics on train+dev.
"""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
SRC = TEAMS / "paper1_v3_strict_h1_retry1"
EVAL = TEAMS / "data/derived/castillo_fixed_pools_v3_strict_h1_retry1"
OUT = TEAMS / "paper1_hek_n50_v2/diagnosis"
SEEDS = list(range(20261129, 20261329))
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
SEED_SPLIT = 20261252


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


def simple_features(sequence):
    n = len(sequence)
    gc = (sequence.count("G") + sequence.count("C")) / n
    uaug = sequence.count("ATG")
    polyu = max((len(p) for p in sequence.replace("A", " ").replace("C", " ").replace("G", " ").split()), default=0) / n
    polya = max((len(p) for p in sequence.replace("C", " ").replace("G", " ").replace("T", " ").split()), default=0) / n
    polyg = max((len(p) for p in sequence.replace("A", " ").replace("C", " ").replace("T", " ").split()), default=0) / n
    polyc = max((len(p) for p in sequence.replace("A", " ").replace("G", " ").replace("T", " ").split()), default=0) / n
    first_aug = sequence.find("ATG") / n if "ATG" in sequence else 1.0
    return np.array([gc, uaug, polyu, polya, polyg, polyc, first_aug, gc * gc, float(uaug > 0)], dtype=np.float32)


def onehot_features(sequence, maxlen=50):
    values = np.zeros(4 * maxlen, dtype=np.float32)
    for j, ch in enumerate(sequence):
        values[j * 4 + BASES[ch]] = 1.0
    return values


def order_for_seed(n, seed):
    return np.random.default_rng(seed).permutation(n)


def oracle_index(labels, ids):
    return sorted(range(len(labels)), key=lambda i: (-labels[i], ids[i], i))[0]


def choose(order, scores, ids, cap=16):
    return sorted(order[:cap], key=lambda i: (-scores[i], ids[i], int(i)))[0]


def selected_regrets(labels, scores, ids, perms):
    oracle_value = labels[oracle_index(labels, ids)]
    regrets = np.empty(len(perms))
    for k, order in enumerate(perms):
        index = int(order[0]) if scores is None else choose(order, scores, ids, 16)
        regrets[k] = oracle_value - labels[index]
    return regrets


def tail_recall(labels, scores):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    proxy_top = set(np.argsort(-scores, kind="stable")[:k].tolist())
    true_top = set(np.argsort(-labels, kind="stable")[:k].tolist())
    return len(proxy_top & true_top) / k


def tie_aware_recall_ceiling(labels):
    """Expected top-decile recall of a perfect ranker under random tie-breaking."""
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    cutoff = np.sort(labels)[::-1][k - 1]
    above = int((labels > cutoff).sum())
    tied = int((labels == cutoff).sum())
    need = k - above
    return (above + need * (need / tied)) / k


def ridge_fit(features, labels, alpha):
    gram = features.T @ features + alpha * np.eye(features.shape[1])
    return np.linalg.solve(gram, features.T @ labels)


def train_ridge(features, labels, train_mask, seed_split):
    clusters = None
    return None


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    labels_df = pd.read_csv(EVAL / "n50_hek293t_r1/evaluator/labels.tsv.gz", sep="\t")
    records = []
    for path in sorted((SRC / "n50_hek293t_r1/cnn_scores").glob("castillo_*.json")):
        payload = json.loads(path.read_text())
        for record in payload["records"]:
            record = dict(record)
            record["pool_id"] = path.stem
            records.append(record)
    scores = pd.DataFrame(records)
    merged = labels_df.merge(scores, on="sequence_id", validate="one_to_one")
    frame = pd.DataFrame({"id": merged["sequence_id"], "sequence": merged["utr50_x"],
                          "label": merged["measured_rl"], "proxy": merged["proxy_mean"],
                          "cluster": merged["pool_id"]})
    clusters_sorted = sorted(frame["cluster"].unique(),
                             key=lambda c: hashlib.sha256(f"{SEED_SPLIT}:{c}".encode()).hexdigest())
    n_cl = len(clusters_sorted)
    n_train = int(round(n_cl * 0.5))
    n_dev = int(round(n_cl * 0.25))
    train_clusters = set(clusters_sorted[:n_train])
    dev_clusters = set(clusters_sorted[n_train:n_train + n_dev])
    train_mask = frame["cluster"].isin(train_clusters).to_numpy()
    dev_mask = frame["cluster"].isin(dev_clusters).to_numpy()
    test_mask = ~(train_mask | dev_mask)
    labels_all = frame["label"].to_numpy(dtype=float)
    ids_all = frame["id"].astype(str).tolist()
    proxy_all = frame["proxy"].to_numpy(dtype=float)

    report = {"split": {"seed": SEED_SPLIT, "train_clusters": sorted(train_clusters),
                        "dev_clusters": sorted(dev_clusters),
                        "n_train": int(train_mask.sum()), "n_dev": int(dev_mask.sum()),
                        "n_test": int(test_mask.sum())}}

    # pool exchangeability on train+dev (labels only)
    td = frame.loc[train_mask | dev_mask]
    groups = [g["label"].to_numpy() for _, g in td.groupby("cluster")]
    kw = stats.kruskal(*groups)
    report["pool_homogeneity_train_dev"] = {"kruskal_H": float(kw.statistic), "p": float(kw.pvalue),
                                            "pool_means": {c: float(g["label"].mean()) for c, g in td.groupby("cluster")}}

    # label granularity on train+dev
    td_labels = labels_all[train_mask | dev_mask]
    report["label_granularity_train_dev"] = {
        "n": int(len(td_labels)), "unique": int(len(np.unique(td_labels))),
        "at_ceiling_12.5": int((td_labels == 12.5).sum()), "at_floor_0": int((td_labels == 0).sum()),
        "tie_aware_recall_ceiling": float(tie_aware_recall_ceiling(td_labels))}

    # feature sets
    seqs = frame["sequence"].astype(str).tolist()
    feat = {
        "onehot": np.stack([onehot_features(s) for s in seqs]),
        "kmer": np.stack([kmer_features(s) for s in seqs]),
        "simple": np.stack([simple_features(s) for s in seqs]),
    }
    feat["kmer_plus_simple"] = np.concatenate([feat["kmer"], feat["simple"]], axis=1)

    # train-internal sub-split for alpha (same scheme as v1: row-level sha256 rank, 80/20)
    train_idx = np.flatnonzero(train_mask)
    select_rank = np.asarray([hashlib.sha256(f"{SEED_SPLIT + 1}:{frame['cluster'].iloc[i]}".encode()).hexdigest() for i in train_idx])
    # v1 ranks by cluster hash -> identical rank within a cluster; replicate exactly
    order = np.argsort(select_rank, kind="stable")
    cut = int(0.8 * len(order))

    dev_labels = labels_all[dev_mask]
    dev_ids = [ids_all[i] for i in np.flatnonzero(dev_mask)]
    dev_perms = [order_for_seed(len(dev_labels), s) for s in SEEDS]
    random_dev = float(selected_regrets(dev_labels, None, dev_ids, dev_perms).mean())

    arms = {"proxy": proxy_all}
    ridge_info = {}
    for name, features in feat.items():
        best_alpha, best_mse = None, float("inf")
        for alpha in ALPHAS:
            w = ridge_fit(features[train_mask][order[:cut]], labels_all[train_mask][order[:cut]], alpha)
            mse = float(np.mean((features[train_mask][order[cut:]] @ w - labels_all[train_mask][order[cut:]]) ** 2))
            if mse < best_mse:
                best_mse, best_alpha = mse, alpha
        w = ridge_fit(features[train_mask], labels_all[train_mask], best_alpha)
        arms[name] = features @ w
        ridge_info[name] = {"alpha": best_alpha, "internal_mse": best_mse}

    arm_stats = {}
    for name, sc in arms.items():
        dev_sc = sc[dev_mask]
        tr_sc = sc[train_mask]
        reg = float(selected_regrets(dev_labels, dev_sc, dev_ids, dev_perms).mean())
        arm_stats[name] = {
            "dev_tail_recall": float(tail_recall(dev_labels, dev_sc)),
            "dev_regret": reg,
            "dev_rel_reduction_pct": float(100 * (random_dev - reg) / random_dev),
            "dev_spearman": float(stats.spearmanr(dev_sc, dev_labels).statistic),
            "train_spearman": float(stats.spearmanr(tr_sc, labels_all[train_mask]).statistic),
            "dev_score_std": float(np.std(dev_sc)),
            "dev_score_range": [float(np.min(dev_sc)), float(np.max(dev_sc))],
        }
    report["dev_random_regret"] = random_dev
    report["dev_label_std"] = float(np.std(dev_labels))
    report["arms_dev"] = arm_stats
    report["ridge_alphas"] = ridge_info

    # feature-label correlations on TRAIN only
    simple_train = feat["simple"][train_mask]
    names = ["gc", "n_atg", "polyu", "polya", "polyg", "polyc", "first_aug_pos", "gc2", "has_atg"]
    report["train_feature_spearman"] = {
        n: float(stats.spearmanr(simple_train[:, j], labels_all[train_mask]).statistic)
        for j, n in enumerate(names)}
    report["train_proxy_spearman"] = float(stats.spearmanr(proxy_all[train_mask], labels_all[train_mask]).statistic)

    # proxy vs simple features: does proxy capture GC/uAUG?
    report["train_proxy_vs_features_spearman"] = {
        n: float(stats.spearmanr(proxy_all[train_mask], simple_train[:, j]).statistic)
        for j, n in enumerate(names)}

    out_path = OUT / "diagnosis_train_dev.json"
    out_path.write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()