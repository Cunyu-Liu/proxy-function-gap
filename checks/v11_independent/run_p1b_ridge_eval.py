#!/usr/bin/env python3
"""P1b baseline arm: evaluate the additive ridge on the same frozen Ogden test pool.

Same frozen protocol (200 seeds, cap 4/16/64, component bootstrap) applied to the
dev-selected ridge predictions; complements the CNN ensemble evaluation.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_independent_ogden_v1")
AA_ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INT = {aa: i for i, aa in enumerate(AA_ALPHABET)}
CAPS = [4, 16, 64]
SEEDS = list(range(20261129, 20261329))


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def order_for_seed(n, seed):
    return np.random.default_rng(seed).permutation(n)


def oracle_index(labels, ids):
    return sorted(range(len(labels)), key=lambda i: (-labels[i], ids[i], i))[0]


def choose(order, scores, ids, cap):
    return sorted(order[:cap], key=lambda i: (-scores[i], ids[i], int(i)))[0]


def run_proposals(labels, scores, ids, cap, perms):
    oracle_value = labels[oracle_index(labels, ids)]
    records = []
    for order in perms:
        random_index = int(order[0])
        bon_index = choose(order, scores, ids, cap)
        random_regret = oracle_value - labels[random_index]
        bon_regret = oracle_value - labels[bon_index]
        records.append((random_regret, bon_regret, bon_regret - random_regret,
                        float(labels[random_index] == oracle_value), float(labels[bon_index] == oracle_value)))
    return np.asarray(records)


def main():
    frame = pd.read_csv(ROOT / "derived/ridge_predictions.tsv", sep="\t")
    test = frame.loc[frame["split"] == "test"].reset_index(drop=True)
    labels = test["endpoint_log2_tropism"].to_numpy(dtype=float)
    scores = test["prediction"].to_numpy(dtype=float)
    ids = test["sequence"].astype(str).tolist()
    components = test["component_id"].astype(str).tolist()
    perms = [order_for_seed(len(labels), seed) for seed in SEEDS]

    comp_list = sorted(set(components))
    comp_rows = [np.asarray([i for i, c in enumerate(components) if c == comp], dtype=int) for comp in comp_list]
    rng = np.random.default_rng(20261130)
    replicates = 2000
    results = {}
    for cap in CAPS:
        base = run_proposals(labels, scores, ids, cap, perms)
        boot = np.empty((replicates, 3), dtype=float)
        for b in range(replicates):
            sampled = rng.integers(0, len(comp_list), size=len(comp_list))
            indices = np.concatenate([comp_rows[i] for i in sampled])
            b_labels = labels[indices]
            b_scores = scores[indices]
            b_ids = [f"{ids[i]}#{rank}" for rank, i in enumerate(indices)]
            b_perms = [order_for_seed(len(b_labels), seed) for seed in SEEDS]
            proposals = run_proposals(b_labels, b_scores, b_ids, cap, b_perms)
            boot[b, 0] = proposals[:, 2].mean()
            boot[b, 1] = proposals[:, 0].mean()
            boot[b, 2] = proposals[:, 1].mean()
        ci = [float(x) for x in np.percentile(boot[:, 0], [2.5, 97.5])]
        p = min(1.0, 2 * min(((boot[:, 0] >= 0).sum() + 1) / (replicates + 1),
                             ((boot[:, 0] <= 0).sum() + 1) / (replicates + 1)))
        random_regret = float(base[:, 0].mean())
        bon_regret = float(base[:, 1].mean())
        results[str(cap)] = {
            "cap": cap,
            "bon_minus_random_regret": float(base[:, 2].mean()),
            "random_regret_mean": random_regret,
            "bon_regret_mean": bon_regret,
            "relative_regret_reduction_pct": 100.0 * (random_regret - bon_regret) / random_regret,
            "ci95": ci,
            "p_two_sided_sign": float(p),
            "significant_benefit": bool(ci[1] < 0 and p < 0.05),
        }
    n = len(labels)
    k = int(np.ceil(0.1 * n))
    proxy_top = set(np.argsort(-scores, kind="stable")[:k].tolist())
    true_top = set(np.argsort(-labels, kind="stable")[:k].tolist())
    summary = {
        "arm": "additive_ridge",
        "test_constructs": n,
        "test_components": len(comp_list),
        "algorithm_seeds": len(SEEDS),
        "bootstrap_replicates": replicates,
        "caps": results,
        "unified_tail_diagnostic": {
            "tail_recall_decile": len(proxy_top & true_top) / k,
            "k_decile": k,
            "global_spearman": float(stats.spearmanr(scores, labels).statistic),
        },
        "statistical_compute": "CPU only",
    }
    dump_json(summary, ROOT / "results/ridge_arm_summary.json")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    sys.exit(main())
