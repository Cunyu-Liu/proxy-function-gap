#!/usr/bin/env python3
"""Post-hoc descriptive diagnostic (no tuning): per-test-pool arm regrets and rho.

Explains why the 4-cluster bootstrap CI did not shrink 4x despite 64x within-pool n:
decomposes between-pool heterogeneity of the arm effect vs within-pool noise.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_hek_n50_v3"
SEEDS = list(range(20261129, 20261329))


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


def main():
    scores = pd.read_csv(ROOT / "results/all_scores.tsv.gz", sep="\t", float_precision="round_trip")
    summary = json.loads((ROOT / "results/summary.json").read_text())
    gate_arm = summary["gate"]["selected_arm"]
    test = scores[scores["split"] == "test"]
    arms = ["blind_proxy", "onehot_ridge", "kmer_ridge", "cnn_trainonly", "ensemble_fallback", "ceiling_cnn_trainplusdev"]
    out = {"gate_arm": gate_arm, "pools": {}}
    for pid, g in test.groupby("cluster"):
        labels = g["label"].to_numpy(dtype=float)
        ids = g["id"].astype(str).tolist()
        perms = [order_for_seed(len(labels), s) for s in SEEDS]
        random_reg = float(selected_regrets(labels, None, ids, perms).mean())
        pool = {"n": len(labels), "random_bon1_regret": random_reg,
                "label_mean": float(labels.mean()), "label_std": float(labels.std()),
                "arms": {}}
        for name in arms:
            sc = g[name].to_numpy(dtype=float)
            reg = float(selected_regrets(labels, sc, ids, perms).mean())
            pool["arms"][name] = {"bon16_regret": reg,
                                  "rel_reduction_pct": float(100 * (random_reg - reg) / random_reg),
                                  "spearman": float(stats.spearmanr(sc, labels).statistic)}
        out["pools"][pid] = pool
    deltas = {name: np.array([out["pools"][p]["arms"][name]["rel_reduction_pct"] for p in sorted(out["pools"])]) for name in arms}
    out["between_pool_rel_reduction_sd_pct"] = {name: float(v.std(ddof=1)) for name, v in deltas.items()}
    out["between_pool_rel_reduction_range_pct"] = {name: [float(v.min()), float(v.max())] for name, v in deltas.items()}
    path = ROOT / "results/pool_heterogeneity_diagnostic.json"
    path.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({"between_pool_sd": out["between_pool_rel_reduction_sd_pct"],
                      "range": out["between_pool_rel_reduction_range_pct"]}, indent=1))


if __name__ == "__main__":
    sys.exit(main())