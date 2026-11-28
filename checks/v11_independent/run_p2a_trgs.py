#!/usr/bin/env python3
"""P2a: TRGS tail-reliability gated selection on the Cao PC3 independent pool.

Pre-registered in paper1_p2a_trgs_v1/protocol/p2a_trgs_frozen_protocol.json (frozen
before any P1a regret or tail results). Dev half calibrates the gate; the test half is
evaluated once. Usage: python run_p2a_trgs.py [--pool pc3|HEK_Andrev2015]
"""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_p2a_trgs_v1")
CAO = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_independent_cao_v1")
PROTOCOL_PATH = ROOT / "protocol/p2a_trgs_frozen_protocol.json"
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
SEEDS = list(range(20261129, 20261329))
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
REPLICATES = 10000


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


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
    values[258] = max((len(part) for part in sequence.replace("A", " ").replace("C", " ").replace("G", " ").split()), default=0) / 50
    return values


def order_for_seed(n, seed):
    return np.random.default_rng(seed).permutation(n)


def oracle_index(labels, ids):
    return sorted(range(len(labels)), key=lambda i: (-labels[i], ids[i], i))[0]


def choose(order, scores, ids, cap=16):
    return sorted(order[:cap], key=lambda i: (-scores[i], ids[i], int(i)))[0]


def selected_regrets(labels, scores, ids, perms):
    """Per-seed regret of the arm's selected construct (oracle minus selected measured TE)."""
    oracle_value = labels[oracle_index(labels, ids)]
    regrets = np.empty(len(perms))
    for k, order in enumerate(perms):
        index = int(order[0]) if scores is None else choose(order, scores, ids, 16)
        regrets[k] = oracle_value - labels[index]
    return regrets, oracle_value


def tail_recall(labels, scores):
    n = len(labels)
    k = int(np.ceil(0.1 * n))
    proxy_top = set(np.argsort(-scores, kind="stable")[:k].tolist())
    true_top = set(np.argsort(-labels, kind="stable")[:k].tolist())
    return len(proxy_top & true_top) / k, k


def ridge_fit(features, labels, alpha):
    gram = features.T @ features + alpha * np.eye(features.shape[1])
    return np.linalg.solve(gram, features.T @ labels)


def sign_p(values):
    return min(1.0, 2 * min(((values >= 0).sum() + 1) / (REPLICATES + 1),
                            ((values <= 0).sum() + 1) / (REPLICATES + 1)))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pool", default="pc3", choices=["pc3", "HEK_Andrev2015"])
    args = parser.parse_args()
    protocol = json.loads(PROTOCOL_PATH.read_text())
    recorded = ROOT / "protocol/p2a_protocol_sha256.txt"
    digest = sha256(PROTOCOL_PATH)
    if recorded.exists():
        assert recorded.read_text().strip() == digest, "protocol hash changed after freezing"
    else:
        recorded.write_text(digest + "\n")

    tag = args.pool
    run_dir = ROOT / f"results/{tag}"
    run_dir.mkdir(parents=True, exist_ok=True)

    eligible = pd.read_csv(CAO / f"protocol/cao_{tag}_eligible.tsv.gz", sep="\t")
    predictions = pd.read_csv(CAO / f"results/{tag}/predictions.tsv", sep="\t")
    merged = eligible.merge(predictions, on="transcript_id", validate="one_to_one",
                            suffixes=("", "_pred"))
    if len(merged) != len(eligible):
        raise RuntimeError("Prediction join failed")
    if not (merged["sequence"] == merged["sequence_pred"]).all():
        raise RuntimeError("Sequence mismatch between eligible and predictions")
    if not np.allclose(merged["endpoint_te"], merged["endpoint_te_pred"], rtol=0, atol=1e-9):
        raise RuntimeError("Endpoint mismatch between eligible and predictions")
    if not (merged["gene_symbol"].fillna("~NA~") == merged["gene_symbol_pred"].fillna("~NA~")).all():
        raise RuntimeError("Gene symbol mismatch between eligible and predictions")
    merged = merged.drop(columns=["sequence_pred", "endpoint_te_pred", "gene_symbol_pred"])
    merged["gene_symbol"] = merged["gene_symbol"].fillna("UNKNOWN")
    genes_sorted = sorted(merged["gene_symbol"].unique(),
                          key=lambda g: hashlib.sha256(f"20261202:{g}".encode()).hexdigest())
    half = len(genes_sorted) // 2
    dev_genes = set(genes_sorted[:half])
    merged["half"] = np.where(merged["gene_symbol"].isin(dev_genes), "dev", "test")
    n_dev = int((merged["half"] == "dev").sum())
    n_test = int((merged["half"] == "test").sum())
    print(f"[{tag}] dev constructs={n_dev} test constructs={n_test} "
          f"dev genes={len(dev_genes)} test genes={len(genes_sorted) - half}", flush=True)

    features = np.stack([kmer_features(s) for s in merged["sequence"]])
    labels_all = merged["endpoint_te"].to_numpy(dtype=float)
    scores_proxy = merged["prediction"].to_numpy(dtype=float)
    dev_mask = (merged["half"] == "dev").to_numpy()
    test_mask = ~dev_mask

    # --- dev calibration: ridge fallback trained on dev only ---
    dev_features = features[dev_mask]
    dev_labels = labels_all[dev_mask]
    dev_genes_arr = merged.loc[dev_mask, "gene_symbol"].to_numpy()
    select_rank = np.asarray([hashlib.sha256(f"20261203:{g}".encode()).hexdigest() for g in dev_genes_arr])
    order = np.argsort(select_rank, kind="stable")
    cut = int(0.8 * len(order))
    inner_train, inner_select = order[:cut], order[cut:]
    best_alpha, best_mse = None, float("inf")
    for alpha in ALPHAS:
        weights = ridge_fit(dev_features[inner_train], dev_labels[inner_train], alpha)
        mse = float(np.mean((dev_features[inner_select] @ weights - dev_labels[inner_select]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    ridge_weights = ridge_fit(dev_features, dev_labels, best_alpha)
    scores_ridge_all = features @ ridge_weights

    dev_ids = merged.loc[dev_mask, "transcript_id"].astype(str).tolist()
    dev_perms = [order_for_seed(n_dev, seed) for seed in SEEDS]
    proxy_recall, k_dev = tail_recall(dev_labels, scores_proxy[dev_mask])
    ridge_recall, _ = tail_recall(dev_labels, scores_ridge_all[dev_mask])
    proxy_dev, _ = selected_regrets(dev_labels, scores_proxy[dev_mask], dev_ids, dev_perms)
    ridge_dev, _ = selected_regrets(dev_labels, scores_ridge_all[dev_mask], dev_ids, dev_perms)
    random_dev, _ = selected_regrets(dev_labels, None, dev_ids, dev_perms)
    g1 = proxy_recall > ridge_recall
    g2 = proxy_dev.mean() < ridge_dev.mean()
    gate_trusts = bool(g1 and g2)
    gate_audit = {
        "dev_constructs": n_dev, "dev_genes": len(dev_genes), "k_decile": k_dev,
        "proxy_tail_recall": proxy_recall, "ridge_tail_recall": ridge_recall,
        "proxy_dev_bon16_regret": float(proxy_dev.mean()),
        "ridge_dev_bon16_regret": float(ridge_dev.mean()),
        "random_dev_regret": float(random_dev.mean()),
        "g1_reliability": bool(g1), "g2_decision": bool(g2), "gate_trusts": gate_trusts,
        "ridge_alpha": best_alpha, "ridge_dev_select_mse": best_mse,
        "recorded_before_test_evaluation": True,
    }
    dump_json(gate_audit, run_dir / "gate_audit.json")
    print(json.dumps(gate_audit, indent=1), flush=True)

    # --- frozen test evaluation: four arms, one pass ---
    test_labels = labels_all[test_mask]
    test_proxy = scores_proxy[test_mask]
    test_ridge = scores_ridge_all[test_mask]
    test_ids = merged.loc[test_mask, "transcript_id"].astype(str).tolist()
    test_genes_v = merged.loc[test_mask, "gene_symbol"].astype(str).tolist()
    test_perms = [order_for_seed(n_test, seed) for seed in SEEDS]
    trgs_scores = test_proxy if gate_trusts else test_ridge
    arm_scores = {"blind_proxy_bon": test_proxy, "random_n": None,
                  "ridge_bon": test_ridge, "trgs": trgs_scores}
    arm_regrets = {}
    for name, scores in arm_scores.items():
        regrets, _ = selected_regrets(test_labels, scores, test_ids, test_perms)
        arm_regrets[name] = regrets

    gene_list = sorted(set(test_genes_v))
    gene_rows = [np.asarray([i for i, g in enumerate(test_genes_v) if g == gene], dtype=int)
                 for gene in gene_list]
    gene_of_row = np.asarray([gene_list.index(g) for g in test_genes_v])
    rng = np.random.default_rng(20261204)
    boot = {name: np.empty(REPLICATES) for name in arm_scores}
    for b in range(REPLICATES):
        sampled = rng.integers(0, len(gene_list), size=len(gene_list))
        indices = np.concatenate([gene_rows[i] for i in sampled])
        b_labels = test_labels[indices]
        b_ids = [f"{test_ids[i]}#{rank}" for rank, i in enumerate(indices)]
        b_perms = [order_for_seed(len(b_labels), seed) for seed in SEEDS]
        for name, scores_full in arm_scores.items():
            if scores_full is None:
                regrets, _ = selected_regrets(b_labels, None, b_ids, b_perms)
            else:
                regrets, _ = selected_regrets(b_labels, scores_full[indices], b_ids, b_perms)
            boot[name][b] = regrets.mean()
        if (b + 1) % 1000 == 0:
            print(f"[{tag}] bootstrap {b + 1}/{REPLICATES}", flush=True)

    def arm_summary(name):
        regrets = arm_regrets[name]
        random_regret = float(arm_regrets["random_n"].mean())
        arm_regret = float(regrets.mean())
        relative = 100.0 * (random_regret - arm_regret) / random_regret if random_regret > 0 else None
        return {
            "mean_regret": arm_regret,
            "regret_ci95": [float(x) for x in np.percentile(boot[name], [2.5, 97.5])],
            "random_regret_mean": random_regret,
            "relative_regret_reduction_pct": relative,
        }

    arm_results = {name: arm_summary(name) for name in arm_scores}

    def contrast(name_a, name_b):
        point = float(arm_regrets[name_b].mean() - arm_regrets[name_a].mean())
        distribution = boot[name_b] - boot[name_a]
        ci = [float(x) for x in np.percentile(distribution, [2.5, 97.5])]
        p = sign_p(distribution)
        return {"delta": point, "ci95": ci, "p_two_sided_sign": float(p),
                "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}

    contrasts = {
        "trgs_minus_blind_proxy": contrast("blind_proxy_bon", "trgs"),
        "trgs_minus_random": contrast("random_n", "trgs"),
        "trgs_minus_ridge": contrast("ridge_bon", "trgs"),
        "blind_proxy_minus_ridge": contrast("ridge_bon", "blind_proxy_bon"),
        "blind_proxy_minus_random": contrast("random_n", "blind_proxy_bon"),
        "ridge_minus_random": contrast("random_n", "ridge_bon"),
    }
    proxy_recall_test, k_test = tail_recall(test_labels, test_proxy)
    summary = {
        "analysis_id": protocol["analysis_id"],
        "pool": tag,
        "gate": gate_audit,
        "test_constructs": n_test,
        "test_genes": len(gene_list),
        "algorithm_seeds": len(SEEDS),
        "bootstrap_replicates": REPLICATES,
        "arms": arm_results,
        "contrasts": contrasts,
        "unified_diagnostic_test": {
            "tail_recall_decile": proxy_recall_test,
            "k_decile": k_test,
            "relative_regret_reduction_pct": arm_results["blind_proxy_bon"]["relative_regret_reduction_pct"],
        },
        "success_rule": protocol["success_rule"],
        "statistical_compute": "CPU only",
        "outer_tuning": False,
        "negative_results_retained": True,
    }
    dump_json(summary, run_dir / "summary.json")
    print(json.dumps({"gate_trusts": gate_trusts,
                      "arms": {k: {"mean_regret": v["mean_regret"],
                                   "relative_pct": v["relative_regret_reduction_pct"],
                                   "ci95": v["regret_ci95"]} for k, v in arm_results.items()},
                      "contrasts": {k: {"delta": round(v["delta"], 6), "ci95": [round(x, 6) for x in v["ci95"]],
                                        "p": v["p_two_sided_sign"]} for k, v in contrasts.items()}}, indent=1), flush=True)


if __name__ == "__main__":
    sys.exit(main())
