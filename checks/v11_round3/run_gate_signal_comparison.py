#!/usr/bin/env python3
"""Gate-signal comparison: tail-recall gate (Gate-T) versus global-Spearman gate (Gate-S)
on the Cao PC3 and Ogden frozen test splits (pre-registered).

Protocol: protocol/gate_signal_comparison_frozen_protocol.json (frozen before any dev
Spearman computation). Dev signals are recorded before any test-side computation.
"""
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_gate_signal_comparison_v1")
CAO = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_independent_cao_v1")
P2A = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_p2a_trgs_v1")
P2AO = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_p2a_ogden_gate_v1")
OGDEN = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_independent_ogden_v1")
PROTOCOL_PATH = ROOT / "protocol/gate_signal_comparison_frozen_protocol.json"
SEEDS = list(range(20261129, 20261329))


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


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
    k = int(np.ceil(0.1 * n))
    proxy_top = set(np.argsort(-scores, kind="stable")[:k].tolist())
    true_top = set(np.argsort(-labels, kind="stable")[:k].tolist())
    return len(proxy_top & true_top) / k


def build_cao():
    eligible = pd.read_csv(CAO / "protocol/cao_pc3_eligible.tsv.gz", sep="\t")
    pred = pd.read_csv(CAO / "results/pc3/predictions.tsv", sep="\t")
    merged = eligible.merge(pred, on="transcript_id", validate="one_to_one", suffixes=("", "_p"))
    genes_sorted = sorted(merged["gene_symbol"].unique(),
                          key=lambda g: hashlib.sha256(f"20261202:{g}".encode()).hexdigest())
    half = len(genes_sorted) // 2
    dev_genes = set(genes_sorted[:half])
    merged["half"] = np.where(merged["gene_symbol"].isin(dev_genes), "dev", "test")
    # ridge fallback: retrain on the P2a dev split with the P2a recipe (alpha grid, dev-internal selection)
    features = []
    bases = {"A": 0, "C": 1, "G": 2, "T": 3}
    for seq in merged["sequence"].astype(str):
        values = np.zeros(259, dtype=np.float32)
        for index in range(len(seq) - 3):
            code = 0
            for base in seq[index:index + 4]:
                code = code * 4 + bases[base]
            values[code] += 1
        values[:256] /= len(seq) - 3
        values[256] = (seq.count("G") + seq.count("C")) / len(seq)
        values[257] = float("ATG" in seq)
        values[258] = max((len(p) for p in seq.replace("A", " ").replace("C", " ").replace("G", " ").split()), default=0) / 50
        features.append(values)
    features = np.stack(features)
    labels = merged["endpoint_te"].to_numpy(dtype=float)
    primary = merged["prediction"].to_numpy(dtype=float)
    dev_mask = (merged["half"] == "dev").to_numpy()
    test_mask = ~dev_mask
    dev_genes_arr = merged.loc[dev_mask, "gene_symbol"].to_numpy()
    select_rank = np.asarray([hashlib.sha256(f"20261203:{g}".encode()).hexdigest() for g in dev_genes_arr])
    order = np.argsort(select_rank, kind="stable")
    cut = int(0.8 * len(order))
    best_alpha, best_mse = None, float("inf")
    for alpha in (0.1, 1.0, 10.0, 100.0, 1000.0):
        gram = features[dev_mask][order[:cut]].T @ features[dev_mask][order[:cut]] + alpha * np.eye(259)
        weights = np.linalg.solve(gram, features[dev_mask][order[:cut]].T @ labels[dev_mask][order[:cut]])
        mse = float(np.mean((features[dev_mask][order[cut:]] @ weights - labels[dev_mask][order[cut:]]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    gram = features[dev_mask].T @ features[dev_mask] + best_alpha * np.eye(259)
    weights = np.linalg.solve(gram, features[dev_mask].T @ labels[dev_mask])
    fallback = features @ weights
    return {"labels": labels, "primary": primary, "fallback": fallback,
            "dev_mask": dev_mask, "test_mask": test_mask,
            "ids": merged["transcript_id"].astype(str).tolist(),
            "clusters": merged["gene_symbol"].astype(str).tolist(),
            "ridge_alpha": best_alpha}


def build_ogden():
    pool = pd.read_csv(OGDEN / "derived/ogden_aav2_liver_tropism_pool.tsv.gz", sep="\t")
    ridge = pd.read_csv(OGDEN / "derived/ridge_predictions.tsv", sep="\t")
    merged = pool.merge(ridge.drop(columns=["endpoint_log2_tropism"]),
                        on=["sequence", "split", "component_id"], validate="one_to_one")
    # CNN predictions: reuse the P2a-Ogden frozen test predictions for the test half and
    # recompute dev-side CNN scores from the frozen checkpoints is unnecessary for the gate
    # (the P2a-Ogden gate audit already recorded dev CNN tail recall 0.7125 and dev regret);
    # dev CNN Spearman is computed here from the re-scored checkpoints.
    labels = merged["endpoint_log2_tropism"].to_numpy(dtype=float)
    fallback = merged["prediction"].to_numpy(dtype=float)
    dev_mask = (merged["split"] == "dev").to_numpy()
    test_mask = (merged["split"] == "test").to_numpy()
    aa = "ACDEFGHIKLMNPQRSTVWY"
    aa_to_int = {a: i for i, a in enumerate(aa)}
    tokens = np.asarray([[aa_to_int[a] for a in s] for s in merged["sequence"]], dtype=np.int64)
    mask = np.ones(tokens.shape, dtype=bool)
    os.environ["CUDA_VISIBLE_DEVICES"] = "0"
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    import torch
    from torch import nn
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    device = torch.device("cuda:0")

    class SequenceCNN(nn.Module):
        def __init__(self):
            super().__init__()
            self.conv1 = nn.Conv1d(20, 64, kernel_size=3, padding=1)
            self.conv2 = nn.Conv1d(64, 64, kernel_size=3, padding=1)
            self.activation = nn.GELU()
            self.dropout = nn.Dropout(0.1)
            self.fc1 = nn.Linear(64 * 28, 128)
            self.fc2 = nn.Linear(128, 1)

        def forward(self, x):
            h = nn.functional.one_hot(x, num_classes=20).float().transpose(1, 2)
            h = self.activation(self.conv1(h))
            h = self.activation(self.conv2(h))
            h = torch.flatten(h, start_dim=1)
            h = self.activation(self.fc1(h))
            return self.fc2(self.dropout(h)).squeeze(-1)

    members = []
    for seed in (11, 23, 37):
        checkpoint = torch.load(OGDEN / f"training/seed_{seed}/best.pt", map_location="cpu", weights_only=False)
        model = SequenceCNN().to(device).eval()
        model.load_state_dict(checkpoint["state_dict"])
        chunks = []
        with torch.inference_mode():
            for start in range(0, len(tokens), 512):
                chunk = model(torch.from_numpy(tokens[start:start + 512]).to(device))
                chunks.append(chunk.detach().cpu().numpy())
        members.append(np.concatenate(chunks) * checkpoint["y_std"] + checkpoint["y_mean"])
        torch.cuda.synchronize(device)
    primary = np.stack(members).mean(axis=0)
    return {"labels": labels, "primary": primary, "fallback": fallback,
            "dev_mask": dev_mask, "test_mask": test_mask,
            "ids": merged["sequence"].astype(str).tolist(),
            "clusters": merged["component_id"].astype(str).tolist()}


def main():
    protocol = json.loads(PROTOCOL_PATH.read_text())
    recorded = ROOT / "protocol/gate_protocol_sha256.txt"
    digest = sha256(PROTOCOL_PATH)
    if recorded.exists():
        assert recorded.read_text().strip() == digest, "protocol hash changed after freezing"
    else:
        recorded.write_text(digest + "\n")

    surfaces = {"cao_pc3": build_cao(), "ogden": build_ogden()}
    audit = {}
    for name, data in surfaces.items():
        dev_labels = data["labels"][data["dev_mask"]]
        dev_primary = data["primary"][data["dev_mask"]]
        dev_fallback = data["fallback"][data["dev_mask"]]
        dev_ids = [data["ids"][i] for i in np.flatnonzero(data["dev_mask"])]
        dev_perms = [order_for_seed(len(dev_labels), seed) for seed in SEEDS]
        primary_recall = tail_recall(dev_labels, dev_primary)
        fallback_recall = tail_recall(dev_labels, dev_fallback)
        primary_spearman = float(stats.spearmanr(dev_primary, dev_labels).statistic)
        fallback_spearman = float(stats.spearmanr(dev_fallback, dev_labels).statistic)
        primary_dev = selected_regrets(dev_labels, dev_primary, dev_ids, dev_perms).mean()
        fallback_dev = selected_regrets(dev_labels, dev_fallback, dev_ids, dev_perms).mean()
        gate_t = bool(primary_recall > fallback_recall and primary_dev < fallback_dev)
        gate_s = bool(primary_spearman > fallback_spearman and primary_dev < fallback_dev)
        audit[name] = {
            "primary_tail_recall": primary_recall, "fallback_tail_recall": fallback_recall,
            "primary_spearman": primary_spearman, "fallback_spearman": fallback_spearman,
            "primary_dev_regret": float(primary_dev), "fallback_dev_regret": float(fallback_dev),
            "gate_T_trusts": gate_t, "gate_S_trusts": gate_s,
            "gates_disagree": bool(gate_t != gate_s),
        }
    dump_json(audit, ROOT / "results/gate_audit.json")
    print(json.dumps(audit, indent=1), flush=True)

    results = {}
    for name, data in surfaces.items():
        test_labels = data["labels"][data["test_mask"]]
        test_ids = [data["ids"][i] for i in np.flatnonzero(data["test_mask"])]
        test_clusters = [data["clusters"][i] for i in np.flatnonzero(data["test_mask"])]
        test_perms = [order_for_seed(len(test_labels), seed) for seed in SEEDS]
        primary_test = data["primary"][data["test_mask"]]
        fallback_test = data["fallback"][data["test_mask"]]
        random_regrets = selected_regrets(test_labels, None, test_ids, test_perms)
        primary_regrets = selected_regrets(test_labels, primary_test, test_ids, test_perms)
        fallback_regrets = selected_regrets(test_labels, fallback_test, test_ids, test_perms)
        gate_t_choice = primary_regrets if audit[name]["gate_T_trusts"] else fallback_regrets
        gate_s_choice = primary_regrets if audit[name]["gate_S_trusts"] else fallback_regrets
        contrast_per_seed = gate_s_choice - gate_t_choice
        cluster_list = sorted(set(test_clusters))
        cluster_rows = [np.asarray([i for i, c in enumerate(test_clusters) if c == cl], dtype=int)
                        for cl in cluster_list]
        replicates = 10000 if name == "cao_pc3" else 2000
        rng = np.random.default_rng(20261220 if name == "cao_pc3" else 20261221)
        boot = np.empty(replicates)
        for b in range(replicates):
            sampled = rng.integers(0, len(cluster_list), size=len(cluster_list))
            indices = np.concatenate([cluster_rows[i] for i in sampled])
            b_labels = test_labels[indices]
            b_ids = [f"{test_ids[i]}#{rank}" for rank, i in enumerate(indices)]
            b_perms = [order_for_seed(len(b_labels), seed) for seed in SEEDS]
            b_primary = selected_regrets(b_labels, data["primary"][data["test_mask"]][indices], b_ids, b_perms)
            b_fallback = selected_regrets(b_labels, data["fallback"][data["test_mask"]][indices], b_ids, b_perms)
            b_gate_t = b_primary if audit[name]["gate_T_trusts"] else b_fallback
            b_gate_s = b_primary if audit[name]["gate_S_trusts"] else b_fallback
            boot[b] = (b_gate_s - b_gate_t).mean()
        ci = [float(x) for x in np.percentile(boot, [2.5, 97.5])]
        p = min(1.0, 2 * min(((boot >= 0).sum() + 1) / (replicates + 1),
                             ((boot <= 0).sum() + 1) / (replicates + 1)))
        results[name] = {
            "gate_T_selected": "primary" if audit[name]["gate_T_trusts"] else "fallback",
            "gate_S_selected": "primary" if audit[name]["gate_S_trusts"] else "fallback",
            "gates_disagree": audit[name]["gates_disagree"],
            "gate_T_regret": float(gate_t_choice.mean()),
            "gate_S_regret": float(gate_s_choice.mean()),
            "random_regret": float(random_regrets.mean()),
            "contrast_gateS_minus_gateT": float(contrast_per_seed.mean()),
            "ci95": ci, "p_two_sided_sign": float(p),
            "favors_tail_signal": bool(contrast_per_seed.mean() > 0),
            "significant": bool((ci[0] > 0 or ci[1] < 0) and p < 0.05),
        }
        print(json.dumps(results[name], indent=1), flush=True)

    disagreements = [name for name, r in results.items() if r["gates_disagree"]]
    h1 = bool(disagreements)
    h2 = bool(disagreements and all(results[n]["favors_tail_signal"] for n in disagreements))
    summary = {
        "analysis_id": protocol["analysis_id"],
        "seen_data_note": protocol["seen_data_note"],
        "gate_audit": audit,
        "results": results,
        "disagreement_surfaces": disagreements,
        "hypotheses": {"H-GATE-1": h1, "H-GATE-2": h2},
        "statistical_compute": "CPU only; CUDA used only to re-score the frozen Ogden CNN checkpoints",
        "negative_results_retained": True,
    }
    dump_json(summary, ROOT / "results/summary.json")
    print(json.dumps({"disagreements": disagreements, "H-GATE-1": h1, "H-GATE-2": h2}, indent=1))


if __name__ == "__main__":
    sys.exit(main())
