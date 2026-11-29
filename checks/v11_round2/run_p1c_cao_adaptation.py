#!/usr/bin/env python3
"""P1c: Cao PC3 domain-adaptation prescription test (pre-registered).

Protocol: protocol/p1c_cao_adaptation_frozen_protocol.json (frozen before any adaptation
training or test evaluation). Trains the incumbent architecture on the Cao train split
(dev-selected) and evaluates once on the frozen test split against the frozen incumbent.
"""
import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_p1c_cao_adaptation_v1")
CAO = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_independent_cao_v1")
PROTOCOL_PATH = ROOT / "protocol/p1c_cao_adaptation_frozen_protocol.json"
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
SEEDS = list(range(20261129, 20261329))
TRAIN_SEEDS = [11, 23, 37]
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]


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


def sign_p(values, replicates):
    return min(1.0, 2 * min(((values >= 0).sum() + 1) / (replicates + 1),
                            ((values <= 0).sum() + 1) / (replicates + 1)))


def train_one_mlp(seed, features, labels, dev_features, dev_labels, out_dir, device):
    import torch
    from torch import nn
    from torch.utils.data import DataLoader, TensorDataset

    torch.manual_seed(seed)
    np.random.seed(seed)
    y_mean = float(labels.mean())
    y_std = float(labels.std())
    normalized = (labels - y_mean) / y_std
    generator = torch.Generator().manual_seed(seed)
    loader = DataLoader(
        TensorDataset(torch.from_numpy(features), torch.from_numpy(normalized).float()),
        batch_size=512, shuffle=True, generator=generator)
    dev_x = torch.from_numpy(dev_features).to(device)
    dev_y = torch.from_numpy(((dev_labels - y_mean) / y_std)).float().to(device)

    class Mlp(nn.Module):
        def __init__(self):
            super().__init__()
            self.layers = nn.Sequential(nn.Linear(259, 32), nn.ReLU(), nn.Linear(32, 1))

        def forward(self, x):
            return self.layers(x).squeeze(1)

    model = Mlp().to(device)
    optimizer = torch.optim.AdamW(model.parameters(), lr=0.001, weight_decay=0.0001)
    loss_fn = nn.MSELoss()
    best, best_epoch, stale = float("inf"), 0, 0
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    checkpoint = out_dir / "best.pt"
    for epoch in range(1, 301):
        model.train()
        for batch_x, batch_y in loader:
            batch_x, batch_y = batch_x.to(device), batch_y.to(device)
            optimizer.zero_grad(set_to_none=True)
            loss = loss_fn(model(batch_x), batch_y)
            loss.backward()
            optimizer.step()
        model.eval()
        with torch.no_grad():
            dev_loss = float(loss_fn(model(dev_x), dev_y).cpu())
        if dev_loss < best - 1e-6:
            best, best_epoch, stale = dev_loss, epoch, 0
            torch.save({"seed": seed, "best_epoch": best_epoch, "dev_mse_normalized": best,
                        "y_mean": y_mean, "y_std": y_std,
                        "state_dict": {k: v.detach().cpu() for k, v in model.state_dict().items()}},
                       checkpoint)
        else:
            stale += 1
        if stale >= 20:
            break
    if stale < 20:
        raise RuntimeError(f"seed {seed} reached epoch limit without convergence")
    return {"seed": seed, "best_epoch": best_epoch, "best_dev_mse_normalized": best,
            "checkpoint_sha256": sha256(checkpoint),
            "train_label_normalization": {"mean": y_mean, "std": y_std}}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pool", default="pc3")
    args = parser.parse_args()
    protocol = json.loads(PROTOCOL_PATH.read_text())
    recorded = ROOT / "protocol/p1c_protocol_sha256.txt"
    digest = sha256(PROTOCOL_PATH)
    if recorded.exists():
        assert recorded.read_text().strip() == digest, "protocol hash changed after freezing"
    else:
        recorded.write_text(digest + "\n")

    run_dir = ROOT / f"results/{args.pool}"
    run_dir.mkdir(parents=True, exist_ok=True)

    eligible = pd.read_csv(CAO / f"protocol/cao_{args.pool}_eligible.tsv.gz", sep="\t")
    predictions = pd.read_csv(CAO / f"results/{args.pool}/predictions.tsv", sep="\t")
    merged = eligible.merge(predictions, on="transcript_id", validate="one_to_one", suffixes=("", "_p"))
    if len(merged) != len(eligible):
        raise RuntimeError("Prediction join failed")
    if not np.allclose(merged["endpoint_te"], merged["endpoint_te_p"], rtol=0, atol=1e-9):
        raise RuntimeError("Endpoint mismatch")
    merged = merged.drop(columns=["endpoint_te_p"])

    genes_sorted = sorted(merged["gene_symbol"].unique(),
                          key=lambda g: hashlib.sha256(f"20261210:{g}".encode()).hexdigest())
    n_total = len(merged)
    train_target = int(round(n_total * 0.70))
    dev_target = int(round(n_total * 0.15))
    train_genes, dev_genes, test_genes = [], [], []
    counts = {"train": 0, "dev": 0, "test": 0}
    gene_rows = merged.groupby("gene_symbol").size().to_dict()
    for gene in genes_sorted:
        size = gene_rows[gene]
        if counts["train"] < train_target:
            train_genes.append(gene); counts["train"] += size
        elif counts["dev"] < dev_target:
            dev_genes.append(gene); counts["dev"] += size
        else:
            test_genes.append(gene); counts["test"] += size
    split_map = {}
    for name, genes in (("train", train_genes), ("dev", dev_genes), ("test", test_genes)):
        for gene in genes:
            split_map[gene] = name
    merged["split"] = merged["gene_symbol"].map(split_map)
    counts = merged["split"].value_counts().to_dict()
    print(f"[{args.pool}] split sizes: {counts}", flush=True)
    if min(counts.get("train", 0), counts.get("dev", 0), counts.get("test", 0)) < 500:
        raise RuntimeError("Split below pre-registered minimum")

    features = np.stack([kmer_features(s) for s in merged["sequence"]])
    labels_all = merged["endpoint_te"].to_numpy(dtype=float)
    frozen_scores = merged["prediction"].to_numpy(dtype=float)

    train_mask = (merged["split"] == "train").to_numpy()
    dev_mask = (merged["split"] == "dev").to_numpy()
    test_mask = (merged["split"] == "test").to_numpy()

    os.environ["CUDA_VISIBLE_DEVICES"] = "0"
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    import torch
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA required")
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    device = torch.device("cuda:0")

    training_records = []
    member_scores = []
    for seed in TRAIN_SEEDS:
        record = train_one_mlp(seed, features[train_mask], labels_all[train_mask],
                               features[dev_mask], labels_all[dev_mask],
                               run_dir / f"training/seed_{seed}", device)
        checkpoint = torch.load(run_dir / f"training/seed_{seed}/best.pt", map_location="cpu", weights_only=False)

        class Mlp(torch.nn.Module):
            def __init__(self):
                super().__init__()
                self.layers = torch.nn.Sequential(torch.nn.Linear(259, 32), torch.nn.ReLU(), torch.nn.Linear(32, 1))

            def forward(self, x):
                return self.layers(x).squeeze(1)

        model = Mlp().to(device).eval()
        model.load_state_dict(checkpoint["state_dict"])
        if any(not p.is_cuda for p in model.parameters()):
            raise RuntimeError("CPU model fallback")
        x = torch.from_numpy(features).to(device)
        with torch.inference_mode():
            out = model(x)
            if out.device != device:
                raise RuntimeError("CPU output fallback")
        member_scores.append(out.detach().cpu().numpy() * checkpoint["y_std"] + checkpoint["y_mean"])
        torch.cuda.synchronize(device)
        training_records.append(record)
        print(f"[{args.pool}] seed {seed}: {record}", flush=True)
    adapted_scores = np.stack(member_scores).mean(axis=0)
    gpu = {"device": str(device), "gpu_name": torch.cuda.get_device_name(0),
           "cpu_fallback": False, "labels_read": False}
    dump_json({"training": training_records, "cuda": gpu}, run_dir / "training_summary.json")

    # adapted ridge with dev-internal alpha selection
    dev_genes_arr = merged.loc[dev_mask, "gene_symbol"].to_numpy()
    select_rank = np.asarray([hashlib.sha256(f"20261211:{g}".encode()).hexdigest() for g in dev_genes_arr])
    order = np.argsort(select_rank, kind="stable")
    cut = int(0.8 * len(order))
    best_alpha, best_mse = None, float("inf")
    for alpha in ALPHAS:
        weights = ridge_fit(features[train_mask], labels_all[train_mask], alpha)
        mse = float(np.mean((features[dev_mask][order[cut:]] @ weights - labels_all[dev_mask][order[cut:]]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    ridge_weights = ridge_fit(features[train_mask], labels_all[train_mask], best_alpha)
    ridge_scores = features @ ridge_weights

    test_labels = labels_all[test_mask]
    test_ids = merged.loc[test_mask, "transcript_id"].astype(str).tolist()
    test_genes_v = merged.loc[test_mask, "gene_symbol"].astype(str).tolist()
    test_perms = [order_for_seed(int(test_mask.sum()), seed) for seed in SEEDS]
    arms = {
        "frozen_incumbent": frozen_scores[test_mask],
        "adapted_mlp": adapted_scores[test_mask],
        "adapted_ridge": ridge_scores[test_mask],
        "random_n": None,
    }
    arm_regrets, arm_recall, arm_spearman = {}, {}, {}
    for name, scores in arms.items():
        regrets, _ = selected_regrets(test_labels, scores, test_ids, test_perms)
        arm_regrets[name] = regrets
        if scores is not None:
            arm_recall[name], k_test = tail_recall(test_labels, scores)
            arm_spearman[name] = float(stats.spearmanr(scores, test_labels).statistic)
    random_regret = arm_regrets["random_n"]

    gene_list = sorted(set(test_genes_v))
    gene_rows_idx = [np.asarray([i for i, g in enumerate(test_genes_v) if g == gene], dtype=int)
                     for gene in gene_list]
    rng = np.random.default_rng(20261212)
    replicates = 10000
    boot = {name: np.empty(replicates) for name in arms}
    for b in range(replicates):
        sampled = rng.integers(0, len(gene_list), size=len(gene_list))
        indices = np.concatenate([gene_rows_idx[i] for i in sampled])
        b_labels = test_labels[indices]
        b_ids = [f"{test_ids[i]}#{rank}" for rank, i in enumerate(indices)]
        b_perms = [order_for_seed(len(b_labels), seed) for seed in SEEDS]
        for name, scores_full in arms.items():
            if scores_full is None:
                regrets, _ = selected_regrets(b_labels, None, b_ids, b_perms)
            else:
                regrets, _ = selected_regrets(b_labels, scores_full[indices], b_ids, b_perms)
            boot[name][b] = regrets.mean()
        if (b + 1) % 1000 == 0:
            print(f"[{args.pool}] bootstrap {b + 1}/{replicates}", flush=True)

    np.savez(run_dir / "bootstrap_cache.npz",
             **{f"regrets_{name}": arm_regrets[name] for name in arms},
             **{f"boot_{name}": boot[name] for name in arms})

    def arm_summary(name):
        regrets = arm_regrets[name]
        arm_regret = float(regrets.mean())
        relative = 100.0 * (float(random_regret.mean()) - arm_regret) / float(random_regret.mean())
        entry = {
            "mean_regret": arm_regret,
            "regret_ci95": [float(x) for x in np.percentile(boot[name], [2.5, 97.5])],
            "random_regret_mean": float(random_regret.mean()),
            "relative_regret_reduction_pct": relative,
        }
        if name in arm_recall:
            entry["tail_recall_decile"] = arm_recall[name]
            entry["global_spearman"] = arm_spearman[name]
        return entry

    arm_results = {name: arm_summary(name) for name in arms}

    def contrast(name_a, name_b):
        point = float(arm_regrets[name_b].mean() - arm_regrets[name_a].mean())
        distribution = boot[name_b] - boot[name_a]
        ci = [float(x) for x in np.percentile(distribution, [2.5, 97.5])]
        p = sign_p(distribution, replicates)
        return {"delta": point, "ci95": ci, "p_two_sided_sign": float(p),
                "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}

    contrasts = {
        "adapted_mlp_minus_frozen": contrast("frozen_incumbent", "adapted_mlp"),
        "adapted_ridge_minus_frozen": contrast("frozen_incumbent", "adapted_ridge"),
        "adapted_mlp_minus_random": contrast("random_n", "adapted_mlp"),
        "adapted_ridge_minus_random": contrast("random_n", "adapted_ridge"),
        "frozen_minus_random": contrast("random_n", "frozen_incumbent"),
    }
    best_adapted = max(("adapted_mlp", "adapted_ridge"),
                       key=lambda n: arm_results[n]["relative_regret_reduction_pct"])
    prescription_met = bool(
        arm_results[best_adapted]["relative_regret_reduction_pct"] >= 10.0
        and arm_results[best_adapted]["regret_ci95"][1] < 0
        and contrasts["adapted_mlp_minus_frozen"]["significant"]
        and contrasts["adapted_mlp_minus_frozen"]["delta"] < 0)
    diagnostic_alignment = bool(
        arm_recall.get("adapted_mlp", 0.0) >= 0.166 + 0.10)
    summary = {
        "analysis_id": protocol["analysis_id"],
        "pool": args.pool,
        "seen_data_note": protocol["seen_data_note"],
        "split_sizes": {k: int(v) for k, v in counts.items()},
        "test_constructs": int(test_mask.sum()),
        "test_genes": len(gene_list),
        "algorithm_seeds": len(SEEDS),
        "bootstrap_replicates": replicates,
        "arms": arm_results,
        "contrasts": contrasts,
        "ridge_alpha": best_alpha,
        "prescription_met": prescription_met,
        "diagnostic_alignment_met": diagnostic_alignment,
        "success_rule": protocol["evaluation"]["success_rule"],
        "statistical_compute": "CPU only; CUDA used exclusively for model training and inference",
        "outer_tuning": False,
        "negative_results_retained": True,
    }
    dump_json(summary, run_dir / "summary.json")
    print(json.dumps({"arms": {k: {"regret": round(v["mean_regret"], 4),
                                    "rel_pct": round(v["relative_regret_reduction_pct"], 3),
                                    "recall": v.get("tail_recall_decile"),
                                    "ci95": [round(x, 4) for x in v["regret_ci95"]]}
                                for k, v in arm_results.items()},
                      "contrasts": {k: {"delta": round(v["delta"], 4), "ci95": [round(x, 4) for x in v["ci95"]],
                                        "p": v["p_two_sided_sign"]} for k, v in contrasts.items()},
                      "prescription_met": prescription_met,
                      "diagnostic_alignment_met": diagnostic_alignment}, indent=1), flush=True)


if __name__ == "__main__":
    sys.exit(main())
