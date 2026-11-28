#!/usr/bin/env python3
"""P1b: Ogden 2019 AAV2 liver tropism — proxy training and frozen-test evaluation.

Pre-registered in paper1_independent_ogden_v1/protocol/p1b_ogden_frozen_protocol.json.
Subcommands:
  train --seed N   train one SequenceCNN seed on GPU (train split, dev early stopping)
  ridge           train the position-additive ridge baseline (dev-selected regularization)
  evaluate        ensemble evaluation on the frozen Hamming-isolated test split
"""
import argparse
import hashlib
import json
import math
import os
import random
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_independent_ogden_v1")
PROTOCOL_PATH = ROOT / "protocol/p1b_ogden_frozen_protocol.json"
AA_ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INT = {aa: i for i, aa in enumerate(AA_ALPHABET)}
CAPS = [4, 16, 64]
SEEDS = list(range(20261129, 20261329))


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def load_protocol():
    protocol = json.loads(PROTOCOL_PATH.read_text())
    recorded = ROOT / "protocol/p1b_protocol_sha256.txt"
    digest = sha256(PROTOCOL_PATH)
    if recorded.exists():
        assert recorded.read_text().strip() == digest, "protocol hash changed after freezing"
    else:
        recorded.write_text(digest + "\n")
    return protocol


def load_pool():
    path = ROOT / "derived/ogden_aav2_liver_tropism_pool.tsv.gz"
    frame = pd.read_csv(path, sep="\t")
    tokens = np.asarray([[AA_TO_INT[aa] for aa in seq] for seq in frame["sequence"]], dtype=np.int64)
    if tokens.shape[1] != 28:
        raise ValueError("All variants must be 28-mers")
    return frame, tokens


def encode(sequences):
    return np.asarray([[AA_TO_INT[aa] for aa in seq] for seq in sequences], dtype=np.int64)


def order_for_seed(n, seed):
    return np.random.default_rng(seed).permutation(n)


def oracle_index(labels, ids):
    return sorted(range(len(labels)), key=lambda i: (-labels[i], ids[i], i))[0]


def choose(order, scores, ids, cap=None):
    candidates = order if cap is None else order[:cap]
    return sorted(candidates, key=lambda i: (-scores[i], ids[i], int(i)))[0]


def run_proposals(labels, scores, ids, cap, perms=None):
    """Paired BoN-cap vs Random proposals. The oracle is seed-independent (global argmax
    with the tie rule) and computed once; permutations are precomputed and reused."""
    n = len(labels)
    oracle_value = labels[oracle_index(labels, ids)]
    if perms is None:
        perms = [order_for_seed(n, seed) for seed in SEEDS]
    records = []
    for order in perms:
        random_index = int(order[0])
        bon_index = choose(order, scores, ids, cap)
        random_regret = oracle_value - labels[random_index]
        bon_regret = oracle_value - labels[bon_index]
        records.append((random_regret, bon_regret, bon_regret - random_regret,
                        float(labels[random_index] == oracle_value), float(labels[bon_index] == oracle_value)))
    return np.asarray(records)


def metric_values(labels, scores):
    return np.asarray([stats.spearmanr(scores, labels).statistic,
                       stats.pearsonr(scores, labels).statistic,
                       np.mean(np.abs(scores - labels))])


def tail_recall_decile(labels, scores):
    n = len(labels)
    k = int(np.ceil(0.1 * n))
    proxy_top = set(np.argsort(-scores, kind="stable")[:k].tolist())
    true_top = set(np.argsort(-labels, kind="stable")[:k].tolist())
    return len(proxy_top & true_top) / k, k


class SequenceCNN:
    def __new__(cls, channels=64, hidden=128, dropout=0.1):
        import torch
        from torch import nn

        class _CNN(nn.Module):
            def __init__(self):
                super().__init__()
                self.conv1 = nn.Conv1d(20, channels, kernel_size=3, padding=1)
                self.conv2 = nn.Conv1d(channels, channels, kernel_size=3, padding=1)
                self.activation = nn.GELU()
                self.dropout = nn.Dropout(dropout)
                self.fc1 = nn.Linear(channels * 28, hidden)
                self.fc2 = nn.Linear(hidden, 1)

            def forward(self, tokens):
                x = nn.functional.one_hot(tokens, num_classes=20).float().transpose(1, 2)
                x = self.activation(self.conv1(x))
                x = self.activation(self.conv2(x))
                x = torch.flatten(x, start_dim=1)
                x = self.activation(self.fc1(x))
                return self.fc2(self.dropout(x)).squeeze(-1)

        return _CNN()


def cmd_train(args):
    protocol = load_protocol()
    os.environ["CUDA_VISIBLE_DEVICES"] = "0"
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    import torch
    from torch import nn
    from torch.utils.data import DataLoader, TensorDataset

    if not torch.cuda.is_available():
        raise RuntimeError("CUDA required")
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    device = torch.device("cuda:0")
    seed = args.seed
    torch.manual_seed(seed)
    np.random.seed(seed)
    random.seed(seed)

    frame, tokens = load_pool()
    split = frame["split"].to_numpy()
    y = frame["endpoint_log2_tropism"].to_numpy(dtype=np.float64)
    train_idx = np.flatnonzero(split == "train")
    dev_idx = np.flatnonzero(split == "dev")
    y_mean = float(y[train_idx].mean())
    y_std = float(y[train_idx].std())
    if not math.isfinite(y_std) or y_std <= 0:
        raise AssertionError("Invalid train normalization")
    normalized = (y - y_mean) / y_std
    generator = torch.Generator().manual_seed(seed)
    loader = DataLoader(
        TensorDataset(torch.from_numpy(tokens[train_idx]), torch.from_numpy(normalized[train_idx]).float()),
        batch_size=512, shuffle=True, generator=generator,
    )
    dev_tokens = torch.from_numpy(tokens[dev_idx]).to(device)
    dev_y = torch.from_numpy(normalized[dev_idx]).float().to(device)
    model = SequenceCNN().to(device)
    optimizer = torch.optim.AdamW(model.parameters(), lr=0.001, weight_decay=0.0001)
    loss_fn = nn.MSELoss()
    best = float("inf")
    best_epoch = 0
    stale = 0
    history = []
    out_dir = ROOT / f"training/seed_{seed}"
    out_dir.mkdir(parents=True, exist_ok=True)
    checkpoint_path = out_dir / "best.pt"
    max_epochs = 300
    for epoch in range(1, max_epochs + 1):
        model.train()
        train_loss = 0.0
        for batch_tokens, batch_y in loader:
            batch_tokens, batch_y = batch_tokens.to(device), batch_y.to(device)
            optimizer.zero_grad(set_to_none=True)
            loss = loss_fn(model(batch_tokens), batch_y)
            loss.backward()
            optimizer.step()
            train_loss += float(loss.detach()) * len(batch_tokens)
        train_loss /= len(train_idx)
        model.eval()
        with torch.no_grad():
            dev_loss = float(loss_fn(model(dev_tokens), dev_y).cpu())
        history.append({"epoch": epoch, "train_mse_normalized": train_loss, "dev_mse_normalized": dev_loss})
        if dev_loss < best - 1e-6:
            best = dev_loss
            best_epoch = epoch
            stale = 0
            torch.save({
                "seed": seed,
                "best_epoch": best_epoch,
                "dev_mse_normalized": best,
                "y_mean": y_mean,
                "y_std": y_std,
                "state_dict": {key: value.detach().cpu() for key, value in model.state_dict().items()},
            }, checkpoint_path)
        else:
            stale += 1
        if stale >= 20:
            break
    early_stopped = stale >= 20
    pd.DataFrame(history).to_csv(out_dir / "history.tsv", sep="\t", index=False)
    if not early_stopped:
        raise RuntimeError(f"Seed {seed} reached epoch limit without convergence")
    if any(not p.is_cuda for p in model.parameters()):
        raise RuntimeError("CPU model fallback")
    result = {
        "seed": seed,
        "best_epoch": best_epoch,
        "last_epoch": len(history),
        "best_dev_mse_normalized": best,
        "early_stopped": early_stopped,
        "converged_by_frozen_rule": early_stopped,
        "checkpoint_sha256": sha256(checkpoint_path),
        "device": str(device),
        "cuda_device": torch.cuda.get_device_name(0),
        "train_label_normalization": {"mean": y_mean, "std": y_std},
        "test_labels_read": False,
        "torch_version": torch.__version__,
        "max_memory_allocated_bytes": torch.cuda.max_memory_allocated(device),
    }
    dump_json(result, out_dir / "result.json")
    print(json.dumps(result, indent=1))


def cmd_ridge(args):
    protocol = load_protocol()
    frame, tokens = load_pool()
    split = frame["split"].to_numpy()
    y = frame["endpoint_log2_tropism"].to_numpy(dtype=np.float64)
    n, length = tokens.shape
    features = np.zeros((n, 20 * length), dtype=np.float64)
    rows = np.arange(n)
    features[rows, tokens[rows, 0]] = 1.0
    for p in range(1, length):
        features[rows, p * 20 + tokens[rows, p]] = 1.0
    train_idx = np.flatnonzero(split == "train")
    dev_idx = np.flatnonzero(split == "dev")
    alphas = [0.01, 0.1, 1.0, 10.0, 100.0, 1000.0]
    best_alpha, best_dev = None, float("inf")
    for alpha in alphas:
        gram = features[train_idx].T @ features[train_idx] + alpha * np.eye(features.shape[1])
        weights = np.linalg.solve(gram, features[train_idx].T @ y[train_idx])
        dev_mse = float(np.mean((features[dev_idx] @ weights - y[dev_idx]) ** 2))
        if dev_mse < best_dev:
            best_dev, best_alpha = dev_mse, alpha
    gram = features[train_idx].T @ features[train_idx] + best_alpha * np.eye(features.shape[1])
    weights = np.linalg.solve(gram, features[train_idx].T @ y[train_idx])
    predictions = features @ weights
    out = frame[["sequence", "endpoint_log2_tropism", "split", "component_id"]].copy()
    out["prediction"] = predictions
    out.to_csv(ROOT / "derived/ridge_predictions.tsv", sep="\t", index=False, float_format="%.17g")
    dump_json({"alpha_grid": alphas, "selected_alpha": best_alpha, "dev_mse": best_dev,
               "test_labels_read": False}, ROOT / "derived/ridge_result.json")
    print(json.dumps({"selected_alpha": best_alpha, "dev_mse": best_dev}, indent=1))


def predict_ensemble(frame, tokens):
    import torch
    device = torch.device("cuda:0")
    members = []
    for seed in (11, 23, 37):
        checkpoint = torch.load(ROOT / f"training/seed_{seed}/best.pt", map_location="cpu", weights_only=False)
        model = SequenceCNN().to(device).eval()
        model.load_state_dict(checkpoint["state_dict"])
        if any(not p.is_cuda for p in model.parameters()):
            raise RuntimeError("CPU model fallback")
        x = torch.from_numpy(tokens).to(device)
        with torch.inference_mode():
            out = model(x)
            if out.device != device:
                raise RuntimeError("CPU output fallback")
        members.append(out.detach().cpu().numpy() * checkpoint["y_std"] + checkpoint["y_mean"])
        torch.cuda.synchronize(device)
    return np.stack(members)


def cmd_evaluate(args):
    protocol = load_protocol()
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

    frame, tokens = load_pool()
    member_values = predict_ensemble(frame, tokens)
    scores_all = member_values.mean(axis=0)
    gpu = {"device": str(torch.device("cuda:0")), "gpu_name": torch.cuda.get_device_name(0),
           "cpu_fallback": False, "labels_read": False,
           "max_memory_allocated_bytes": torch.cuda.max_memory_allocated(torch.device("cuda:0"))}
    dump_json(gpu, ROOT / "results/cuda_inference.json")

    test_mask = (frame["split"] == "test").to_numpy()
    labels = frame.loc[test_mask, "endpoint_log2_tropism"].to_numpy(dtype=float)
    scores = scores_all[test_mask]
    ids = frame.loc[test_mask, "sequence"].astype(str).tolist()
    components = frame.loc[test_mask, "component_id"].astype(str).tolist()
    pred = frame.loc[test_mask, ["sequence", "endpoint_log2_tropism", "component_id"]].copy()
    pred["prediction"] = scores
    pred["member_std"] = member_values[:, test_mask].std(axis=0, ddof=1)
    pred.to_csv(ROOT / "results/test_predictions.tsv", sep="\t", index=False, float_format="%.17g")

    comp_list = sorted(set(components))
    comp_rows = [np.asarray([i for i, c in enumerate(components) if c == comp], dtype=int) for comp in comp_list]
    rng = np.random.default_rng(20261130)
    replicates = 2000
    base_perms = [order_for_seed(len(labels), seed) for seed in SEEDS]
    caps_eval = {}
    for cap in CAPS:
        base = run_proposals(labels, scores, ids, cap, perms=base_perms)
        caps_eval[cap] = {"base": base}
    bootstrap = {cap: np.empty((replicates, 3), dtype=float) for cap in CAPS}
    for b in range(replicates):
        sampled = rng.integers(0, len(comp_list), size=len(comp_list))
        indices = np.concatenate([comp_rows[i] for i in sampled])
        b_labels = labels[indices]
        b_scores = scores[indices]
        b_ids = [f"{ids[i]}#{rank}" for rank, i in enumerate(indices)]
        b_perms = [order_for_seed(len(b_labels), seed) for seed in SEEDS]
        for cap in CAPS:
            proposals = run_proposals(b_labels, b_scores, b_ids, cap, perms=b_perms)
            bootstrap[cap][b, 0] = proposals[:, 2].mean()
            bootstrap[cap][b, 1] = proposals[:, 0].mean()
            bootstrap[cap][b, 2] = proposals[:, 1].mean()
        if (b + 1) % 500 == 0:
            print(f"bootstrap {b + 1}/{replicates}", flush=True)

    def interval(matrix, column):
        return [float(x) for x in np.percentile(matrix[:, column], [2.5, 97.5])]

    def sign_p(delta):
        return min(1.0, 2 * min(((delta >= 0).sum() + 1) / (replicates + 1),
                                ((delta <= 0).sum() + 1) / (replicates + 1)))

    results = {}
    for cap in CAPS:
        base = caps_eval[cap]["base"]
        boot = bootstrap[cap]
        ci = interval(boot, 0)
        p = sign_p(boot[:, 0])
        random_regret = float(base[:, 0].mean())
        bon_regret = float(base[:, 1].mean())
        relative = 100.0 * (random_regret - bon_regret) / random_regret if random_regret > 0 else None
        results[str(cap)] = {
            "cap": cap,
            "bon_minus_random_regret": float(base[:, 2].mean()),
            "random_regret_mean": random_regret,
            "bon_regret_mean": bon_regret,
            "relative_regret_reduction_pct": relative,
            "ci95": ci,
            "p_two_sided_sign": float(p),
            "significant_benefit": bool(ci[1] < 0 and p < 0.05),
            "random_top1_regret_ci95": interval(boot, 1),
            "bon_top1_regret_ci95": interval(boot, 2),
            "direction": "BoN favored" if base[:, 2].mean() < 0 else "Random favored" if base[:, 2].mean() > 0 else "Tie",
        }
    # Holm across secondary caps 4 and 64
    secondary = sorted([results["4"], results["64"]], key=lambda r: r["p_two_sided_sign"])
    holm = []
    running = 0.0
    for rank, entry in enumerate(secondary):
        running = max(running, min(1.0, (rank + 1) * entry["p_two_sided_sign"]))
        holm.append({"cap": entry["cap"], "holm_p": running})
    for entry in holm:
        results[str(entry["cap"])]["holm_p"] = entry["holm_p"]

    primary = results["16"]
    primary["meets_preregistered_magnitude"] = bool(
        primary["relative_regret_reduction_pct"] is not None
        and primary["relative_regret_reduction_pct"] >= 10.0)
    base_metrics = metric_values(labels, scores)
    recall, k_decile = tail_recall_decile(labels, scores)
    summary = {
        "analysis_id": protocol["analysis_id"],
        "evidence_boundary": protocol["evidence_boundary"],
        "endpoint": protocol["source"]["endpoint"],
        "test_constructs": len(labels),
        "test_components": len(comp_list),
        "algorithm_seeds": len(SEEDS),
        "bootstrap_replicates": replicates,
        "primary_cap16": primary,
        "caps": results,
        "secondary": {
            "spearman": float(base_metrics[0]),
            "pearson": float(base_metrics[1]),
            "mae": float(base_metrics[2]),
        },
        "unified_tail_diagnostic": {
            "tail_recall_decile": recall,
            "k_decile": k_decile,
            "global_spearman": float(base_metrics[0]),
        },
        "statistical_compute": "CPU only; CUDA was used exclusively for model training and inference",
        "outer_tuning": False,
        "negative_results_retained": True,
    }
    dump_json(summary, ROOT / "results/summary.json")
    np.savez(ROOT / "results/bootstrap_caps.npz",
             **{f"cap{cap}": bootstrap[cap] for cap in CAPS})
    print(json.dumps(summary, indent=1))


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="command", required=True)
    p_train = sub.add_parser("train")
    p_train.add_argument("--seed", type=int, required=True, choices=[11, 23, 37])
    sub.add_parser("ridge")
    sub.add_parser("evaluate")
    args = parser.parse_args()
    if args.command == "train":
        cmd_train(args)
    elif args.command == "ridge":
        cmd_ridge(args)
    elif args.command == "evaluate":
        cmd_evaluate(args)


if __name__ == "__main__":
    sys.exit(main())
