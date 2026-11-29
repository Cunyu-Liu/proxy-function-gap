#!/usr/bin/env python3
"""Architecture upgrade: transformer encoders (+ evidential head) on the Cao PC3 and
Ogden surfaces, evaluated once on the frozen test splits (pre-registered).

Protocol: protocol/architecture_upgrade_frozen_protocol.json (frozen before any training).
Usage:
  python run_architecture_upgrade.py train --surface cao_pc3 --head mse   --seed 11
  python run_architecture_upgrade.py train --surface cao_pc3 --head edl   --seed 11
  python run_architecture_upgrade.py train --surface ogden    --head mse   --seed 11
  python run_architecture_upgrade.py train --surface ogden    --head edl   --seed 11
  python run_architecture_upgrade.py evaluate --surface cao_pc3
  python run_architecture_upgrade.py evaluate --surface ogden
"""
import argparse
import hashlib
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_architecture_upgrade_v1")
CAO = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_independent_cao_v1")
P1C = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_p1c_cao_adaptation_v1")
OGDEN = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_independent_ogden_v1")
PROTOCOL_PATH = ROOT / "protocol/architecture_upgrade_frozen_protocol.json"
NT_BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
AA_ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INT = {aa: i for i, aa in enumerate(AA_ALPHABET)}
SEEDS = list(range(20261129, 20261329))
TRAIN_SEEDS = [11, 23, 37]
MAX_LEN = 256


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def load_cao():
    eligible = pd.read_csv(CAO / "protocol/cao_pc3_eligible.tsv.gz", sep="\t")
    pred = pd.read_csv(CAO / "results/pc3/predictions.tsv", sep="\t")
    merged = eligible.merge(pred, on="transcript_id", validate="one_to_one", suffixes=("", "_p"))
    genes_sorted = sorted(merged["gene_symbol"].unique(),
                          key=lambda g: hashlib.sha256(f"20261210:{g}".encode()).hexdigest())
    n_total = len(merged)
    train_target = int(round(n_total * 0.70))
    dev_target = int(round(n_total * 0.15))
    counts = {"train": 0, "dev": 0, "test": 0}
    split_map = {}
    gene_rows = merged.groupby("gene_symbol").size().to_dict()
    for gene in genes_sorted:
        size = gene_rows[gene]
        if counts["train"] < train_target:
            split_map[gene] = "train"; counts["train"] += size
        elif counts["dev"] < dev_target:
            split_map[gene] = "dev"; counts["dev"] += size
        else:
            split_map[gene] = "test"; counts["test"] += size
    merged["split"] = merged["gene_symbol"].map(split_map)
    tokens = np.zeros((len(merged), MAX_LEN), dtype=np.int64)
    mask = np.zeros((len(merged), MAX_LEN), dtype=bool)
    for i, seq in enumerate(merged["sequence"].astype(str)):
        encoded = [NT_BASES[b] for b in seq[:MAX_LEN]]
        tokens[i, :len(encoded)] = encoded
        mask[i, :len(encoded)] = True
    return merged, tokens, mask


def load_ogden():
    pool = pd.read_csv(OGDEN / "derived/ogden_aav2_liver_tropism_pool.tsv.gz", sep="\t")
    tokens = np.asarray([[AA_TO_INT[aa] for aa in seq] for seq in pool["sequence"]], dtype=np.int64)
    mask = np.ones((len(pool), tokens.shape[1]), dtype=bool)
    return pool, tokens, mask


def build_model(vocab, max_len, head):
    import torch
    from torch import nn

    class Block(nn.Module):
        def __init__(self):
            super().__init__()
            self.layer = nn.TransformerEncoderLayer(d_model=128, nhead=4, dim_feedforward=256,
                                                    dropout=0.1, activation="gelu",
                                                    batch_first=True, norm_first=True)
            self.norm = nn.LayerNorm(128)

        def forward(self, x, key_padding_mask):
            return self.norm(self.layer(x, src_key_padding_mask=key_padding_mask))

    class Model(nn.Module):
        def __init__(self):
            super().__init__()
            self.embedding = nn.Embedding(vocab + 1, 128, padding_idx=vocab)
            self.position = nn.Embedding(max_len, 128)
            self.blocks = nn.ModuleList([Block() for _ in range(2)])
            self.head_kind = head
            if head == "mse":
                self.out = nn.Linear(128, 1)
            else:
                self.out = nn.Linear(128, 4)

        def forward(self, tokens, mask):
            positions = torch.arange(tokens.shape[1], device=tokens.device).unsqueeze(0).expand(tokens.shape[0], -1)
            x = self.embedding(tokens) + self.position(positions)
            key_padding = ~mask
            for block in self.blocks:
                x = block(x, key_padding)
            valid = mask.unsqueeze(-1).float()
            pooled = (x * valid).sum(1) / valid.sum(1).clamp(min=1.0)
            return self.out(pooled)

    return Model()


def nig_nll(gamma, nu, alpha, beta, target, coeff=1e-2):
    """Normal-Inverse-Gamma NLL per Amini et al. 2020 (Deep Evidential Regression):
    NLL = 0.5*log(pi/nu) - alpha*log(2*beta*(1+nu)) + (alpha+0.5)*log(nu*(y-gamma)^2 + 2*beta*(1+nu))
          + log B(alpha, 1/2) + coeff*|y-gamma|."""
    import math
    import torch
    two_beta = 2 * beta * (1 + nu)
    t1 = 0.5 * (torch.pi / nu).log() - alpha * two_beta.log()
    t2 = (alpha + 0.5) * (nu * (target - gamma) ** 2 + two_beta).log()
    log_beta_fn = alpha.lgamma() + math.lgamma(0.5) - (alpha + 0.5).lgamma()
    nll = t1 + t2 + log_beta_fn
    reg = coeff * (target - gamma).abs()
    return (nll + reg).mean()


def evaluate_dev(model, dev_tokens, dev_mask, dev_y, head, nn, batch=512):
    import torch
    total, count = 0.0, 0
    for start in range(0, len(dev_tokens), batch):
        tokens = dev_tokens[start:start + batch]
        mask = dev_mask[start:start + batch]
        target = dev_y[start:start + batch]
        output = model(tokens, mask)
        if head == "mse":
            loss = nn.functional.mse_loss(output.squeeze(-1), target)
        else:
            gamma, nu_raw, alpha_raw, beta_raw = output[:, 0], output[:, 1], output[:, 2], output[:, 3]
            nu = nn.functional.softplus(nu_raw) + 1e-3
            alpha = nn.functional.softplus(alpha_raw) + 1 + 1e-3
            beta = nn.functional.softplus(beta_raw) + 1e-3
            loss = nig_nll(gamma, nu, alpha, beta, target)
        total += float(loss) * len(target)
        count += len(target)
    return total / count


def cmd_train(args):
    protocol = json.loads(PROTOCOL_PATH.read_text())
    recorded = ROOT / "protocol/arch_protocol_sha256.txt"
    digest = sha256(PROTOCOL_PATH)
    if recorded.exists():
        assert recorded.read_text().strip() == digest, "protocol hash changed after freezing"
    else:
        recorded.write_text(digest + "\n")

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

    surface = args.surface
    if surface == "cao_pc3":
        frame, tokens, mask = load_cao()
        vocab, batch_size, max_len = 4, 64, MAX_LEN
    else:
        frame, tokens, mask = load_ogden()
        vocab, batch_size, max_len = 20, 512, tokens.shape[1]
    labels_all = frame["endpoint_log2_tropism" if surface == "ogden" else "endpoint_te"].to_numpy(dtype=float)
    train_idx = np.flatnonzero((frame["split"] == "train").to_numpy())
    dev_idx = np.flatnonzero((frame["split"] == "dev").to_numpy())
    y_mean = float(labels_all[train_idx].mean())
    y_std = float(labels_all[train_idx].std())

    seed = args.seed
    torch.manual_seed(seed)
    np.random.seed(seed)
    model = build_model(vocab, max_len, args.head).to(device)
    optimizer = torch.optim.AdamW(model.parameters(), lr=0.001, weight_decay=0.0001)
    generator = torch.Generator().manual_seed(seed)
    loader = DataLoader(
        TensorDataset(torch.from_numpy(tokens[train_idx]), torch.from_numpy(mask[train_idx]),
                      torch.from_numpy(((labels_all[train_idx] - y_mean) / y_std)).float()),
        batch_size=batch_size, shuffle=True, generator=generator)
    dev_tokens = torch.from_numpy(tokens[dev_idx]).to(device)
    dev_mask = torch.from_numpy(mask[dev_idx]).to(device)
    dev_y = torch.from_numpy(((labels_all[dev_idx] - y_mean) / y_std)).float().to(device)

    out_dir = ROOT / f"results/{surface}/{args.head}/seed_{seed}"
    out_dir.mkdir(parents=True, exist_ok=True)
    best, best_epoch, stale = float("inf"), 0, 0
    history = []
    for epoch in range(1, 301):
        model.train()
        total = 0.0
        for batch_tokens, batch_mask, batch_y in loader:
            batch_tokens, batch_mask, batch_y = batch_tokens.to(device), batch_mask.to(device), batch_y.to(device)
            optimizer.zero_grad(set_to_none=True)
            output = model(batch_tokens, batch_mask)
            if args.head == "mse":
                loss = nn.functional.mse_loss(output.squeeze(-1), batch_y)
            else:
                gamma, nu_raw, alpha_raw, beta_raw = output[:, 0], output[:, 1], output[:, 2], output[:, 3]
                nu = nn.functional.softplus(nu_raw) + 1e-3
                alpha = nn.functional.softplus(alpha_raw) + 1 + 1e-3
                beta = nn.functional.softplus(beta_raw) + 1e-3
                loss = nig_nll(gamma, nu, alpha, beta, batch_y)
            loss.backward()
            optimizer.step()
            total += float(loss.detach()) * len(batch_y)
        model.eval()
        with torch.no_grad():
            dev_loss = evaluate_dev(model, dev_tokens, dev_mask, dev_y, args.head, nn, batch=512)
        history.append({"epoch": epoch, "train_loss": total / len(train_idx), "dev_loss": dev_loss})
        if dev_loss < best - 1e-6:
            best, best_epoch, stale = dev_loss, epoch, 0
            torch.save({"seed": seed, "head": args.head, "surface": surface, "best_epoch": best_epoch,
                        "dev_loss": best, "y_mean": y_mean, "y_std": y_std,
                        "state_dict": {k: v.detach().cpu() for k, v in model.state_dict().items()}},
                       out_dir / "best.pt")
        else:
            stale += 1
        if stale >= 15:
            break
    if stale < 15:
        raise RuntimeError(f"{surface}/{args.head}/seed {seed} reached epoch limit without convergence")
    pd.DataFrame(history).to_csv(out_dir / "history.tsv", sep="\t", index=False)
    result = {"seed": seed, "head": args.head, "surface": surface, "best_epoch": best_epoch,
              "best_dev_loss": best, "converged": True,
              "checkpoint_sha256": sha256(out_dir / "best.pt"),
              "train_label_normalization": {"mean": y_mean, "std": y_std},
              "device": str(device), "gpu": torch.cuda.get_device_name(0),
              "max_memory_allocated_bytes": torch.cuda.max_memory_allocated(device)}
    dump_json(result, out_dir / "result.json")
    print(json.dumps(result, indent=1))


def predict_surface(surface):
    import torch
    from torch import nn
    device = torch.device("cuda:0")
    if surface == "cao_pc3":
        frame, tokens, mask = load_cao()
        vocab, max_len = 4, MAX_LEN
    else:
        frame, tokens, mask = load_ogden()
        vocab, max_len = 20, tokens.shape[1]
    outputs = {}
    for head in ("mse", "edl"):
        members, epistemic, aleatoric = [], [], []
        for seed in TRAIN_SEEDS:
            checkpoint = torch.load(ROOT / f"results/{surface}/{head}/seed_{seed}/best.pt",
                                    map_location="cpu", weights_only=False)
            model = build_model(vocab, max_len, head).to(device).eval()
            model.load_state_dict(checkpoint["state_dict"])
            if any(not p.is_cuda for p in model.parameters()):
                raise RuntimeError("CPU model fallback")
            chunks = []
            with torch.inference_mode():
                for start in range(0, len(tokens), 1024):
                    x = torch.from_numpy(tokens[start:start + 1024]).to(device)
                    m = torch.from_numpy(mask[start:start + 1024]).to(device)
                    chunk = model(x, m)
                    if chunk.device != device:
                        raise RuntimeError("CPU output fallback")
                    chunks.append(chunk.detach().cpu().numpy())
            out = np.concatenate(chunks)
            if head == "mse":
                members.append(out[:, 0] * checkpoint["y_std"] + checkpoint["y_mean"])
            else:
                gamma = out[:, 0] * checkpoint["y_std"] + checkpoint["y_mean"]
                nu = nn.functional.softplus(torch.from_numpy(out[:, 1])).numpy() + 1e-3
                alpha = nn.functional.softplus(torch.from_numpy(out[:, 2])).numpy() + 1 + 1e-3
                beta = nn.functional.softplus(torch.from_numpy(out[:, 3])).numpy() + 1e-3
                members.append(gamma)
                aleatoric.append(beta / (alpha - 1))
                epistemic.append(beta / (nu * (alpha - 1)))
            torch.cuda.synchronize(device)
        outputs[f"transformer_{head}"] = np.stack(members).mean(axis=0)
        if head == "edl":
            outputs["edl_epistemic"] = np.stack(epistemic).mean(axis=0)
            outputs["edl_aleatoric"] = np.stack(aleatoric).mean(axis=0)
    return frame, outputs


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


def sign_p(values, replicates):
    return min(1.0, 2 * min(((values >= 0).sum() + 1) / (replicates + 1),
                            ((values <= 0).sum() + 1) / (replicates + 1)))


def cmd_evaluate(args):
    protocol = json.loads(PROTOCOL_PATH.read_text())
    recorded = ROOT / "protocol/arch_protocol_sha256.txt"
    digest = sha256(PROTOCOL_PATH)
    if recorded.exists():
        assert recorded.read_text().strip() == digest, "protocol hash changed after freezing"
    else:
        recorded.write_text(digest + "\n")
    surface = args.surface
    run_dir = ROOT / f"results/{surface}"
    run_dir.mkdir(parents=True, exist_ok=True)
    os.environ["CUDA_VISIBLE_DEVICES"] = "0"
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    import torch
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA required")
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False

    frame, new_scores = predict_surface(surface)
    labels_all = frame["endpoint_log2_tropism" if surface == "ogden" else "endpoint_te"].to_numpy(dtype=float)
    test_mask = (frame["split"] == "test").to_numpy()
    dev_mask = (frame["split"] == "dev").to_numpy()
    endpoint_col = "endpoint_log2_tropism" if surface == "ogden" else "endpoint_te"
    id_col = "sequence" if surface == "ogden" else "transcript_id"
    cluster_col = "component_id" if surface == "ogden" else "gene_symbol"

    arms = {"random_n": None, "transformer_mse": new_scores["transformer_mse"][test_mask],
            "transformer_edl": new_scores["transformer_edl"][test_mask]}
    if surface == "cao_pc3":
        arms["frozen_incumbent"] = frame["prediction"].to_numpy(dtype=float)[test_mask]
    else:
        cnn = pd.read_csv(OGDEN / "results/test_predictions.tsv", sep="\t")
        cnn_scores = cnn["prediction"].to_numpy(dtype=float)
        arms["cnn_incumbent"] = cnn_scores
        ridge = pd.read_csv(OGDEN / "derived/ridge_predictions.tsv", sep="\t")
        ridge = ridge.loc[(ridge["split"] == "test").to_numpy()].reset_index(drop=True)
        if len(ridge) != int(test_mask.sum()):
            raise RuntimeError("Ridge test row count mismatch")
        arms["ridge_baseline"] = ridge["prediction"].to_numpy(dtype=float)

    test_labels = labels_all[test_mask]
    test_ids = frame.loc[test_mask, id_col].astype(str).tolist()
    test_clusters = frame.loc[test_mask, cluster_col].astype(str).tolist()
    test_perms = [order_for_seed(int(test_mask.sum()), seed) for seed in SEEDS]
    arm_regrets = {}
    for name, scores in arms.items():
        regrets, _ = selected_regrets(test_labels, scores, test_ids, test_perms)
        arm_regrets[name] = regrets

    cluster_list = sorted(set(test_clusters))
    cluster_rows = [np.asarray([i for i, c in enumerate(test_clusters) if c == cl], dtype=int)
                    for cl in cluster_list]
    rng = np.random.default_rng(20261212 if surface == "cao_pc3" else 20261213)
    replicates = 10000 if surface == "cao_pc3" else 2000
    boot = {name: np.empty(replicates) for name in arms}
    for b in range(replicates):
        sampled = rng.integers(0, len(cluster_list), size=len(cluster_list))
        indices = np.concatenate([cluster_rows[i] for i in sampled])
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
            print(f"[{surface}] bootstrap {b + 1}/{replicates}", flush=True)

    def arm_summary(name):
        regrets = arm_regrets[name]
        random_regret = float(arm_regrets["random_n"].mean())
        arm_regret = float(regrets.mean())
        relative = 100.0 * (random_regret - arm_regret) / random_regret
        entry = {"mean_regret": arm_regret,
                 "regret_ci95": [float(x) for x in np.percentile(boot[name], [2.5, 97.5])],
                 "random_regret_mean": random_regret,
                 "relative_regret_reduction_pct": relative}
        if name not in ("random_n",):
            scores = arms[name]
            entry["tail_recall_decile"], entry["k_decile"] = tail_recall(test_labels, scores)
            entry["global_spearman"] = float(stats.spearmanr(scores, test_labels).statistic)
        return entry

    arm_results = {name: arm_summary(name) for name in arms}

    def contrast(name_a, name_b):
        point = float(arm_regrets[name_b].mean() - arm_regrets[name_a].mean())
        distribution = boot[name_b] - boot[name_a]
        ci = [float(x) for x in np.percentile(distribution, [2.5, 97.5])]
        p = sign_p(distribution, replicates)
        return {"delta": point, "ci95": ci, "p_two_sided_sign": float(p),
                "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}

    contrasts = {}
    best_new = max(("transformer_mse", "transformer_edl"),
                   key=lambda n: arm_results[n]["relative_regret_reduction_pct"])
    incumbent = "frozen_incumbent" if surface == "cao_pc3" else "cnn_incumbent"
    contrasts[f"{best_new}_minus_{incumbent}"] = contrast(incumbent, best_new)
    contrasts[f"{best_new}_minus_random"] = contrast("random_n", best_new)
    contrasts["transformer_edl_minus_transformer_mse"] = contrast("transformer_mse", "transformer_edl")

    # H-ARCH-3: EDL epistemic shift dev vs test
    epistemic = new_scores["edl_epistemic"]
    dev_epistemic = epistemic[dev_mask]
    test_epistemic = epistemic[test_mask]
    rng_shift = np.random.default_rng(20261214)
    observed = float(test_epistemic.mean() - dev_epistemic.mean())
    combined = np.concatenate([dev_epistemic, test_epistemic])
    n_dev = len(dev_epistemic)
    count = 0
    for _ in range(20000):
        perm = rng_shift.permutation(len(combined))
        if combined[perm[n_dev:]].mean() - combined[perm[:n_dev]].mean() >= observed:
            count += 1
    shift_p = (count + 1) / 20001

    hypotheses = {
        "H-ARCH-1_cao": bool(surface == "cao_pc3"
                             and arm_results[best_new]["relative_regret_reduction_pct"] >= 10.0
                             and arm_results[best_new]["regret_ci95"][1] < 0
                             and arm_results[best_new].get("tail_recall_decile", 0) >= 0.154 + 0.05),
        "H-ARCH-2_ogden": bool(surface == "ogden"
                               and arm_results[best_new]["relative_regret_reduction_pct"] >= 39.5),
        "H-ARCH-3_edl_shift": bool(shift_p < 0.05 and observed > 0),
    }
    summary = {
        "analysis_id": protocol["analysis_id"],
        "surface": surface,
        "best_new_architecture": best_new,
        "test_constructs": int(test_mask.sum()),
        "test_clusters": len(cluster_list),
        "algorithm_seeds": len(SEEDS),
        "bootstrap_replicates": replicates,
        "arms": arm_results,
        "contrasts": contrasts,
        "edl_shift": {"dev_epistemic_mean": float(dev_epistemic.mean()),
                      "test_epistemic_mean": float(test_epistemic.mean()),
                      "observed_difference": observed, "permutation_p": shift_p},
        "hypotheses": hypotheses,
        "success_rule": protocol["hypotheses"],
        "statistical_compute": "CPU only; CUDA used exclusively for model training and inference",
        "outer_tuning": False,
        "negative_results_retained": True,
    }
    dump_json(summary, run_dir / "summary.json")
    print(json.dumps({"surface": surface, "best_new": best_new,
                      "arms": {k: {"regret": round(v["mean_regret"], 4),
                                   "rel_pct": round(v["relative_regret_reduction_pct"], 3),
                                   "recall": v.get("tail_recall_decile"),
                                   "ci95": [round(x, 4) for x in v["regret_ci95"]]}
                               for k, v in arm_results.items()},
                      "contrasts": {k: {"delta": round(v["delta"], 4),
                                        "ci95": [round(x, 4) for x in v["ci95"]],
                                        "p": v["p_two_sided_sign"]} for k, v in contrasts.items()},
                      "edl_shift": {"dev": round(float(dev_epistemic.mean()), 6),
                                    "test": round(float(test_epistemic.mean()), 6),
                                    "p": shift_p},
                      "hypotheses": hypotheses}, indent=1), flush=True)


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="command", required=True)
    p_train = sub.add_parser("train")
    p_train.add_argument("--surface", required=True, choices=["cao_pc3", "ogden"])
    p_train.add_argument("--head", required=True, choices=["mse", "edl"])
    p_train.add_argument("--seed", type=int, required=True, choices=[11, 23, 37])
    p_eval = sub.add_parser("evaluate")
    p_eval.add_argument("--surface", required=True, choices=["cao_pc3", "ogden"])
    args = parser.parse_args()
    if args.command == "train":
        cmd_train(args)
    else:
        cmd_evaluate(args)


if __name__ == "__main__":
    sys.exit(main())
