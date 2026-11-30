#!/usr/bin/env python3
"""HEK N50 v2 diagnosis round 2: TRAIN/DEV only.

(a) cluster-level leave-one-cluster-out CV for ridge alpha (fixes the v1 row-cut
    internal split that leaks partial clusters into internal validation);
(b) small CNN prototype trained on TRAIN only, early stopping on a train-internal
    cluster sub-split; evaluated on dev.
No test labels/scores are read.
"""
import hashlib
import json
import os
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
ALPHAS = [1.0, 10.0, 100.0, 1000.0, 10000.0]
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


def ridge_fit(features, labels, alpha):
    gram = features.T @ features + alpha * np.eye(features.shape[1])
    return np.linalg.solve(gram, features.T @ labels)


def load_frame():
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
    return pd.DataFrame({"id": merged["sequence_id"], "sequence": merged["utr50_x"],
                         "label": merged["measured_rl"], "proxy": merged["proxy_mean"],
                         "cluster": merged["pool_id"]})


def split_masks(frame):
    clusters_sorted = sorted(frame["cluster"].unique(),
                             key=lambda c: hashlib.sha256(f"{SEED_SPLIT}:{c}".encode()).hexdigest())
    n_cl = len(clusters_sorted)
    n_train = int(round(n_cl * 0.5))
    n_dev = int(round(n_cl * 0.25))
    train_clusters = clusters_sorted[:n_train]
    dev_clusters = clusters_sorted[n_train:n_train + n_dev]
    train_mask = frame["cluster"].isin(set(train_clusters)).to_numpy()
    dev_mask = frame["cluster"].isin(set(dev_clusters)).to_numpy()
    return train_mask, dev_mask, train_clusters


def dev_stats(name, sc, frame, dev_mask, dev_labels, dev_ids, dev_perms, random_dev, train_mask, labels_all):
    dev_sc = sc[dev_mask]
    reg = float(selected_regrets(dev_labels, dev_sc, dev_ids, dev_perms).mean())
    return {
        "dev_tail_recall": float(tail_recall(dev_labels, dev_sc)),
        "dev_regret": reg,
        "dev_rel_reduction_pct": float(100 * (random_dev - reg) / random_dev),
        "dev_spearman": float(stats.spearmanr(dev_sc, dev_labels).statistic),
        "train_spearman": float(stats.spearmanr(sc[train_mask], labels_all[train_mask]).statistic),
    }


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    frame = load_frame()
    train_mask, dev_mask, train_clusters = split_masks(frame)
    labels_all = frame["label"].to_numpy(dtype=float)
    ids_all = frame["id"].astype(str).tolist()
    seqs = frame["sequence"].astype(str).tolist()
    dev_labels = labels_all[dev_mask]
    dev_ids = [ids_all[i] for i in np.flatnonzero(dev_mask)]
    dev_perms = [order_for_seed(len(dev_labels), s) for s in SEEDS]
    random_dev = float(selected_regrets(dev_labels, None, dev_ids, dev_perms).mean())

    feat = {
        "onehot": np.stack([onehot_features(s) for s in seqs]),
        "kmer": np.stack([kmer_features(s) for s in seqs]),
        "simple": np.stack([simple_features(s) for s in seqs]),
    }
    report = {"arms_dev": {}, "alpha_cv": {}}
    train_clusters_arr = frame["cluster"].to_numpy()
    for name, features in feat.items():
        # leave-one-cluster-out CV within TRAIN
        cv_mse = {a: [] for a in ALPHAS}
        for held in train_clusters:
            fit_mask = train_mask & (train_clusters_arr != held)
            val_mask = train_mask & (train_clusters_arr == held)
            for a in ALPHAS:
                w = ridge_fit(features[fit_mask], labels_all[fit_mask], a)
                cv_mse[a].append(float(np.mean((features[val_mask] @ w - labels_all[val_mask]) ** 2)))
        mean_mse = {a: float(np.mean(v)) for a, v in cv_mse.items()}
        best_alpha = min(mean_mse, key=mean_mse.get)
        w = ridge_fit(features[train_mask], labels_all[train_mask], best_alpha)
        sc = features @ w
        report["alpha_cv"][name] = {"loo_cluster_mse": mean_mse, "chosen": best_alpha}
        report["arms_dev"][name + "_clustercv"] = dev_stats(name, sc, frame, dev_mask, dev_labels, dev_ids, dev_perms, random_dev, train_mask, labels_all)

    # small CNN, train-only, early stop on internal cluster sub-split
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
    assert torch.cuda.is_available()

    tokens = np.asarray([[BASES[c] for c in s] for s in seqs], dtype=np.int64)
    inner_sorted = sorted(train_clusters, key=lambda c: hashlib.sha256(f"{SEED_SPLIT + 7}:{c}".encode()).hexdigest())
    inner_val_clusters = set(inner_sorted[-2:])
    inner_fit = train_mask & ~frame["cluster"].isin(inner_val_clusters).to_numpy()
    inner_val = train_mask & frame["cluster"].isin(inner_val_clusters).to_numpy()

    class SmallCNN(nn.Module):
        def __init__(self):
            super().__init__()
            self.conv1 = nn.Conv1d(4, 32, kernel_size=5, padding=2)
            self.conv2 = nn.Conv1d(32, 32, kernel_size=3, padding=1)
            self.act = nn.GELU()
            self.head = nn.Linear(32, 1)

        def forward(self, x):
            h = nn.functional.one_hot(x, num_classes=4).float().transpose(1, 2)
            h = self.act(self.conv1(h))
            h = self.act(self.conv2(h))
            h = h.mean(dim=2)
            return self.head(h).squeeze(-1)

    y_mean = float(labels_all[inner_fit].mean())
    y_std = float(labels_all[inner_fit].std())
    members, cnn_meta = [], []
    for seed in (11, 23, 37):
        torch.manual_seed(seed)
        model = SmallCNN().to(device)
        opt = torch.optim.Adam(model.parameters(), lr=1e-3, weight_decay=1e-4)
        x_fit = torch.from_numpy(tokens[inner_fit]).to(device)
        y_fit = torch.from_numpy(((labels_all[inner_fit] - y_mean) / y_std).astype(np.float32)).to(device)
        x_val = torch.from_numpy(tokens[inner_val]).to(device)
        y_val = torch.from_numpy(((labels_all[inner_val] - y_mean) / y_std).astype(np.float32)).to(device)
        rng = np.random.default_rng(seed)
        best_val, best_state, best_epoch, patience = float("inf"), None, -1, 0
        n_fit = int(inner_fit.sum())
        for epoch in range(200):
            model.train()
            perm = rng.permutation(n_fit)
            for start in range(0, n_fit, 64):
                idx = perm[start:start + 64]
                opt.zero_grad()
                loss = nn.functional.mse_loss(model(x_fit[idx]), y_fit[idx])
                loss.backward()
                opt.step()
            model.eval()
            with torch.inference_mode():
                val = float(nn.functional.mse_loss(model(x_val), y_val).item())
            if val < best_val - 1e-5:
                best_val, best_epoch, patience = val, epoch, 0
                best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
            else:
                patience += 1
                if patience >= 20:
                    break
        model.load_state_dict(best_state)
        model.eval()
        chunks = []
        with torch.inference_mode():
            for start in range(0, len(tokens), 512):
                chunks.append(model(torch.from_numpy(tokens[start:start + 512]).to(device)).detach().cpu().numpy())
        members.append(np.concatenate(chunks) * y_std + y_mean)
        cnn_meta.append({"seed": seed, "best_epoch": best_epoch, "inner_val_mse_scaled": best_val})
        torch.cuda.synchronize(device)
    cnn_sc = np.stack(members).mean(axis=0)
    report["cnn_meta"] = cnn_meta
    report["arms_dev"]["cnn_trainonly"] = dev_stats("cnn", cnn_sc, frame, dev_mask, dev_labels, dev_ids, dev_perms, random_dev, train_mask, labels_all)
    report["dev_random_regret"] = random_dev
    report["actual_cuda"] = True
    (OUT / "diagnosis2_train_dev.json").write_text(json.dumps(report, indent=1) + "\n")
    np.save(OUT / "cnn_trainonly_dev_scores.npy", cnn_sc)
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()