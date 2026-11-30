#!/usr/bin/env python3
"""RGS multi-surface v2: five additional frozen surfaces under the v1.1 gate protocol.

Subtask A: gse304851_gck (external GCK Y2H DMS) as surface 8.
Subtask B: eligibility audit + gate evaluation of scenario_gb1 / scenario_gfp / scenario_aav9
           (new estimators on frozen artifacts; original artifacts never modified).
Subtask C: cao_pc3_upgrade with the frozen transformer-EDL ensemble as the primary arm.

Protocol: checks/v11_methods/rgs_multisurface_v2_frozen_protocol.json (SHA-256 frozen).
Commands:
  audit      eligibility audit + input hashes + estimator self-tests (no test labels read)
  gates      load all surfaces, round-1 anchors, dev-only gate calibration, cache scores
  test NAME  test evaluation of one surface (asserts gate matches the frozen gate audit)
  summarize  combine v1 + v2 into the delivery summary table
  all        audit -> gates -> test each -> summarize
"""
import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy import stats

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_rgs_multisurface_v2"
V1 = TEAMS / "paper1_rgs_multisurface_v1"
SEEDS = list(range(20261129, 20261329))
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
AA = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INT = {a: i for i, a in enumerate(AA)}
SURFACES = ["gse304851_gck", "scenario_gb1", "scenario_gfp", "scenario_aav9", "cao_pc3_upgrade"]
BOOT_SEEDS = {"gse304851_gck": 20261281, "scenario_gb1": 20261412, "scenario_gfp": 20261422,
              "scenario_aav9": 20261432, "cao_pc3_upgrade": 20261215}
REPLICATES = 5000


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
    values[258] = max((len(p) for p in sequence.replace("A", " ").replace("C", " ").replace("G", " ").split()), default=0) / 50
    return values


def order_for_seed(n, seed):
    return np.random.default_rng(seed).permutation(n)


def oracle_index(labels, ids):
    return int(np.lexsort((np.arange(len(labels)), np.asarray(ids), -labels))[0])


def choose(order, scores, ids, cap=16):
    return sorted(order[:cap], key=lambda i: (-scores[i], ids[i], int(i)))[0]


def selected_regrets(labels, scores, ids, perms, oracle_value=None):
    if oracle_value is None:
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


def sign_p(values, replicates):
    return min(1.0, 2 * min(((values >= 0).sum() + 1) / (replicates + 1),
                            ((values <= 0).sum() + 1) / (replicates + 1)))


def conformal_cover_quantile(labels, scores, alpha=0.1):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    true_top = np.argsort(-labels, kind="stable")[:k]
    ranks = np.empty(n, dtype=int)
    ranks[np.argsort(-scores, kind="stable")] = np.arange(1, n + 1)
    elite_ranks = np.sort(ranks[true_top])
    m = len(elite_ranks)
    q = min(int(np.ceil((m + 1) * (1 - alpha))), m)
    return int(elite_ranks[q - 1]), k


def onehot_protein(seqs, maxlen):
    x = np.zeros((len(seqs), maxlen * 20), dtype=np.float64)
    for i, s in enumerate(seqs):
        for j, ch in enumerate(s[:maxlen]):
            if ch in AA_TO_INT:
                x[i, j * 20 + AA_TO_INT[ch]] = 1.0
    return x


def fit_fallback(features, labels, train_mask, cluster_keys, internal_seed):
    train_clusters = np.asarray(cluster_keys)[train_mask]
    select_rank = np.asarray([hashlib.sha256(f"{internal_seed}:{c}".encode()).hexdigest() for c in train_clusters])
    order = np.argsort(select_rank, kind="stable")
    cut = int(0.8 * len(order))
    best_alpha, best_mse = None, float("inf")
    for alpha in ALPHAS:
        w = ridge_fit(features[train_mask][order[:cut]], labels[train_mask][order[:cut]], alpha)
        mse = float(np.mean((features[train_mask][order[cut:]] @ w - labels[train_mask][order[cut:]]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    w = ridge_fit(features[train_mask], labels[train_mask], best_alpha)
    return features @ w, best_alpha


def cuda_setup():
    os.environ["CUDA_VISIBLE_DEVICES"] = "0"
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    import torch
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA required; CPU silent fallback forbidden")
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    return torch.device("cuda:0")


def wait_cuda_memory(min_free_bytes=700_000_000, tries=80, wait=15):
    import time
    import torch
    for t in range(tries):
        free, _ = torch.cuda.mem_get_info()
        if free >= min_free_bytes:
            return free
        print(f"waiting for GPU memory: free={free/1e9:.2f}GB < {min_free_bytes/1e9:.2f}GB ({t+1}/{tries})", flush=True)
        time.sleep(wait)
    raise RuntimeError("GPU memory never became available")


def with_cuda_retry(fn, *args, tries=40, wait=15, **kwargs):
    import time
    import torch
    for t in range(tries):
        try:
            return fn(*args, **kwargs)
        except torch.cuda.OutOfMemoryError:
            torch.cuda.empty_cache()
            print(f"CUDA OOM in {getattr(fn, '__name__', fn)}; retry {t+1}/{tries} after {wait}s", flush=True)
            time.sleep(wait)
    raise RuntimeError(f"CUDA OOM persisted in {getattr(fn, '__name__', fn)}")


# ---------------------------------------------------------------------------
# Surface loaders. Each returns a dict with:
#   frame: id/label/proxy/cluster/split ; fallback_features ; internal_seed ;
#   dev_std (per dev row) ; anchors (dict of round-1 checks) ; extra (reference arm)
# ---------------------------------------------------------------------------

def load_gse304851(device):
    import torch
    root = TEAMS / "paper1_gse304851_external_benefit_v1"
    frame = pd.read_csv(root / "derived/gse304851_derived.tsv.gz", sep="\t")
    positions = sorted(frame["pos"].unique(),
                       key=lambda p: hashlib.sha256(f"20261280:{p}".encode()).hexdigest())
    n = len(positions)
    n_train, n_dev = int(round(n * 0.7)), int(round(n * 0.15))
    train_p = set(positions[:n_train])
    dev_p = set(positions[n_train:n_train + n_dev])
    split = np.where(frame["pos"].isin(train_p), "train",
                     np.where(frame["pos"].isin(dev_p), "dev", "test"))
    maxlen = max(len(s) for s in frame["sequence"])
    X = onehot_protein(frame["sequence"].tolist(), maxlen)
    y = frame["score"].to_numpy(dtype=float)
    train_mask = split == "train"
    w = ridge_fit(X[train_mask], y[train_mask], 1000.0)
    proxy = X @ w
    # fallback: position-independent directed substitution type (intercept + 380)
    vocab = [f"{a}0{b}" for a in AA for b in AA if a != b]
    fmap = {t: i + 1 for i, t in enumerate(vocab)}
    F = np.zeros((len(frame), len(vocab) + 1), dtype=np.float64)
    F[:, 0] = 1.0
    for i, (ref, alt) in enumerate(zip(frame["ref"], frame["alt"])):
        if ref in AA_TO_INT and alt in AA_TO_INT and ref != alt:
            F[i, fmap[f"{ref}0{alt}"]] += 1.0
    # uncertainty: 5 train-position-bootstrap one-hot ridges (alpha=1000 frozen)
    dev_mask = split == "dev"
    train_positions = sorted(frame.loc[train_mask, "pos"].unique())
    pos_rows = {p: np.flatnonzero((frame["pos"] == p).to_numpy() & train_mask) for p in train_positions}
    members = []
    for seed in range(20261400, 20261405):
        rng = np.random.default_rng(seed)
        sampled = rng.integers(0, len(train_positions), size=len(train_positions))
        rows = np.concatenate([pos_rows[train_positions[i]] for i in sampled])
        wb = ridge_fit(X[rows], y[rows], 1000.0)
        members.append(X[dev_mask] @ wb)
    dev_std = np.stack(members).std(axis=0)
    out = pd.DataFrame({"id": frame["hgvs"].astype(str), "label": y, "proxy": proxy,
                        "cluster": frame["pos"].astype(str), "split": split})
    anchors = {"v1_summary": json.loads((root / "results/summary.json").read_text())}
    return {"frame": out, "fallback_features": F, "internal_seed": 20261281,
            "dev_std": dev_std, "anchors": anchors, "extra": {}}


def gb1_substitution_features(mutants, vocabulary):
    import re
    pattern = re.compile(r"^([A-Z])([0-9]+)([A-Z])$")
    fmap = {t: i + 1 for i, t in enumerate(vocabulary[1:])}
    F = np.zeros((len(mutants), len(vocabulary)), dtype=np.float64)
    F[:, 0] = 1.0
    for row, mutant in enumerate(mutants):
        for token in str(mutant).split(":"):
            m = pattern.fullmatch(token)
            if m is None:
                raise ValueError(f"Invalid mutant token: {mutant}")
            key = f"{m.group(1)}0{m.group(3)}"
            F[row, fmap[key]] += 1.0
    return F


def gb1_positions(mutant):
    import re
    return tuple(sorted(int(re.fullmatch(r"[A-Z]([0-9]+)[A-Z]", t).group(1))
                        for t in str(mutant).split(":")))


def load_gb1(device):
    import torch
    root = TEAMS / "scenario_gb1_v1"
    config = json.loads((root / "frozen/frozen_config.json").read_text())
    vocabulary = config["feature_vocabulary"]
    seeds = config["seeds"]
    weights = []
    for seed in seeds:
        path = root / f"frozen/additive_ridge_seed_{seed}.npy"
        assert sha256(path) == config["models"][str(seed)], "frozen model hash mismatch"
        weights.append(np.load(path))
    weights = np.stack(weights)  # (5, 381)

    def score_cuda(mutants):
        F = gb1_substitution_features(mutants, vocabulary)
        Ft = torch.from_numpy(F).to(device)
        per_seed = []
        for w in weights:
            wt = torch.from_numpy(w).to(device)
            s = (Ft @ wt).detach().cpu().numpy()
            per_seed.append(s)
        torch.cuda.synchronize(device)
        return np.stack(per_seed)  # (5, n)

    test_pools = json.loads((root / "data/evaluator/test_pools.json").read_text())
    test_mutants, test_clusters = [], []
    for pool in test_pools:
        for mutant in pool["mutants"]:
            test_mutants.append(mutant)
            test_clusters.append(pool["pool_id"])
    labels_df = pd.read_csv(root / "data/evaluator/test_labels.csv")
    label_map = dict(zip(labels_df["mutant"], labels_df["DMS_score"]))
    frozen = np.load(root / "predictions/test_predictions.npz", allow_pickle=True)
    frozen_mutants = frozen["mutants"].astype(str).tolist()
    # round-1 anchor: recompute on the FULL frozen test order/shape, then subset to pools
    recomputed = score_cuda(frozen_mutants)
    max_diff = float(np.abs(recomputed - frozen["scores"]).max())
    assert max_diff == 0.0, f"GB1 frozen test score mismatch: {max_diff}"
    frozen_map = {m: recomputed[:, i] for i, m in enumerate(frozen_mutants)}
    frozen_per_seed = np.stack([frozen_map[m] for m in test_mutants], axis=1)  # (5, n_test)
    test_proxy = frozen_per_seed.mean(axis=0)
    test_labels = np.asarray([label_map[m] for m in test_mutants], dtype=float)

    dev_df = pd.read_csv(root / "data/roles/dev.csv")
    dev_mutants = dev_df["mutant"].tolist()
    dev_per_seed = score_cuda(dev_mutants)
    dev_proxy = dev_per_seed.mean(axis=0)
    dev_std = dev_per_seed.std(axis=0)
    dev_pools = json.loads((root / "data/pools/dev_pools.json").read_text())
    dev_pool_map = {m: p["pool_id"] for p in dev_pools for m in p["mutants"]}
    # dev.csv also contains 95 single mutants outside the double-mutant pools;
    # assign them a position-key cluster (dev clusters do not enter the estimator)
    dev_clusters = [dev_pool_map.get(m, "_".join(map(str, gb1_positions(m)))) for m in dev_mutants]

    train_df = pd.read_csv(root / "data/roles/train.csv")
    train_mutants = train_df["mutant"].tolist()
    # fallback: target-AA one-hot (intercept + 20)
    import re
    pattern = re.compile(r"^([A-Z])([0-9]+)([A-Z])$")
    F_train = np.zeros((len(train_mutants), 21), dtype=np.float64)
    F_train[:, 0] = 1.0
    for row, mutant in enumerate(train_mutants):
        for token in str(mutant).split(":"):
            m = pattern.fullmatch(token)
            F_train[row, 1 + AA_TO_INT[m.group(3)]] += 1.0
    F_dev = np.zeros((len(dev_mutants), 21), dtype=np.float64)
    F_dev[:, 0] = 1.0
    for row, mutant in enumerate(dev_mutants):
        for token in str(mutant).split(":"):
            m = pattern.fullmatch(token)
            F_dev[row, 1 + AA_TO_INT[m.group(3)]] += 1.0
    F_test = np.zeros((len(test_mutants), 21), dtype=np.float64)
    F_test[:, 0] = 1.0
    for row, mutant in enumerate(test_mutants):
        for token in str(mutant).split(":"):
            m = pattern.fullmatch(token)
            F_test[row, 1 + AA_TO_INT[m.group(3)]] += 1.0
    F = np.concatenate([F_train, F_dev, F_test])
    labels = np.concatenate([train_df["DMS_score"].to_numpy(dtype=float),
                             dev_df["DMS_score"].to_numpy(dtype=float), test_labels])
    proxy = np.concatenate([np.full(len(train_mutants), np.nan), dev_proxy, test_proxy])
    clusters = np.concatenate([np.asarray([("_".join(map(str, gb1_positions(m)))) for m in train_mutants]),
                               np.asarray(dev_clusters), np.asarray(test_clusters)])
    ids = np.concatenate([np.asarray(train_mutants), np.asarray(dev_mutants), np.asarray(test_mutants)])
    split = np.concatenate([np.full(len(train_mutants), "train"),
                            np.full(len(dev_mutants), "dev"), np.full(len(test_mutants), "test")])
    out = pd.DataFrame({"id": ids, "label": labels, "proxy": proxy, "cluster": clusters, "split": split})
    anchors = {"frozen_test_score_max_abs_diff": max_diff,
               "test_pools": len(test_pools), "test_variants": len(test_mutants),
               "dev_variants": len(dev_mutants), "train_variants": len(train_mutants)}
    return {"frame": out, "fallback_features": F, "internal_seed": 20261411,
            "dev_std": dev_std, "anchors": anchors, "extra": {}}


def load_gfp(device):
    root = TEAMS / "scenario_gfp_v1"
    low = pd.read_csv(root / "learner/low_order_labeled.csv")
    train = low.loc[low["role"] == "train"].reset_index(drop=True)
    dev = low.loc[low["role"] == "dev"].reset_index(drop=True)
    model_dir = root / "training/cnn_c32_k9_lr0.001_wd0.001_do0.1"
    dev_members = np.stack([np.load(model_dir / f"seed_{s}/dev_predictions.npy")
                            for s in (11, 23, 37, 51, 73)])
    dev_proxy = dev_members.mean(axis=0)
    dev_std = dev_members.std(axis=0)
    ens = np.load(root / "predictions/cnn_ensemble.npz", allow_pickle=True)
    test_ids = ens["variant_id"].astype(str)
    test_clusters = ens["pool_id"].astype(str)
    test_proxy = ens["prediction"].astype(float)
    labels_df = pd.read_csv(root / "evaluator/high_order_labels.csv")
    assert len(labels_df) == len(test_ids)
    label_map = dict(zip(labels_df["variant_id"].astype(str), labels_df["DMS_score"]))
    assert set(label_map) == set(test_ids)
    test_labels = np.asarray([label_map[i] for i in test_ids], dtype=float)
    high = pd.read_csv(root / "learner/high_order_sequences.csv")
    high_map = dict(zip(high["variant_id"], high["mutated_sequence"]))
    test_seqs = [high_map[i] for i in test_ids]
    maxlen = max(len(s) for s in low["mutated_sequence"])
    X_train = onehot_protein(train["mutated_sequence"].tolist(), maxlen)
    X_dev = onehot_protein(dev["mutated_sequence"].tolist(), maxlen)
    X_test = onehot_protein(test_seqs, maxlen)
    F = np.concatenate([X_train, X_dev, X_test])
    labels = np.concatenate([train["DMS_score"].to_numpy(dtype=float),
                             dev["DMS_score"].to_numpy(dtype=float), test_labels])
    proxy = np.concatenate([np.full(len(train), np.nan), dev_proxy, test_proxy])
    import re
    def posset(vid):
        return ",".join(map(str, sorted(int(re.fullmatch(r"[A-Z]([0-9]+)[A-Z]", t).group(1))
                                        for t in str(vid).split(":"))))
    clusters = np.concatenate([train["variant_id"].map(posset).to_numpy(),
                               dev["variant_id"].map(posset).to_numpy(), test_clusters])
    ids = np.concatenate([train["variant_id"].to_numpy(), dev["variant_id"].to_numpy(), test_ids])
    split = np.concatenate([np.full(len(train), "train"), np.full(len(dev), "dev"),
                            np.full(len(test_ids), "test")])
    out = pd.DataFrame({"id": ids, "label": labels, "proxy": proxy, "cluster": clusters, "split": split})
    anchors = {"dev_predictions_frozen": True, "test_ensemble_frozen": True,
               "train_variants": len(train), "dev_variants": len(dev), "test_variants": len(test_ids),
               "test_pools": len(set(test_clusters))}
    return {"frame": out, "fallback_features": F, "internal_seed": 20261421,
            "dev_std": dev_std, "anchors": anchors, "extra": {}}


class AavSequenceCNN(torch.nn.Module):
    def __init__(self, channels=64, hidden=128, dropout=0.1):
        super().__init__()
        self.conv1 = torch.nn.Conv1d(20, channels, kernel_size=3, padding=1)
        self.conv2 = torch.nn.Conv1d(channels, channels, kernel_size=3, padding=1)
        self.activation = torch.nn.GELU()
        self.dropout = torch.nn.Dropout(dropout)
        self.fc1 = torch.nn.Linear(channels * 7, hidden)
        self.fc2 = torch.nn.Linear(hidden, 1)

    def forward(self, tokens):
        x = torch.nn.functional.one_hot(tokens, num_classes=20).float().transpose(1, 2)
        x = self.activation(self.conv1(x))
        x = self.activation(self.conv2(x))
        x = torch.flatten(x, start_dim=1)
        x = self.activation(self.fc1(x))
        return self.fc2(self.dropout(x)).squeeze(-1)


def aav_predict(model, tokens, device, batch_size=2048):
    import torch
    chunks = []
    model.eval()
    with torch.no_grad():
        for start in range(0, len(tokens), batch_size):
            batch = torch.as_tensor(tokens[start:start + batch_size], dtype=torch.long, device=device)
            out = model(batch)
            if out.device.type != "cuda":
                raise RuntimeError("CPU output fallback")
            chunks.append(out.float().cpu().numpy())
    torch.cuda.synchronize(device)
    return np.concatenate(chunks)


def load_aav(device):
    import torch
    root = TEAMS / "scenario_aav_v1"
    td = np.load(root / "derived/train_dev.npz", allow_pickle=True)
    tokens_td, y_td = td["tokens"], td["y"]
    split_td = td["split"].astype(str)
    ids_td = td["variant_id"].astype(str)
    comp_td = td["component_id"].astype(str)
    dev_mask_td = split_td == "dev"
    members_dev, members_test = [], []
    tf = np.load(root / "derived/test_features.npz", allow_pickle=True)
    tokens_test = tf["tokens"]
    ids_test = tf["variant_id"].astype(str)
    comp_test = tf["component_id"].astype(str)
    tl = np.load(root / "derived/test_labels.npz", allow_pickle=True)
    y_test = tl["y"]
    frozen = np.load(root / "evaluation/test_predictions.npz", allow_pickle=True)
    assert np.array_equal(frozen["variant_id"].astype(str), ids_test)
    assert np.array_equal(frozen["measured_production"], y_test)
    # Reproduce the scenario evaluate()'s PyTorch DEFAULT compute environment, under which
    # the frozen float32 test_predictions.npz was generated (protocol amendment v2.1):
    # cudnn.allow_tf32=True (conv TF32), cuda.matmul.allow_tf32=False, cudnn.deterministic=False,
    # no deterministic-algorithms enforcement. Forcing deterministic/TF32-off shifts scores
    # by ~4.5e-3; the scenario's own round-2 verifier achieved 0.0 under these defaults.
    # Flags restored afterwards. Estimator/split/arm configuration unchanged.
    import torch
    torch.use_deterministic_algorithms(False)
    torch.backends.cudnn.deterministic = False
    torch.backends.cudnn.benchmark = False
    torch.backends.cudnn.allow_tf32 = True
    torch.backends.cuda.matmul.allow_tf32 = False
    try:
        for seed in (11, 23, 37):
            ck = torch.load(root / f"training/seed_{seed}/best.pt", map_location="cpu", weights_only=False)
            mc = ck["model_config"]
            model = AavSequenceCNN(mc["channels"], mc["hidden"], mc["dropout"]).to(device).eval()
            model.load_state_dict(ck["state_dict"])
            assert all(p.is_cuda for p in model.parameters())
            s_dev = aav_predict(model, tokens_td[dev_mask_td], device) * ck["y_std"] + ck["y_mean"]
            s_test = aav_predict(model, tokens_test, device) * ck["y_std"] + ck["y_mean"]
            members_dev.append(s_dev)
            members_test.append(s_test)
            del model
    finally:
        torch.use_deterministic_algorithms(True)
        torch.backends.cudnn.deterministic = True
        torch.backends.cudnn.allow_tf32 = False
        torch.backends.cuda.matmul.allow_tf32 = False
    members_test = np.stack(members_test)
    max_diff = float(np.abs(members_test - frozen["per_seed_scores"]).max())
    assert max_diff == 0.0, f"AAV frozen test score mismatch: {max_diff}"
    dev_members = np.stack(members_dev)
    dev_proxy = dev_members.mean(axis=0)
    dev_std = dev_members.std(axis=0)
    test_proxy = frozen["scores"].astype(float)
    F_td = np.zeros((len(tokens_td), 140), dtype=np.float64)
    for j in range(7):
        F_td[np.arange(len(tokens_td)), j * 20 + tokens_td[:, j]] = 1.0
    F_test = np.zeros((len(tokens_test), 140), dtype=np.float64)
    for j in range(7):
        F_test[np.arange(len(tokens_test)), j * 20 + tokens_test[:, j]] = 1.0
    F = np.concatenate([F_td, F_test])
    labels = np.concatenate([y_td, y_test])
    proxy_td = np.full(len(tokens_td), np.nan)
    proxy_td[dev_mask_td] = dev_proxy
    proxy = np.concatenate([proxy_td, test_proxy])
    clusters = np.concatenate([comp_td, comp_test])
    ids = np.concatenate([ids_td, ids_test])
    split = np.concatenate([split_td, np.full(len(tokens_test), "test")])
    out = pd.DataFrame({"id": ids, "label": labels, "proxy": proxy, "cluster": clusters, "split": split})
    anchors = {"frozen_test_per_seed_max_abs_diff": max_diff,
               "train_variants": int((split_td == "train").sum()), "dev_variants": int(dev_mask_td.sum()),
               "test_variants": len(tokens_test), "test_components": len(set(comp_test))}
    return {"frame": out, "fallback_features": F, "internal_seed": 20261431,
            "dev_std": dev_std, "anchors": anchors, "extra": {}}


def load_cao_upgrade(device):
    import torch
    sys.path.insert(0, str(TEAMS / "paper1_architecture_upgrade_v1/protocol"))
    import run_architecture_upgrade as U
    frame, tokens, mask = U.load_cao()
    members, epistemic = [], []
    for seed in (11, 23, 37):
        ck = torch.load(U.ROOT / f"results/cao_pc3/edl/seed_{seed}/best.pt",
                        map_location="cpu", weights_only=False)
        model = U.build_model(4, U.MAX_LEN, "edl").to(device).eval()
        model.load_state_dict(ck["state_dict"])
        assert all(p.is_cuda for p in model.parameters())
        chunks = []
        with torch.inference_mode():
            for start in range(0, len(tokens), 1024):
                x = torch.from_numpy(tokens[start:start + 1024]).to(device)
                m = torch.from_numpy(mask[start:start + 1024]).to(device)
                out = model(x, m)
                if out.device.type != "cuda":
                    raise RuntimeError("CPU output fallback")
                chunks.append(out.detach().cpu().numpy())
        out = np.concatenate(chunks)
        gamma = out[:, 0] * ck["y_std"] + ck["y_mean"]
        nu = torch.nn.functional.softplus(torch.from_numpy(out[:, 1])).numpy() + 1e-3
        alpha = torch.nn.functional.softplus(torch.from_numpy(out[:, 2])).numpy() + 1 + 1e-3
        beta = torch.nn.functional.softplus(torch.from_numpy(out[:, 3])).numpy() + 1e-3
        members.append(gamma)
        epistemic.append(beta / (nu * (alpha - 1)))
        torch.cuda.synchronize(device)
        del model
    proxy = np.stack(members).mean(axis=0)
    epistemic = np.stack(epistemic).mean(axis=0)
    split = frame["split"].to_numpy()
    dev_std = epistemic[split == "dev"]
    F = np.stack([kmer_features(s) for s in frame["sequence"].astype(str)]).astype(np.float64)
    out = pd.DataFrame({"id": frame["transcript_id"].astype(str),
                        "label": frame["endpoint_te"].to_numpy(dtype=float),
                        "proxy": proxy, "cluster": frame["gene_symbol"].astype(str), "split": split})
    anchors = {"upgrade_summary": json.loads((U.ROOT / "results/cao_pc3/summary.json").read_text())}
    extra = {"frozen_incumbent": frame["prediction"].to_numpy(dtype=float)}
    return {"frame": out, "fallback_features": F, "internal_seed": 20261211,
            "dev_std": dev_std, "anchors": anchors, "extra": extra}


LOADERS = {"gse304851_gck": load_gse304851, "scenario_gb1": load_gb1, "scenario_gfp": load_gfp,
           "scenario_aav9": load_aav, "cao_pc3_upgrade": load_cao_upgrade}


# ---------------------------------------------------------------------------
# Gate calibration (dev only) and test evaluation
# ---------------------------------------------------------------------------

def calibrate_gate(name, data):
    frame = data["frame"]
    labels = frame["label"].to_numpy(dtype=float)
    ids = frame["id"].tolist()
    split = frame["split"].to_numpy()
    train_mask, dev_mask = split == "train", split == "dev"
    proxy = frame["proxy"].to_numpy(dtype=float)
    ridge, best_alpha = fit_fallback(data["fallback_features"], labels, train_mask,
                                     frame["cluster"].tolist(), data["internal_seed"])
    dev_labels = labels[dev_mask]
    dev_ids = [ids[i] for i in np.flatnonzero(dev_mask)]
    dev_perms = [order_for_seed(len(dev_labels), s) for s in SEEDS]
    p_recall = tail_recall(dev_labels, proxy[dev_mask])
    r_recall = tail_recall(dev_labels, ridge[dev_mask])
    p_dev = float(selected_regrets(dev_labels, proxy[dev_mask], dev_ids, dev_perms).mean())
    r_dev = float(selected_regrets(dev_labels, ridge[dev_mask], dev_ids, dev_perms).mean())
    gate_trusts = bool(p_recall > r_recall and p_dev < r_dev)
    p_spear = float(stats.spearmanr(proxy[dev_mask], dev_labels).statistic)
    r_spear = float(stats.spearmanr(ridge[dev_mask], dev_labels).statistic)
    gate_s_trusts = bool(p_spear > r_spear and p_dev < r_dev)
    t_p, k_dev = conformal_cover_quantile(dev_labels, proxy[dev_mask])
    t_f, _ = conformal_cover_quantile(dev_labels, ridge[dev_mask])
    ctc_trusts = bool(t_p <= t_f)
    dev_std = data["dev_std"]
    unc_mean, unc_median = float(dev_std.mean()), float(np.median(dev_std))
    unc_trusts = bool(unc_mean <= unc_median)
    gate = {"surface": name, "dev_rows": int(dev_mask.sum()),
            "proxy_recall": p_recall, "ridge_recall": r_recall,
            "proxy_dev_regret": p_dev, "ridge_dev_regret": r_dev,
            "gate_trusts": gate_trusts, "ridge_alpha": best_alpha,
            "gate_spearman_trusts": gate_s_trusts,
            "ctc": {"t_primary": t_p, "t_fallback": t_f, "k_dev": k_dev, "trusts": ctc_trusts},
            "uncertainty": {"dev_mean_std": unc_mean, "dev_median_std": unc_median, "trusts": unc_trusts}}
    return gate, ridge


def round1_anchor(name, data, ridge):
    frame = data["frame"]
    split = frame["split"].to_numpy()
    test_mask = split == "test"
    labels = frame["label"].to_numpy(dtype=float)
    ids = frame["id"].tolist()
    proxy = frame["proxy"].to_numpy(dtype=float)
    checks = {}
    if name == "gse304851_gck":
        v1 = data["anchors"]["v1_summary"]
        tl = labels[test_mask]
        tids = [ids[i] for i in np.flatnonzero(test_mask)]
        perms = [order_for_seed(len(tl), s) for s in SEEDS]
        oracle = tl[oracle_index(tl, tids)]
        eff = float(selected_regrets(tl, proxy[test_mask], tids, perms, oracle).mean()
                    - selected_regrets(tl, None, tids, perms, oracle).mean())
        random_regret = float(selected_regrets(tl, None, tids, perms, oracle).mean())
        checks["v1_proxy_minus_random_diff"] = abs(eff - v1["proxy_minus_random"])
        checks["v1_random_regret_diff"] = abs(random_regret - v1["random_regret_mean"])
        assert checks["v1_proxy_minus_random_diff"] < 1e-9
        assert checks["v1_random_regret_diff"] < 1e-9
    elif name == "cao_pc3_upgrade":
        up = data["anchors"]["upgrade_summary"]
        tl = labels[test_mask]
        tids = [ids[i] for i in np.flatnonzero(test_mask)]
        perms = [order_for_seed(len(tl), s) for s in SEEDS]
        edl_regret = float(selected_regrets(tl, proxy[test_mask], tids, perms).mean())
        checks["upgrade_edl_regret_diff"] = abs(edl_regret - up["arms"]["transformer_edl"]["mean_regret"])
        assert checks["upgrade_edl_regret_diff"] < 1e-6
    elif name in ("scenario_gb1", "scenario_aav9"):
        key = ("frozen_test_score_max_abs_diff" if name == "scenario_gb1"
               else "frozen_test_per_seed_max_abs_diff")
        checks[key] = data["anchors"][key]
        assert checks[key] == 0.0
    return checks


def evaluate_test(name, data, gate, ridge):
    frame = data["frame"]
    split = frame["split"].to_numpy()
    test_mask = split == "test"
    labels = frame["label"].to_numpy(dtype=float)
    ids = frame["id"].tolist()
    clusters = frame["cluster"].tolist()
    proxy = frame["proxy"].to_numpy(dtype=float)
    test_labels = labels[test_mask]
    test_ids = [ids[i] for i in np.flatnonzero(test_mask)]
    test_clusters = [clusters[i] for i in np.flatnonzero(test_mask)]
    test_perms = [order_for_seed(len(test_labels), s) for s in SEEDS]
    oracle = test_labels[oracle_index(test_labels, test_ids)]
    rgs_scores = proxy[test_mask] if gate["gate_trusts"] else ridge[test_mask]
    rgs_s_scores = proxy[test_mask] if gate["gate_spearman_trusts"] else ridge[test_mask]
    ctc_scores = proxy[test_mask] if gate["ctc"]["trusts"] else ridge[test_mask]
    arms = {"blind_proxy": proxy[test_mask], "random": None, "ridge": ridge[test_mask],
            "rgs": rgs_scores, "rgs_spearman": rgs_s_scores, "ctc": ctc_scores}
    arm_regrets = {n: selected_regrets(test_labels, sc, test_ids, test_perms, oracle)
                   for n, sc in arms.items()}
    cluster_rows_map = {}
    for i, c in enumerate(test_clusters):
        cluster_rows_map.setdefault(c, []).append(i)
    cluster_list = sorted(cluster_rows_map)
    cluster_rows = [np.asarray(cluster_rows_map[cl], dtype=int) for cl in cluster_list]
    rng = np.random.default_rng(BOOT_SEEDS[name])
    boot = {n: np.empty(REPLICATES) for n in arms}
    for b in range(REPLICATES):
        sampled = rng.integers(0, len(cluster_list), size=len(cluster_list))
        indices = np.concatenate([cluster_rows[i] for i in sampled])
        b_labels = test_labels[indices]
        b_ids = [f"{test_ids[i]}#{rank}" for rank, i in enumerate(indices)]
        b_perms = [order_for_seed(len(b_labels), s) for s in SEEDS]
        b_oracle = b_labels[oracle_index(b_labels, b_ids)]
        for n, sc_full in arms.items():
            sc = None if sc_full is None else sc_full[indices]
            boot[n][b] = selected_regrets(b_labels, sc, b_ids, b_perms, b_oracle).mean()
        if (b + 1) % 1000 == 0:
            print(f"[{name}] bootstrap {b + 1}/{REPLICATES}", flush=True)

    def arm_summary(n):
        reg = arm_regrets[n]
        random_regret = float(arm_regrets["random"].mean())
        arm_regret = float(reg.mean())
        rel = 100.0 * (random_regret - arm_regret) / random_regret
        return {"mean_regret": arm_regret, "relative_regret_reduction_pct": rel,
                "regret_ci95": [float(x) for x in np.percentile(boot[n], [2.5, 97.5])]}

    def contrast(a, b):
        point = float(arm_regrets[b].mean() - arm_regrets[a].mean())
        dist = boot[b] - boot[a]
        ci = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
        p = sign_p(dist, REPLICATES)
        return {"delta": point, "ci95": ci, "p": float(p),
                "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}

    blind = float(arm_regrets["blind_proxy"].mean())
    ridge_r = float(arm_regrets["ridge"].mean())
    rgs_r = float(arm_regrets["rgs"].mean())
    oracle_gate = min(blind, ridge_r)
    unc_r = blind if gate["uncertainty"]["trusts"] else ridge_r
    better = bool((gate["gate_trusts"] and blind <= ridge_r)
                  or (not gate["gate_trusts"] and ridge_r <= blind))
    ctc_better = bool((gate["ctc"]["trusts"] and blind <= ridge_r)
                      or (not gate["ctc"]["trusts"] and ridge_r <= blind))
    result = {
        "surface": name, "test_constructs": int(test_mask.sum()), "test_clusters": len(cluster_list),
        "gate": gate,
        "arms": {n: arm_summary(n) for n in arms},
        "contrasts": {
            "blind_proxy_minus_random": contrast("random", "blind_proxy"),
            "rgs_minus_random": contrast("random", "rgs"),
            "rgs_minus_blind_proxy": contrast("blind_proxy", "rgs"),
            "ridge_minus_random": contrast("random", "ridge"),
            "ctc_minus_random": contrast("random", "ctc"),
        },
        "gate_selected_better_arm": better,
        "ctc_selected_better_arm": ctc_better,
        "gate_spearman": {"trusts": gate["gate_spearman_trusts"],
                          "selected_better_arm": bool(
                              (gate["gate_spearman_trusts"] and blind <= ridge_r)
                              or (not gate["gate_spearman_trusts"] and ridge_r <= blind)),
                          "disagrees_with_tail": bool(gate["gate_spearman_trusts"] != gate["gate_trusts"])},
        "gate_policy_baselines": {
            "always_proxy": blind, "always_fallback": ridge_r, "rgs": rgs_r,
            "oracle_gate": oracle_gate, "uncertainty_gate": unc_r,
            "rgs_minus_always_proxy": rgs_r - blind,
            "rgs_minus_always_fallback": rgs_r - ridge_r,
            "rgs_minus_oracle": rgs_r - oracle_gate,
            "uncertainty_minus_oracle": unc_r - oracle_gate,
            "uncertainty_selected_better_arm": bool(
                (gate["uncertainty"]["trusts"] and blind <= ridge_r)
                or (not gate["uncertainty"]["trusts"] and ridge_r <= blind)),
        },
        "material_benefit_rgs": bool(
            arm_summary("rgs")["relative_regret_reduction_pct"] >= 10.0
            and contrast("random", "rgs")["significant"]
            and contrast("random", "rgs")["delta"] < 0),
        "bootstrap_replicates": REPLICATES, "bootstrap_seed": BOOT_SEEDS[name],
        "algorithm_seeds": len(SEEDS),
    }
    if "frozen_incumbent" in data["extra"]:
        inc = data["extra"]["frozen_incumbent"][test_mask]
        inc_regret = float(selected_regrets(test_labels, inc, test_ids, test_perms, oracle).mean())
        result["reference_frozen_incumbent"] = {
            "mean_regret": inc_regret,
            "relative_regret_reduction_pct": 100.0 * (float(arm_regrets["random"].mean()) - inc_regret)
            / float(arm_regrets["random"].mean())}
    return result


# ---------------------------------------------------------------------------
# Commands
# ---------------------------------------------------------------------------

def cmd_audit():
    audit = {"analysis_id": "paper1_rgs_multisurface_v2", "stage": "eligibility_audit",
             "protocol_sha256": sha256(ROOT / "protocol/rgs_multisurface_v2_frozen_protocol.json")}
    # estimator self-test: lexsort oracle == v1 sorted oracle on tied random data
    rng = np.random.default_rng(7)
    for _ in range(200):
        n = int(rng.integers(5, 300))
        labels = rng.integers(0, 5, size=n).astype(float)
        ids = [f"id{int(rng.integers(0, 50))}" for _ in range(n)]
        v1_index = sorted(range(n), key=lambda i: (-labels[i], ids[i], i))[0]
        assert oracle_index(labels, ids) == v1_index
    audit["oracle_tiebreak_selftest"] = "PASS (200 random tied cases)"
    scenarios = {
        "scenario_gb1": {
            "frozen_proxy_scores": "predictions/test_predictions.npz (5 seeds x 20063) + frozen weights for dev",
            "train_only_fallback_constructible": "train.csv 268145 labeled rows; target-AA ridge",
            "cluster_split": "frozen position split 39/5/11; test 55 position-pair pools; dev 10 pools",
            "dev_contact": "lambda dev-selected (7 candidates, scalar); no dev gradient training",
            "verdict": "ELIGIBLE",
            "input_sha256": {p: sha256(TEAMS / "scenario_gb1_v1" / p) for p in
                             ["frozen/frozen_config.json", "predictions/test_predictions.npz",
                              "data/roles/train.csv", "data/roles/dev.csv",
                              "data/evaluator/test_labels.csv", "data/evaluator/test_pools.json"]}},
        "scenario_gfp": {
            "frozen_proxy_scores": "predictions/cnn_ensemble.npz (16000) + frozen per-seed dev_predictions.npy",
            "train_only_fallback_constructible": "role==train 7046 low-order labeled sequences; one-hot ridge",
            "cluster_split": "frozen low-order train/dev (position-isolated) + 16 high-order test pools",
            "dev_contact": "architecture selection + early stopping on dev (scalar); CNN gradients on role==train only (code verified)",
            "verdict": "ELIGIBLE",
            "input_sha256": {p: sha256(TEAMS / "scenario_gfp_v1" / p) for p in
                             ["predictions/cnn_ensemble.npz", "predictions/PREDICTIONS_FROZEN.json",
                              "learner/low_order_labeled.csv", "evaluator/high_order_labels.csv",
                              "learner/high_order_sequences.csv"]}},
        "scenario_aav9": {
            "frozen_proxy_scores": "evaluation/test_predictions.npz (63941, 3 seeds) + frozen checkpoints for dev",
            "train_only_fallback_constructible": "train 63270 labeled 7-mers; one-hot ridge",
            "cluster_split": "frozen Hamming<=1 component split; test 63707 components, zero cross overlap",
            "dev_contact": "early stopping on dev (scalar); no dev gradient training",
            "verdict": "ELIGIBLE",
            "input_sha256": {p: sha256(TEAMS / "scenario_aav_v1" / p) for p in
                             ["evaluation/test_predictions.npz", "derived/train_dev.npz",
                              "derived/test_features.npz", "derived/test_labels.npz",
                              "frozen_protocol.json"]}},
        "gse304851_gck": {
            "frozen_proxy_scores": "v1 one-hot ridge alpha=1000 refit deterministically on train positions",
            "train_only_fallback_constructible": "train positions; substitution-type ridge",
            "cluster_split": "frozen v1 position split 70/15/15 (seed 20261280)",
            "dev_contact": "primary alpha dev-selected in v1 (4 candidates, scalar)",
            "verdict": "ELIGIBLE",
            "input_sha256": {p: sha256(TEAMS / "paper1_gse304851_external_benefit_v1" / p) for p in
                             ["derived/gse304851_derived.tsv.gz", "results/summary.json"]}},
        "cao_pc3_upgrade": {
            "frozen_proxy_scores": "frozen transformer-EDL checkpoints (3 seeds), recomputed deterministically",
            "train_only_fallback_constructible": "upgrade train genes; 4-mer ridge",
            "cluster_split": "frozen upgrade gene split 70/15/15 (seed 20261210)",
            "dev_contact": "EDL early stopping on dev (scalar); no dev gradient training",
            "verdict": "ELIGIBLE (material-benefit claims forbidden: EDL known 2.20% < 10%)",
            "input_sha256": {p: sha256(TEAMS / "paper1_architecture_upgrade_v1" / p) for p in
                             ["results/cao_pc3/summary.json", "protocol/architecture_upgrade_frozen_protocol.json"]}},
    }
    audit["surfaces"] = scenarios
    dump_json(audit, ROOT / "audit/eligibility_audit.json")
    print(json.dumps({k: v["verdict"] for k, v in scenarios.items()}, indent=1))


def cmd_gates():
    protocol = json.loads((ROOT / "protocol/rgs_multisurface_v2_frozen_protocol.json").read_text())
    recorded = ROOT / "protocol/rgs_v2_protocol_sha256.txt"
    digest = sha256(ROOT / "protocol/rgs_multisurface_v2_frozen_protocol.json")
    assert recorded.read_text().split()[0] == digest, "protocol hash changed after freezing"
    gate_audit = {"analysis_id": protocol["analysis_id"], "stage": "dev_gate_calibration_before_test",
                  "protocol_sha256": digest, "surfaces": {}}
    cache_dir = ROOT / "results/cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    device = None
    for name in SURFACES:
        if name in ("scenario_gb1", "scenario_aav9", "cao_pc3_upgrade"):
            if device is None:
                device = cuda_setup()
            wait_cuda_memory()
            data = with_cuda_retry(LOADERS[name], device)
        else:
            data = LOADERS[name](None)
        gate, ridge = calibrate_gate(name, data)
        anchors = round1_anchor(name, data, ridge)
        gate["round1_anchor_checks"] = anchors
        gate["loader_anchors"] = {k: v for k, v in data["anchors"].items()
                                  if not isinstance(v, dict)}
        gate_audit["surfaces"][name] = gate
        frame = data["frame"]
        np.savez(cache_dir / f"{name}.npz",
                 label=frame["label"].to_numpy(dtype=float),
                 proxy=frame["proxy"].to_numpy(dtype=float),
                 ridge=ridge,
                 id=frame["id"].to_numpy(dtype=str),
                 cluster=frame["cluster"].to_numpy(dtype=str),
                 split=frame["split"].to_numpy(dtype=str),
                 dev_std=data["dev_std"],
                 **{k: v for k, v in data["extra"].items()})
        dump_json(gate, cache_dir / f"{name}_gate.json")
        print(json.dumps({name: {"gate_trusts": gate["gate_trusts"],
                                 "ctc_trusts": gate["ctc"]["trusts"],
                                 "spearman_trusts": gate["gate_spearman_trusts"],
                                 "uncertainty_trusts": gate["uncertainty"]["trusts"],
                                 "ridge_alpha": gate["ridge_alpha"],
                                 "proxy_recall": round(gate["proxy_recall"], 4),
                                 "ridge_recall": round(gate["ridge_recall"], 4),
                                 "anchors": anchors}}, indent=1), flush=True)
        del data, ridge
    dump_json(gate_audit, ROOT / "audit/gate_audit.json")
    print("gate audit written before any test evaluation", flush=True)


def cmd_test(name):
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    cache_dir = ROOT / "results/cache"
    z = np.load(cache_dir / f"{name}.npz", allow_pickle=True)
    gate = json.loads((cache_dir / f"{name}_gate.json").read_text())
    frozen_audit = json.loads((ROOT / "audit/gate_audit.json").read_text())["surfaces"][name]
    for key in ("gate_trusts", "gate_spearman_trusts", "ridge_alpha"):
        assert gate[key] == frozen_audit[key], "gate changed after audit"
    assert gate["ctc"] == frozen_audit["ctc"]
    frame = pd.DataFrame({"id": z["id"].astype(str), "label": z["label"], "proxy": z["proxy"],
                          "cluster": z["cluster"].astype(str), "split": z["split"].astype(str)})
    data = {"frame": frame, "dev_std": z["dev_std"],
            "extra": {"frozen_incumbent": z["frozen_incumbent"]} if "frozen_incumbent" in z.files else {}}
    result = evaluate_test(name, data, gate, z["ridge"])
    result["protocol_sha256"] = sha256(ROOT / "protocol/rgs_multisurface_v2_frozen_protocol.json")
    dump_json(result, ROOT / f"results/{name}.json")
    print(json.dumps({name: {
        "gate_trusts": gate["gate_trusts"],
        "selected_better": result["gate_selected_better_arm"],
        "rgs_rel_pct": round(result["arms"]["rgs"]["relative_regret_reduction_pct"], 3),
        "rgs_minus_random": result["contrasts"]["rgs_minus_random"],
        "ctc_selected_better": result["ctc_selected_better_arm"],
        "material": result["material_benefit_rgs"]}}, indent=1), flush=True)


def cmd_summarize():
    v1 = json.loads((V1 / "results/summary.json").read_text())["surfaces"]
    v1_ctc = {r["surface"]: r for r in
              json.loads((TEAMS / "paper1_ctc_gate_v1/results/summary.json").read_text())["rows"]}
    rows = []
    for name, v in v1.items():
        c = v["contrasts"]["rgs_minus_random"]
        rows.append({"surface": name, "origin": "v1",
                     "gate_trusts": v["gate"]["gate_trusts"],
                     "gate_selected_better_arm": v["gate_selected_better_arm"],
                     "ctc_trusts": v1_ctc[name]["ctc_trusts"],
                     "rgs_relative_regret_reduction_pct": v["arms"]["rgs"]["relative_regret_reduction_pct"],
                     "rgs_minus_random_delta": c["delta"], "rgs_minus_random_ci95": c["ci95"],
                     "rgs_minus_random_p": c["p"], "rgs_significant": c["significant"],
                     "material_benefit": bool(v["arms"]["rgs"]["relative_regret_reduction_pct"] >= 10.0
                                              and c["significant"] and c["delta"] < 0)})
    for name in SURFACES:
        v = json.loads((ROOT / f"results/{name}.json").read_text())
        c = v["contrasts"]["rgs_minus_random"]
        rows.append({"surface": name, "origin": "v2",
                     "gate_trusts": v["gate"]["gate_trusts"],
                     "gate_selected_better_arm": v["gate_selected_better_arm"],
                     "ctc_trusts": v["gate"]["ctc"]["trusts"],
                     "rgs_relative_regret_reduction_pct": v["arms"]["rgs"]["relative_regret_reduction_pct"],
                     "rgs_minus_random_delta": c["delta"], "rgs_minus_random_ci95": c["ci95"],
                     "rgs_minus_random_p": c["p"], "rgs_significant": c["significant"],
                     "material_benefit": v["material_benefit_rgs"]})
    frame = pd.DataFrame(rows)
    frame.to_csv(ROOT / "results/summary_table.tsv", sep="\t", index=False)
    v2_rows = [r for r in rows if r["origin"] == "v2"]
    summary = {"analysis_id": "paper1_rgs_multisurface_v2", "rows": rows,
               "n_surfaces": len(rows),
               "v2_gate_selected_better_arm_count": sum(r["gate_selected_better_arm"] for r in v2_rows),
               "v2_n_surfaces": len(v2_rows),
               "v2_rgs_significant_count": sum(r["rgs_significant"] and r["rgs_minus_random_delta"] < 0 for r in v2_rows),
               "v2_material_benefit_count": sum(r["material_benefit"] for r in v2_rows),
               "all_gate_selected_better_arm_count": sum(r["gate_selected_better_arm"] for r in rows),
               "all_rgs_significant_benefit_count": sum(r["rgs_significant"] and r["rgs_minus_random_delta"] < 0 for r in rows),
               "success_rule": "v2 gate better arm >= 3/5 AND >= 1 new surface significant negative rgs_minus_random",
               "success_rule_met": bool(sum(r["gate_selected_better_arm"] for r in v2_rows) >= 3
                                        and sum(r["rgs_significant"] and r["rgs_minus_random_delta"] < 0 for r in v2_rows) >= 1),
               "negative_results_retained": True}
    dump_json(summary, ROOT / "results/summary.json")
    print(frame.to_string(index=False))
    print(json.dumps({k: summary[k] for k in ("v2_gate_selected_better_arm_count", "v2_rgs_significant_count",
                                              "v2_material_benefit_count", "all_gate_selected_better_arm_count",
                                              "all_rgs_significant_benefit_count", "success_rule_met")}, indent=1))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("command", choices=["audit", "gates", "test", "summarize", "all"])
    parser.add_argument("--name", choices=SURFACES)
    args = parser.parse_args()
    if args.command == "audit":
        cmd_audit()
    elif args.command == "gates":
        cmd_gates()
    elif args.command == "test":
        if not args.name:
            raise SystemExit("--name required")
        cmd_test(args.name)
    elif args.command == "summarize":
        cmd_summarize()
    elif args.command == "all":
        cmd_audit()
        cmd_gates()
        for name in SURFACES:
            cmd_test(name)
        cmd_summarize()


if __name__ == "__main__":
    sys.exit(main())