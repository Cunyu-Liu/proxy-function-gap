#!/usr/bin/env python3
"""HEK N50 v3 full-library expansion repair (frozen protocol hek_n50_v3_frozen_protocol.json).

Expands the n50_hek293t_r1 surface from 1024 to 65536 constructs (16 pools x 4096)
using the identical strict_h1 hash-order selection policy of build_castillo_context,
re-scores the frozen 3-member proxy (no retraining), trains the identical v2
train-only fallbacks, freezes the RGS-v3 dev-argmin gate before any test scoring,
and performs a single frozen-test evaluation with 4-pool cluster bootstrap
(primary) and construct bootstrap (secondary).
"""
import csv
import gzip
import hashlib
import heapq
import importlib.util
import json
import os
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_hek_n50_v3"
SRC = TEAMS / "paper1_v3_strict_h1_retry1"
EVAL_V2 = TEAMS / "data/derived/castillo_fixed_pools_v3_strict_h1_retry1"
REPO = Path("/home/proxy-function-gap")
SEEDS = list(range(20261129, 20261329))
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
ALPHAS = [1.0, 10.0, 100.0, 1000.0, 10000.0]
SEED_SPLIT = 20261252
CNN_SEEDS = (11, 23, 37)
CONTEXT = "n50_hek293t_r1"
POOL_COUNT = 16
POOL_SIZE = 4096
CANDIDATE_LIMIT = POOL_COUNT * POOL_SIZE * 20


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def onehot_features(sequence, maxlen=50):
    values = np.zeros(4 * maxlen, dtype=np.float32)
    for j, ch in enumerate(sequence):
        values[j * 4 + BASES[ch]] = 1.0
    return values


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


def tail_recall(labels, scores):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    proxy_top = set(np.argsort(-scores, kind="stable")[:k].tolist())
    true_top = set(np.argsort(-labels, kind="stable")[:k].tolist())
    return len(proxy_top & true_top) / k


def tie_aware_recall_ceiling(labels):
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


def sign_p(values, replicates):
    return min(1.0, 2 * min(((values >= 0).sum() + 1) / (replicates + 1),
                            ((values <= 0).sum() + 1) / (replicates + 1)))


def _hamming1(left, right):
    return len(left) == len(right) and sum(a != b for a, b in zip(left, right)) == 1


def _near_existing(sequence, half_index):
    for position in (0, 1):
        key = sequence[:25] if position == 0 else sequence[25:]
        for other in half_index.get((position, key), []):
            if _hamming1(sequence, other):
                return True
    return False


def _add_half_index(sequence, half_index):
    half_index[(0, sequence[:25])].append(sequence)
    half_index[(1, sequence[25:])].append(sequence)


def build_surface(protocol):
    """Identical selection policy to build_castillo_context, scaled to 16x4096."""
    raw_file = Path(protocol["data"]["raw_file"])
    assert sha256(raw_file) == protocol["data"]["raw_file_sha256_expected"], "raw file hash mismatch"
    excluded = set()
    sample_half_index = defaultdict(list)
    sample_hashes = {}
    for path in protocol["data"]["sample_role_exclusion_files"]:
        path = Path(path)
        sample_hashes[str(path)] = sha256(path)
        with gzip.open(path, "rt", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                sequence = row["utr50"]
                if sequence not in excluded:
                    _add_half_index(sequence, sample_half_index)
                    excluded.add(sequence)
    counts = {"raw_rows": 0, "bad_sequence": 0, "empty_rl": 0, "nonfinite_rl": 0,
              "exact_sample_excluded_rows": 0, "duplicate_rows": 0}
    labels = defaultdict(list)
    with gzip.open(raw_file, "rt", newline="") as handle:
        for row in csv.DictReader(handle):
            counts["raw_rows"] += 1
            sequence = row.get("UTR") or row["utr"]
            if len(sequence) != 50 or set(sequence) - set("ACGT"):
                counts["bad_sequence"] += 1
                continue
            if sequence in excluded:
                counts["exact_sample_excluded_rows"] += 1
                continue
            if not row["rl"]:
                counts["empty_rl"] += 1
                continue
            value = float(row["rl"])
            if not np.isfinite(value):
                counts["nonfinite_rl"] += 1
                continue
            if sequence in labels:
                counts["duplicate_rows"] += 1
            labels[sequence].append(value)
    counts["eligible_unique_sequences"] = len(labels)
    assert counts["raw_rows"] == protocol["data"]["raw_file_rows_expected"]
    heap = []
    h1_excluded = 0
    for sequence in labels:
        if _near_existing(sequence, sample_half_index):
            h1_excluded += 1
            continue
        digest = int.from_bytes(hashlib.sha256(f"{CONTEXT}|{sequence}".encode()).digest(), "big")
        item = (-digest, sequence)
        if len(heap) < CANDIDATE_LIMIT:
            heapq.heappush(heap, item)
        elif digest < -heap[0][0]:
            heapq.heapreplace(heap, item)
    counts["hamming1_sample_excluded_candidates"] = h1_excluded
    counts["candidate_heap_size"] = len(heap)
    ordered = sorted((sequence for _, sequence in heap),
                     key=lambda sequence: hashlib.sha256(f"{CONTEXT}|{sequence}".encode()).hexdigest())
    half_index = defaultdict(list)
    selected = []
    n_iterated = 0
    for sequence in ordered:
        n_iterated += 1
        if not _near_existing(sequence, half_index):
            selected.append(sequence)
            _add_half_index(sequence, half_index)
            if len(selected) == POOL_COUNT * POOL_SIZE:
                break
    assert len(selected) == POOL_COUNT * POOL_SIZE
    assert len(set(selected)) == len(selected)
    counts["within_selection_h1_skipped"] = n_iterated - len(selected)
    surface_dir = ROOT / "surface"
    surface_dir.mkdir(parents=True, exist_ok=True)
    pool_hashes = {}
    rows = []
    for pool_index in range(POOL_COUNT):
        pool_id = f"castillo_{CONTEXT}_{pool_index:03d}"
        members = selected[pool_index * POOL_SIZE:(pool_index + 1) * POOL_SIZE]
        pool_hashes[pool_id] = hashlib.sha256("\n".join(members).encode()).hexdigest()
        for index, sequence in enumerate(members):
            rows.append({"row_id": f"{CONTEXT}_full:sequence-{pool_index * POOL_SIZE + index:06d}",
                         "sequence_id": f"castillo_{hashlib.sha256(sequence.encode()).hexdigest()}",
                         "utr50": sequence,
                         "measured_rl": float(np.median(labels[sequence])),
                         "pool_id": pool_id})
    frame = pd.DataFrame(rows)
    frame.to_csv(surface_dir / "labels.tsv.gz", sep="\t", index=False)
    manifest = {"schema_version": "1.1", "context": CONTEXT, "selection_policy": "strict_h1_hash_order_scaled",
                "pool_count": POOL_COUNT, "pool_size": POOL_SIZE, "selected_rows": len(rows),
                "candidate_limit": CANDIDATE_LIMIT, "raw_file": str(raw_file),
                "raw_file_sha256": sha256(raw_file), "sample_role_hashes": sample_hashes,
                "pool_hashes": pool_hashes, "labels_median_within_sequence": True,
                "exact_sample_overlap_excluded": True, "hamming1_excluded": True,
                "read_count_filter": False, "counts": counts}
    dump_json(manifest, surface_dir / "pool_manifest.json")
    return frame, manifest


def prefix_superset_audit(frame):
    old = pd.read_csv(EVAL_V2 / "n50_hek293t_r1/evaluator/labels.tsv.gz", sep="\t")
    assert len(old) == 1024
    ordered_prefix_equal = frame["sequence"].iloc[:1024].tolist() == old["utr50"].tolist()
    report = {"ordered_prefix_equal": bool(ordered_prefix_equal), "per_pool": {}, "pass": bool(ordered_prefix_equal)}
    for pool_index in range(POOL_COUNT):
        pool_id = f"castillo_{CONTEXT}_{pool_index:03d}"
        old_pool = old.iloc[pool_index * 64:(pool_index + 1) * 64]
        new_block = frame.iloc[pool_index * 64:(pool_index + 1) * 64]
        set_equal = set(old_pool["utr50"]) == set(new_block["sequence"])
        old_map = dict(zip(old_pool["utr50"], old_pool["measured_rl"]))
        max_diff = max(abs(float(old_map[s]) - float(r)) for s, r in zip(new_block["sequence"], new_block["label"]))
        ok = bool(set_equal and max_diff <= 1e-9)
        report["per_pool"][pool_id] = {"set_equal": bool(set_equal), "max_label_diff": float(max_diff), "pass": ok}
        report["pass"] &= ok
    assert report["pass"], "v3 surface is not a prefix superset of the v2 surface"
    dump_json(report, ROOT / "surface" / "prefix_superset_audit.json")
    return report


def load_proxy_model():
    path = REPO / "src/proxy_function_gap/trainer/model.py"
    spec = importlib.util.spec_from_file_location("proxy_function_gap.trainer.model", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def encode_batch(sequences):
    values = np.zeros((len(sequences), 4, 50), dtype=np.float32)
    for i, sequence in enumerate(sequences):
        for j, base in enumerate(sequence):
            values[i, BASES[base], j] = 1.0
    return values


def score_proxy(frame, protocol, device, batch_size=1024):
    import torch
    module = load_proxy_model()
    members = []
    member_meta = []
    seqs = frame["sequence"].tolist()
    for member in protocol["frozen_proxy"]["members"]:
        ck_path = Path(member["checkpoint"])
        assert sha256(ck_path) == member["sha256"], f"checkpoint hash mismatch seed {member['seed']}"
        ck = torch.load(ck_path, map_location="cpu", weights_only=False)
        model = module.FreshSampleCNN()
        assert module.state_dict_hash(ck["model_state"]) == ck["model_state_sha256"]
        assert module.model_definition_hash(model) == ck["model_definition_sha256"]
        model.load_state_dict(ck["model_state"])
        model.to(device).eval()
        scaler = ck["scaler"]
        assert scaler["fit_role"] == "train"
        preds = []
        with torch.inference_mode():
            for start in range(0, len(seqs), batch_size):
                x = torch.from_numpy(encode_batch(seqs[start:start + batch_size])).to(device)
                out = model(x).detach().cpu().numpy()
                preds.append(out * float(scaler["scale"]) + float(scaler["mean"]))
        members.append(np.concatenate(preds))
        member_meta.append({"seed": member["seed"], "checkpoint_sha256": member["sha256"],
                            "scaler_mean": float(scaler["mean"]), "scaler_scale": float(scaler["scale"])})
        del model
    proxy_mean = np.stack(members).mean(axis=0)
    proxy_std = np.stack(members).std(axis=0)
    return proxy_mean, proxy_std, member_meta


def proxy_identity_audit(frame, proxy_mean):
    old_records = {}
    for path in sorted((SRC / "n50_hek293t_r1/cnn_scores").glob("castillo_*.json")):
        payload = json.loads(path.read_text())
        for record in payload["records"]:
            old_records[record["sequence_id"]] = float(record["proxy_mean"])
    new_map = dict(zip(frame["id"], proxy_mean))
    diffs = []
    for sid, old_value in old_records.items():
        assert sid in new_map, f"v2 sequence {sid} missing from v3 surface"
        diffs.append(abs(new_map[sid] - old_value))
    report = {"n_compared": len(diffs), "max_abs_diff": float(max(diffs)),
              "mean_abs_diff": float(np.mean(diffs)), "tolerance": 1e-4,
              "pass": bool(max(diffs) <= 1e-4)}
    dump_json(report, ROOT / "results" / "proxy_identity_audit.json")
    assert report["pass"], "frozen proxy re-scoring does not reproduce v1 proxy_mean"
    return report


def train_cnn(tokens, labels, fit_mask, val_mask, device, tag, save_dir):
    import torch
    from torch import nn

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

    y_mean = float(labels[fit_mask].mean())
    y_std = float(labels[fit_mask].std())
    members, meta = [], []
    for seed in CNN_SEEDS:
        torch.manual_seed(seed)
        model = SmallCNN().to(device)
        opt = torch.optim.Adam(model.parameters(), lr=1e-3, weight_decay=1e-4)
        x_fit = torch.from_numpy(tokens[fit_mask]).to(device)
        y_fit = torch.from_numpy(((labels[fit_mask] - y_mean) / y_std).astype(np.float32)).to(device)
        x_val = torch.from_numpy(tokens[val_mask]).to(device)
        y_val = torch.from_numpy(((labels[val_mask] - y_mean) / y_std).astype(np.float32)).to(device)
        rng = np.random.default_rng(seed)
        best_val, best_state, best_epoch, patience = float("inf"), None, -1, 0
        n_fit = int(fit_mask.sum())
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
        meta.append({"seed": seed, "best_epoch": best_epoch, "inner_val_mse_scaled": best_val})
        torch.save({"state_dict": best_state, "y_mean": y_mean, "y_std": y_std,
                    "best_epoch": best_epoch, "seed": seed},
                   save_dir / f"{tag}_seed_{seed}.pt")
        torch.cuda.synchronize(device)
        print(f"CNN {tag} seed {seed}: best_epoch={best_epoch} val_mse={best_val:.5f}", flush=True)
    return np.stack(members).mean(axis=0), {"y_mean": y_mean, "y_std": y_std, "members": meta}


def cluster_loo_alpha(features, labels_all, train_mask, cluster_arr, train_clusters):
    cv_mse = {a: [] for a in ALPHAS}
    for held in train_clusters:
        fit_mask = train_mask & (cluster_arr != held)
        val_mask = train_mask & (cluster_arr == held)
        for a in ALPHAS:
            w = ridge_fit(features[fit_mask], labels_all[fit_mask], a)
            cv_mse[a].append(float(np.mean((features[val_mask] @ w - labels_all[val_mask]) ** 2)))
    mean_mse = {a: float(np.mean(v)) for a, v in cv_mse.items()}
    best_alpha = min(mean_mse, key=mean_mse.get)
    return best_alpha, mean_mse


def main():
    t0 = time.time()
    protocol_path = REPO / "checks/v11_methods/hek_n50_v3_frozen_protocol.json"
    protocol = json.loads(protocol_path.read_text())
    proto_dir = ROOT / "protocol"
    proto_dir.mkdir(parents=True, exist_ok=True)
    frozen_copy = proto_dir / "hek_n50_v3_frozen_protocol.json"
    if not frozen_copy.exists():
        frozen_copy.write_bytes(protocol_path.read_bytes())
    recorded = proto_dir / "hek_n50_v3_protocol_sha256.txt"
    digest = sha256(frozen_copy)
    if recorded.exists():
        assert recorded.read_text().strip() == digest, "protocol hash mismatch"
    else:
        recorded.write_text(digest + "\n")
    assert sha256(protocol_path) == digest
    run_dir = ROOT / "results"
    run_dir.mkdir(parents=True, exist_ok=True)
    model_dir = ROOT / "models"
    model_dir.mkdir(parents=True, exist_ok=True)

    os.environ["CUDA_VISIBLE_DEVICES"] = "0"
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    import torch
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    device = torch.device("cuda:0")
    assert torch.cuda.is_available(), "true CUDA required"
    gpu_meta = {"gpu_name": torch.cuda.get_device_name(0), "torch_version": torch.__version__,
                "deterministic_algorithms": True, "tf32_enabled": False, "actual_cuda": True}

    # ---- Phase A: surface build + audits (no test evaluation) ----
    surface, manifest = build_surface(protocol)
    print(f"SURFACE built: {len(surface)} rows, raw_rows={manifest['counts']['raw_rows']}, "
          f"elapsed={time.time() - t0:.1f}s", flush=True)
    frame = pd.DataFrame({"id": surface["sequence_id"], "sequence": surface["utr50"],
                          "label": surface["measured_rl"].to_numpy(dtype=float),
                          "cluster": surface["pool_id"]})
    prefix_report = prefix_superset_audit(frame)

    # ---- Phase B: frozen proxy re-scoring + identity audit ----
    proxy_mean, proxy_std, proxy_meta = score_proxy(frame, protocol, device, batch_size=1024)
    identity = proxy_identity_audit(frame, proxy_mean)
    frame["proxy"] = proxy_mean
    print(f"PROXY identity: max_abs_diff={identity['max_abs_diff']:.3e} pass={identity['pass']}", flush=True)

    # ---- split (identical scheme/seed to v1/v2) ----
    clusters_sorted = sorted(frame["cluster"].unique(),
                             key=lambda c: hashlib.sha256(f"{SEED_SPLIT}:{c}".encode()).hexdigest())
    n_cl = len(clusters_sorted)
    n_train = int(round(n_cl * 0.5))
    n_dev = int(round(n_cl * 0.25))
    train_clusters = clusters_sorted[:n_train]
    dev_clusters = clusters_sorted[n_train:n_train + n_dev]
    test_clusters = clusters_sorted[n_train + n_dev:]
    assert sorted(train_clusters) == sorted(protocol["split"]["train_pools_expected"])
    assert sorted(dev_clusters) == sorted(protocol["split"]["dev_pools_expected"])
    assert sorted(test_clusters) == sorted(protocol["split"]["test_pools_expected"])
    cluster_arr = frame["cluster"].to_numpy()
    train_mask = frame["cluster"].isin(set(train_clusters)).to_numpy()
    dev_mask = frame["cluster"].isin(set(dev_clusters)).to_numpy()
    test_mask = ~(train_mask | dev_mask)
    labels_all = frame["label"].to_numpy(dtype=float)
    ids_all = frame["id"].astype(str).tolist()
    seqs = frame["sequence"].astype(str).tolist()
    tokens = np.asarray([[BASES[c] for c in s] for s in seqs], dtype=np.int64)
    print(f"SPLIT: train={int(train_mask.sum())} dev={int(dev_mask.sum())} test={int(test_mask.sum())}", flush=True)

    # ---- Phase C: train-only fallbacks ----
    oh = np.stack([onehot_features(s) for s in seqs])
    oh_alpha, oh_cv = cluster_loo_alpha(oh, labels_all, train_mask, cluster_arr, train_clusters)
    w_oh = ridge_fit(oh[train_mask], labels_all[train_mask], oh_alpha)
    oh_sc = oh @ w_oh
    np.save(model_dir / "onehot_ridge_weights.npy", w_oh)
    km = np.stack([kmer_features(s) for s in seqs])
    km_alpha, km_cv = cluster_loo_alpha(km, labels_all, train_mask, cluster_arr, train_clusters)
    w_km = ridge_fit(km[train_mask], labels_all[train_mask], km_alpha)
    km_sc = km @ w_km
    np.save(model_dir / "kmer_ridge_weights.npy", w_km)
    print(f"RIDGE: onehot alpha={oh_alpha} kmer alpha={km_alpha}", flush=True)

    inner_sorted = sorted(train_clusters, key=lambda c: hashlib.sha256(f"{SEED_SPLIT + 7}:{c}".encode()).hexdigest())
    inner_val = set(inner_sorted[-2:])
    cnn_fit = train_mask & ~frame["cluster"].isin(inner_val).to_numpy()
    cnn_val = train_mask & frame["cluster"].isin(inner_val).to_numpy()
    cnn_sc, cnn_meta = train_cnn(tokens, labels_all, cnn_fit, cnn_val, device, "cnn_trainonly", model_dir)

    def z(sc):
        return (sc - sc[train_mask].mean()) / sc[train_mask].std()

    ens_sc = 0.5 * z(oh_sc) + 0.5 * z(cnn_sc)
    np.savez(model_dir / "ensemble_zstats.npz",
             oh_mean=oh_sc[train_mask].mean(), oh_std=oh_sc[train_mask].std(),
             cnn_mean=cnn_sc[train_mask].mean(), cnn_std=cnn_sc[train_mask].std())

    # ---- dev calibration / gate (before any test scoring) ----
    dev_labels = labels_all[dev_mask]
    dev_ids = [ids_all[i] for i in np.flatnonzero(dev_mask)]
    dev_perms = [order_for_seed(len(dev_labels), s) for s in SEEDS]
    random_dev = float(selected_regrets(dev_labels, None, dev_ids, dev_perms).mean())
    candidate_scores = {"blind_proxy": proxy_mean, "onehot_ridge": oh_sc, "kmer_ridge": km_sc,
                        "cnn_trainonly": cnn_sc, "ensemble_fallback": ens_sc}
    dev_audit = {}
    for name, sc in candidate_scores.items():
        reg = float(selected_regrets(dev_labels, sc[dev_mask], dev_ids, dev_perms).mean())
        dev_audit[name] = {"dev_regret": reg,
                           "dev_rel_reduction_pct": float(100 * (random_dev - reg) / random_dev),
                           "dev_tail_recall": float(tail_recall(dev_labels, sc[dev_mask])),
                           "dev_spearman": float(stats.spearmanr(sc[dev_mask], dev_labels).statistic),
                           "dev_score_std": float(np.std(sc[dev_mask]))}
    preference = ["ensemble_fallback", "onehot_ridge", "cnn_trainonly", "kmer_ridge", "blind_proxy"]
    best_regret = min(a["dev_regret"] for a in dev_audit.values())
    tied = [n for n in preference if abs(dev_audit[n]["dev_regret"] - best_regret) <= 1e-12]
    gate_arm = tied[0]
    v1_trusts = bool(dev_audit["blind_proxy"]["dev_tail_recall"] > dev_audit["onehot_ridge"]["dev_tail_recall"]
                     and dev_audit["blind_proxy"]["dev_regret"] < dev_audit["onehot_ridge"]["dev_regret"])
    gate = {"selected_arm": gate_arm, "dev_random_regret": random_dev, "arms": dev_audit,
            "v1_rule_trusts_proxy": v1_trusts, "cnn_meta": cnn_meta,
            "onehot_alpha": oh_alpha, "onehot_loo_cluster_mse": oh_cv,
            "kmer_alpha": km_alpha, "kmer_loo_cluster_mse": km_cv,
            "frozen_before_test": True}
    dump_json(gate, run_dir / "gate_audit.json")
    print("GATE:", json.dumps({"selected": gate_arm, "v1_trusts": v1_trusts,
                                "dev_regrets": {n: round(a["dev_regret"], 4) for n, a in dev_audit.items()}}), flush=True)

    # ---- ceiling probe (train+dev; non-deployable; after gate frozen) ----
    td_mask = train_mask | dev_mask
    td_clusters = sorted(set(cluster_arr[td_mask]),
                         key=lambda c: hashlib.sha256(f"{SEED_SPLIT + 7}:{c}".encode()).hexdigest())
    ceil_val = set(td_clusters[-2:])
    ceil_fit = td_mask & ~frame["cluster"].isin(ceil_val).to_numpy()
    ceil_val_mask = td_mask & frame["cluster"].isin(ceil_val).to_numpy()
    ceil_sc, ceil_meta = train_cnn(tokens, labels_all, ceil_fit, ceil_val_mask, device, "ceiling_cnn", model_dir)

    # ---- exchangeability check (train+dev labels) ----
    td = frame.loc[td_mask]
    kw = stats.kruskal(*[g["label"].to_numpy() for _, g in td.groupby("cluster")])
    exchangeability = {"kruskal_H": float(kw.statistic), "p": float(kw.pvalue), "n_pools": int(td["cluster"].nunique())}

    # ---- Phase D: single frozen-test evaluation ----
    test_labels = labels_all[test_mask]
    test_ids = [ids_all[i] for i in np.flatnonzero(test_mask)]
    test_cluster_list = [cluster_arr[i] for i in np.flatnonzero(test_mask)]
    test_perms = [order_for_seed(len(test_labels), s) for s in SEEDS]
    arms = {"random": None, "blind_proxy": proxy_mean[test_mask],
            "onehot_ridge": oh_sc[test_mask], "kmer_ridge": km_sc[test_mask],
            "cnn_trainonly": cnn_sc[test_mask], "ensemble_fallback": ens_sc[test_mask],
            "rgs_v3": candidate_scores[gate_arm][test_mask],
            "ceiling_cnn_trainplusdev": ceil_sc[test_mask]}
    arm_regrets = {n: selected_regrets(test_labels, sc, test_ids, test_perms) for n, sc in arms.items()}
    random_regret = float(arm_regrets["random"].mean())
    print(f"TEST scored: random_regret={random_regret:.4f} elapsed={time.time() - t0:.1f}s", flush=True)

    cluster_list = sorted(set(test_cluster_list))
    cluster_rows = [np.asarray([i for i, c in enumerate(test_cluster_list) if c == cl], dtype=int) for cl in cluster_list]

    def run_bootstrap(unit, seed_boot, replicates=5000):
        rng = np.random.default_rng(seed_boot)
        boot = {n: np.empty(replicates) for n in arms}
        n_units = len(cluster_list) if unit == "cluster" else len(test_labels)
        for b in range(replicates):
            if unit == "cluster":
                sampled = rng.integers(0, n_units, size=n_units)
                indices = np.concatenate([cluster_rows[i] for i in sampled])
            else:
                indices = rng.integers(0, n_units, size=n_units)
            b_labels = test_labels[indices]
            b_ids = [f"{test_ids[i]}#{rank}" for rank, i in enumerate(indices)]
            b_perms = [order_for_seed(len(b_labels), s) for s in SEEDS]
            for n, sc_full in arms.items():
                sc = None if sc_full is None else sc_full[indices]
                boot[n][b] = selected_regrets(b_labels, sc, b_ids, b_perms).mean()
            if (b + 1) % 1000 == 0:
                print(f"BOOT {unit} {b + 1}/{replicates} elapsed={time.time() - t0:.1f}s", flush=True)
        return boot

    boot_cluster = run_bootstrap("cluster", 20261262)
    boot_construct = run_bootstrap("construct", 20261272)
    for tag, boot in [("cluster", boot_cluster), ("construct", boot_construct)]:
        np.savez(run_dir / f"bootstrap_{tag}.npz", **boot)

    def summarize(boot, replicates=5000):
        def arm_summary(n):
            reg = float(arm_regrets[n].mean())
            return {"mean_regret": reg,
                    "relative_regret_reduction_pct": float(100 * (random_regret - reg) / random_regret),
                    "regret_ci95": [float(x) for x in np.percentile(boot[n], [2.5, 97.5])]}

        def contrast(a, b):
            point = float(arm_regrets[b].mean() - arm_regrets[a].mean())
            dist = boot[b] - boot[a]
            ci = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
            p = float(sign_p(dist, replicates))
            return {"delta": point, "ci95": ci, "p": p,
                    "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}

        contrasts = {f"{n}_minus_random": contrast("random", n) for n in arms if n != "random"}
        contrasts["rgs_v3_minus_blind_proxy"] = contrast("blind_proxy", "rgs_v3")
        contrasts["ensemble_fallback_minus_onehot_ridge"] = contrast("onehot_ridge", "ensemble_fallback")
        contrasts["cnn_trainonly_minus_onehot_ridge"] = contrast("onehot_ridge", "cnn_trainonly")
        return {"arms": {n: arm_summary(n) for n in arms}, "contrasts": contrasts}

    primary = summarize(boot_cluster)
    secondary = summarize(boot_construct)

    tie_ceiling = float(tie_aware_recall_ceiling(test_labels))
    budget = {}
    for cap in (1, 4, 16, 64):
        sel = selected_regrets(test_labels, arms["rgs_v3"], test_ids, test_perms, cap=cap)
        oracle_b = np.empty(len(SEEDS))
        for k, order in enumerate(test_perms):
            oracle_b[k] = test_labels[oracle_index(test_labels, test_ids)] - max(test_labels[i] for i in order[:cap])
        budget[str(cap)] = {"rgs_v3_mean_regret": float(sel.mean()),
                            "rgs_v3_rel_reduction_pct": float(100 * (random_regret - sel.mean()) / random_regret),
                            "oracle_B_mean_regret": float(oracle_b.mean()),
                            "oracle_B_rel_reduction_pct": float(100 * (random_regret - oracle_b.mean()) / random_regret)}

    rgs_primary = primary["contrasts"]["rgs_v3_minus_random"]
    rgs_secondary = secondary["contrasts"]["rgs_v3_minus_random"]
    if rgs_primary["significant"] and rgs_primary["delta"] < 0:
        verdict = "success_repair"
    elif rgs_secondary["significant"] and rgs_secondary["delta"] < 0:
        verdict = "partial_assumption_dependent"
    else:
        verdict = "null_boundary"

    v2_summary = json.loads((TEAMS / "paper1_hek_n50_v2/results/summary.json").read_text())
    v2_rgs_ci = v2_summary["primary_cluster_bootstrap"]["contrasts"]["rgs_v2_minus_random"]["ci95"]
    v2_width = v2_rgs_ci[1] - v2_rgs_ci[0]
    v3_width = rgs_primary["ci95"][1] - rgs_primary["ci95"][0]
    predictions = {
        "P1_ci_width_shrink": {"v2_width": float(v2_width), "v3_width": float(v3_width),
                               "threshold": float(v2_width / 4), "met": bool(v3_width <= v2_width / 4)},
        "P2_cnn_dev_spearman": {"value": dev_audit["cnn_trainonly"]["dev_spearman"], "threshold": 0.15,
                                "met": bool(dev_audit["cnn_trainonly"]["dev_spearman"] >= 0.15)},
        "P3_gate_selects_v2_test_best": {"gate_arm": gate_arm,
                                         "met": bool(gate_arm in ("cnn_trainonly", "ensemble_fallback"))},
        "P4_rgs_primary_significant": {"met": bool(verdict == "success_repair")}
    }

    test_spearman = {n: float(stats.spearmanr(sc, test_labels).statistic) for n, sc in arms.items() if sc is not None}
    summary = {"analysis_id": protocol["analysis_id"], "protocol_sha256": digest,
               "surface": protocol["surface"], "surface_counts": manifest["counts"],
               "prefix_superset_audit_pass": prefix_report["pass"],
               "proxy_identity_audit": identity, "proxy_members": proxy_meta,
               "gate": gate, "exchangeability_train_dev": exchangeability,
               "test_constructs": int(test_mask.sum()), "test_clusters": len(cluster_list),
               "tie_aware_recall_ceiling_test": tie_ceiling,
               "test_spearman": test_spearman,
               "primary_cluster_bootstrap": primary, "secondary_construct_bootstrap": secondary,
               "budget_sweep_descriptive": budget,
               "ceiling_probe_meta": ceil_meta,
               "predictions": predictions,
               "verdict": verdict,
               "actual_cuda": True, "gpu_meta": gpu_meta,
               "elapsed_seconds": float(time.time() - t0),
               "negative_results_retained": True}
    dump_json(summary, run_dir / "summary.json")
    scores_out = pd.DataFrame({"id": ids_all, "cluster": cluster_arr, "label": labels_all,
                               "split": np.where(train_mask, "train", np.where(dev_mask, "dev", "test")),
                               **{n: sc for n, sc in candidate_scores.items()},
                               "ceiling_cnn_trainplusdev": ceil_sc})
    scores_out.to_csv(run_dir / "all_scores.tsv.gz", sep="\t", index=False)
    np.savez(run_dir / "test_arm_regrets.npz", **arm_regrets)
    print(json.dumps({"verdict": verdict, "gate_arm": gate_arm,
                      "rgs_primary": rgs_primary, "rgs_secondary": rgs_secondary,
                      "rgs_rel_pct": primary["arms"]["rgs_v3"]["relative_regret_reduction_pct"],
                      "predictions": predictions,
                      "elapsed_seconds": time.time() - t0}, indent=1), flush=True)


if __name__ == "__main__":
    sys.exit(main())