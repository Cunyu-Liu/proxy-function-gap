#!/usr/bin/env python3
"""GSE349290 quasi-prospective same-endpoint evaluation (pre-registered).

Protocol: protocol/gse349290_frozen_protocol.json (frozen before evaluation).
Frozen 4-mer MLP zero-shot + RGS gate + dev-trained ridge fallback on the reconstructed
5'UTR SNV pool; tile-cluster bootstrap.
"""
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_gse349290_quasiprospective_v1"
KMER = TEAMS / "kmer_proxy_v1_retry1/training"
PROTOCOL_PATH = ROOT / "protocol/gse349290_frozen_protocol.json"
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
SEEDS = list(range(20261129, 20261329))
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
    values[258] = max((len(p) for p in sequence.replace("A", " ").replace("C", " ").replace("G", " ").split()), default=0) / 50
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


def main():
    protocol = json.loads(PROTOCOL_PATH.read_text())
    recorded = ROOT / "protocol/gse_protocol_sha256.txt"
    digest = sha256(PROTOCOL_PATH)
    if recorded.exists():
        assert recorded.read_text().strip() == digest
    else:
        recorded.write_text(digest + "\n")
    run_dir = ROOT / "results"
    run_dir.mkdir(parents=True, exist_ok=True)

    frame = pd.read_csv(ROOT / "derived/gse349290_5utr_derived.tsv.gz", sep="\t")
    frame["construct_id"] = frame["tile"] + "|" + frame["allele"] + "|" + frame["mr"]
    tiles_sorted = sorted(frame["tile"].unique(),
                          key=lambda t: hashlib.sha256(f"20261240:{t}".encode()).hexdigest())
    half = len(tiles_sorted) // 2
    dev_tiles = set(tiles_sorted[:half])
    frame["half"] = np.where(frame["tile"].isin(dev_tiles), "dev", "test")
    print(f"constructs={len(frame)} tiles={len(tiles_sorted)} dev={int((frame['half']=='dev').sum())} test={int((frame['half']=='test').sum())}", flush=True)

    features = np.stack([kmer_features(s) for s in frame["construct"].astype(str)])
    labels_all = frame["endpoint_mrl"].to_numpy(dtype=float)
    ids_all = frame["construct_id"].astype(str).tolist()
    tiles_all = frame["tile"].astype(str).tolist()
    dev_mask = (frame["half"] == "dev").to_numpy()
    test_mask = ~dev_mask

    os.environ["CUDA_VISIBLE_DEVICES"] = "0"
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    import torch
    from torch import nn
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA required")
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    device = torch.device("cuda:0")

    class KmerRegressor(nn.Module):
        def __init__(self):
            super().__init__()
            self.layers = nn.Sequential(nn.Linear(259, 32), nn.ReLU(), nn.Linear(32, 1))

        def forward(self, x):
            return self.layers(x).squeeze(1)

    members = []
    for seed in (101, 202, 303):
        ck = torch.load(KMER / f"seed_{seed}/best.pt", map_location="cpu", weights_only=False)
        model = KmerRegressor().to(device).eval()
        model.load_state_dict(ck["model_state"])
        chunks = []
        with torch.inference_mode():
            for start in range(0, len(features), 4096):
                x = torch.from_numpy(features[start:start + 4096]).to(device)
                out = model(x)
                chunks.append((out * ck["scaler"]["scale"] + ck["scaler"]["mean"]).detach().cpu().numpy())
        members.append(np.concatenate(chunks))
        torch.cuda.synchronize(device)
    frozen_scores = np.stack(members).mean(axis=0)
    dump_json({"gpu": torch.cuda.get_device_name(0), "cpu_fallback": False, "labels_read": False},
              run_dir / "cuda_inference.json")

    # dev ridge fallback
    dev_genes = frame.loc[dev_mask, "tile"].to_numpy()
    select_rank = np.asarray([hashlib.sha256(f"20261242:{t}".encode()).hexdigest() for t in dev_genes])
    order = np.argsort(select_rank, kind="stable")
    cut = int(0.8 * len(order))
    best_alpha, best_mse = None, float("inf")
    for alpha in ALPHAS:
        w = ridge_fit(features[dev_mask][order[:cut]], labels_all[dev_mask][order[:cut]], alpha)
        mse = float(np.mean((features[dev_mask][order[cut:]] @ w - labels_all[dev_mask][order[cut:]]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    w = ridge_fit(features[dev_mask], labels_all[dev_mask], best_alpha)
    ridge_scores = features @ w

    dev_labels = labels_all[dev_mask]
    dev_ids = [ids_all[i] for i in np.flatnonzero(dev_mask)]
    dev_perms = [order_for_seed(len(dev_labels), s) for s in SEEDS]
    p_recall, k_dev = tail_recall(dev_labels, frozen_scores[dev_mask])
    r_recall, _ = tail_recall(dev_labels, ridge_scores[dev_mask])
    p_dev = selected_regrets(dev_labels, frozen_scores[dev_mask], dev_ids, dev_perms).mean()
    r_dev = selected_regrets(dev_labels, ridge_scores[dev_mask], dev_ids, dev_perms).mean()
    gate_trusts = bool(p_recall > r_recall and p_dev < r_dev)
    gate_audit = {"dev_constructs": int(dev_mask.sum()), "k_decile": k_dev,
                  "proxy_tail_recall": p_recall, "ridge_tail_recall": r_recall,
                  "proxy_dev_regret": float(p_dev), "ridge_dev_regret": float(r_dev),
                  "gate_trusts": gate_trusts, "ridge_alpha": best_alpha,
                  "recorded_before_test_evaluation": True}
    dump_json(gate_audit, run_dir / "gate_audit.json")
    print(json.dumps(gate_audit, indent=1), flush=True)

    test_labels = labels_all[test_mask]
    test_ids = [ids_all[i] for i in np.flatnonzero(test_mask)]
    test_tiles = [tiles_all[i] for i in np.flatnonzero(test_mask)]
    test_perms = [order_for_seed(len(test_labels), s) for s in SEEDS]
    rgs_scores = frozen_scores[test_mask] if gate_trusts else ridge_scores[test_mask]
    arms = {"blind_frozen_bon": frozen_scores[test_mask], "random_n": None,
            "ridge_bon": ridge_scores[test_mask], "rgs": rgs_scores}
    arm_regrets = {name: selected_regrets(test_labels, sc, test_ids, test_perms) for name, sc in arms.items()}

    tile_list = sorted(set(test_tiles))
    tile_rows = [np.asarray([i for i, t in enumerate(test_tiles) if t == tl], dtype=int) for tl in tile_list]
    rng = np.random.default_rng(20261241)
    replicates = 10000
    boot = {name: np.empty(replicates) for name in arms}
    for b in range(replicates):
        sampled = rng.integers(0, len(tile_list), size=len(tile_list))
        indices = np.concatenate([tile_rows[i] for i in sampled])
        b_labels = test_labels[indices]
        b_ids = [f"{test_ids[i]}#{rank}" for rank, i in enumerate(indices)]
        b_perms = [order_for_seed(len(b_labels), s) for s in SEEDS]
        for name, sc_full in arms.items():
            sc = None if sc_full is None else sc_full[indices]
            boot[name][b] = selected_regrets(b_labels, sc, b_ids, b_perms).mean()
        if (b + 1) % 1000 == 0:
            print(f"bootstrap {b + 1}/{replicates}", flush=True)

    def arm_summary(name):
        reg = arm_regrets[name]
        random_regret = float(arm_regrets["random_n"].mean())
        arm_regret = float(reg.mean())
        rel = 100.0 * (random_regret - arm_regret) / random_regret
        entry = {"mean_regret": arm_regret,
                 "regret_ci95": [float(x) for x in np.percentile(boot[name], [2.5, 97.5])],
                 "random_regret_mean": random_regret, "relative_regret_reduction_pct": rel}
        if name != "random_n":
            sc = arms[name]
            entry["tail_recall_decile"], entry["k_decile"] = tail_recall(test_labels, sc)
            entry["global_spearman"] = float(stats.spearmanr(sc, test_labels).statistic)
        return entry

    arm_results = {name: arm_summary(name) for name in arms}

    def contrast(a, b):
        point = float(arm_regrets[b].mean() - arm_regrets[a].mean())
        dist = boot[b] - boot[a]
        ci = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
        p = sign_p(dist, replicates)
        return {"delta": point, "ci95": ci, "p_two_sided_sign": float(p),
                "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}

    contrasts = {
        "blind_frozen_minus_random": contrast("random_n", "blind_frozen_bon"),
        "rgs_minus_blind_frozen": contrast("blind_frozen_bon", "rgs"),
        "rgs_minus_random": contrast("random_n", "rgs"),
        "ridge_minus_random": contrast("random_n", "ridge_bon"),
        "blind_frozen_minus_ridge": contrast("ridge_bon", "blind_frozen_bon"),
    }
    transfer_positive = bool(contrasts["blind_frozen_minus_random"]["significant"]
                             and contrasts["blind_frozen_minus_random"]["delta"] < 0
                             and arm_results["blind_frozen_bon"]["relative_regret_reduction_pct"] >= 10.0)
    summary = {
        "analysis_id": protocol["analysis_id"],
        "quasi_prospective_note": protocol["quasi_prospective_note"],
        "constructs": len(frame), "tiles": len(tiles_sorted),
        "test_constructs": int(test_mask.sum()), "test_tiles": len(tile_list),
        "gate": gate_audit, "arms": arm_results, "contrasts": contrasts,
        "same_endpoint_transfer_positive": transfer_positive,
        "success_rule": protocol["evaluation"]["success_rule"],
        "statistical_compute": "CPU only; CUDA used exclusively for frozen model inference",
        "negative_results_retained": True,
    }
    dump_json(summary, run_dir / "summary.json")
    print(json.dumps({"gate_trusts": gate_trusts, "transfer_positive": transfer_positive,
                      "arms": {k: {"regret": round(v["mean_regret"], 4),
                                   "rel_pct": round(v["relative_regret_reduction_pct"], 3),
                                   "recall": v.get("tail_recall_decile"),
                                   "ci95": [round(x, 4) for x in v["regret_ci95"]]}
                               for k, v in arm_results.items()},
                      "contrasts": {k: {"delta": round(v["delta"], 4),
                                        "ci95": [round(x, 4) for x in v["ci95"]],
                                        "p": v["p_two_sided_sign"]} for k, v in contrasts.items()}}, indent=1), flush=True)


if __name__ == "__main__":
    sys.exit(main())
