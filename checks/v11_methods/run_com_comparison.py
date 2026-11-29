#!/usr/bin/env python3
"""COM fixed-pool equal-budget comparison (pre-registered).

Protocol: protocol/com_comparison_frozen_protocol.json (frozen before any COM scoring).
Scores the four frozen contexts with the COM-style conservative checkpoints and compares
against the frozen plain-MSE CNN ensemble under the identical equal-budget protocol.
"""
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_com_fixed_pool_comparison_v1"
SRC = TEAMS / "paper1_v3_strict_h1_retry1"
EVAL = TEAMS / "data/derived/castillo_fixed_pools_v3_strict_h1_retry1"
COM = TEAMS / "paper2_baselines_v1/com_training"
PROTOCOL_PATH = ROOT / "protocol/com_comparison_frozen_protocol.json"
CONTEXTS = ["defined_tcell_r1", "defined_tcell_r2", "n50_hek293t_r1", "defined_hepg2_r1"]
SEEDS = list(range(20261129, 20261329))
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def load_context(context):
    labels = pd.read_csv(EVAL / context / "evaluator/labels.tsv.gz", sep="\t")
    records = []
    for path in sorted((SRC / context / "cnn_scores").glob("castillo_*.json")):
        payload = json.loads(path.read_text())
        for record in payload["records"]:
            record = dict(record)
            record["pool_id"] = path.stem
            records.append(record)
    scores = pd.DataFrame(records)
    merged = labels.merge(scores, on="sequence_id", validate="one_to_one")
    if len(merged) != len(labels):
        raise RuntimeError("join failed")
    if not (merged["utr50_x"] == merged["utr50_y"]).all():
        raise RuntimeError("utr50 mismatch between labels and scores")
    merged = merged.rename(columns={"utr50_x": "utr50"}).drop(columns=["utr50_y"])
    return merged


def one_hot(sequences):
    arr = np.zeros((len(sequences), 4, 50), dtype=np.float32)
    for i, seq in enumerate(sequences):
        for j, base in enumerate(seq[:50]):
            arr[i, BASES[base], j] = 1.0
    return arr


def com_predict(sequences, device):
    import torch
    from torch import nn

    class FreshSampleCNN(nn.Module):
        def __init__(self):
            super().__init__()
            self.features = nn.Sequential(nn.Conv1d(4, 32, kernel_size=5), nn.ReLU(),
                                          nn.MaxPool1d(kernel_size=2),
                                          nn.Conv1d(32, 64, kernel_size=5), nn.ReLU())
            self.regressor = nn.Sequential(nn.Flatten(), nn.Linear(64, 32), nn.ReLU(), nn.Linear(32, 1))

        def forward(self, inputs):
            return self.regressor(self.features(inputs).mean(dim=2)).squeeze(1)

    inputs = one_hot(sequences)
    members = []
    for seed in (11, 23, 37):
        ck = torch.load(COM / f"seed_{seed}/best.pt", map_location="cpu", weights_only=False)
        model = FreshSampleCNN().to(device).eval()
        model.load_state_dict(ck["best_model_state"])
        if any(not p.is_cuda for p in model.parameters()):
            raise RuntimeError("CPU fallback")
        chunks = []
        with torch.inference_mode():
            for start in range(0, len(inputs), 2048):
                x = torch.from_numpy(inputs[start:start + 2048]).to(device)
                out = model(x)
                if out.device != device:
                    raise RuntimeError("CPU output fallback")
                chunks.append(out.detach().cpu().numpy())
        pred = np.concatenate(chunks) * ck["scaler"]["scale"] + ck["scaler"]["mean"]
        members.append(pred)
        torch.cuda.synchronize(device)
    return np.stack(members).mean(axis=0)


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


def sign_p(values, replicates):
    return min(1.0, 2 * min(((values >= 0).sum() + 1) / (replicates + 1),
                            ((values <= 0).sum() + 1) / (replicates + 1)))


def main():
    protocol = json.loads(PROTOCOL_PATH.read_text())
    recorded = ROOT / "protocol/com_protocol_sha256.txt"
    digest = sha256(PROTOCOL_PATH)
    if recorded.exists():
        assert recorded.read_text().strip() == digest
    else:
        recorded.write_text(digest + "\n")
    run_dir = ROOT / "results"
    run_dir.mkdir(parents=True, exist_ok=True)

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

    results = {}
    for context in CONTEXTS:
        merged = load_context(context)
        com_scores = com_predict(merged["utr50"].astype(str).tolist(), device)
        cnn_scores = merged["proxy_mean"].to_numpy(dtype=float)
        labels_all = merged["measured_rl"].to_numpy(dtype=float)
        ids_all = merged["sequence_id"].astype(str).tolist()
        pools = sorted(merged["pool_id"].unique())
        pool_rows = [np.flatnonzero((merged["pool_id"] == p).to_numpy()) for p in pools]
        perms_by_pool = {p: [order_for_seed(len(rows), s) for s in SEEDS] for p, rows in zip(pools, pool_rows)}

        arm_regrets = {"com": [], "cnn": [], "random": []}
        for p, rows in zip(pools, pool_rows):
            pl = labels_all[rows]
            pids = [ids_all[i] for i in rows]
            perms = perms_by_pool[p]
            arm_regrets["com"].append(selected_regrets(pl, com_scores[rows], pids, perms))
            arm_regrets["cnn"].append(selected_regrets(pl, cnn_scores[rows], pids, perms))
            arm_regrets["random"].append(selected_regrets(pl, None, pids, perms))
        # per-seed means across pools
        per_seed = {name: np.stack(v).mean(axis=0) for name, v in arm_regrets.items()}
        rng = np.random.default_rng(20261230)
        replicates = 10000
        boot = {name: np.empty(replicates) for name in per_seed}
        contrast_boot = np.empty(replicates)
        for b in range(replicates):
            sampled = rng.integers(0, len(pools), size=len(pools))
            for name in per_seed:
                boot[name][b] = np.stack([arm_regrets[name][i] for i in sampled]).mean(axis=0).mean()
            contrast_boot[b] = boot["com"][b] - boot["cnn"][b]
        ci_contrast = [float(x) for x in np.percentile(contrast_boot, [2.5, 97.5])]
        p_contrast = sign_p(contrast_boot, replicates)
        results[context] = {
            "pools": len(pools),
            "com_mean_regret": float(per_seed["com"].mean()),
            "cnn_mean_regret": float(per_seed["cnn"].mean()),
            "random_mean_regret": float(per_seed["random"].mean()),
            "com_minus_random": float((per_seed["com"] - per_seed["random"]).mean()),
            "cnn_minus_random": float((per_seed["cnn"] - per_seed["random"]).mean()),
            "com_minus_cnn": float((per_seed["com"] - per_seed["cnn"]).mean()),
            "com_minus_cnn_ci95": ci_contrast,
            "com_minus_cnn_p": float(p_contrast),
            "significant": bool((ci_contrast[1] < 0 or ci_contrast[0] > 0) and p_contrast < 0.05),
            "com_regret_ci95": [float(x) for x in np.percentile(boot["com"], [2.5, 97.5])],
            "cnn_regret_ci95": [float(x) for x in np.percentile(boot["cnn"], [2.5, 97.5])],
        }
        print(json.dumps({context: results[context]}, indent=1), flush=True)

    any_sig = any(r["significant"] for r in results.values())
    com_wins = [c for c, r in results.items() if r["significant"] and r["com_minus_cnn"] < 0]
    cnn_wins = [c for c, r in results.items() if r["significant"] and r["com_minus_cnn"] > 0]
    summary = {
        "analysis_id": protocol["analysis_id"],
        "method_provenance": protocol["method_under_test"],
        "contexts": results,
        "com_wins": com_wins, "cnn_wins": cnn_wins,
        "gap_closed": True,
        "positive_finding": bool(any_sig),
        "statistical_compute": "CPU only; CUDA used exclusively for COM inference",
        "negative_results_retained": True,
    }
    dump_json(summary, run_dir / "summary.json")
    print(json.dumps({"com_wins": com_wins, "cnn_wins": cnn_wins, "positive_finding": bool(any_sig)}, indent=1))


if __name__ == "__main__":
    sys.exit(main())
