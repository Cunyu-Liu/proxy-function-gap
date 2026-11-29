#!/usr/bin/env python3
"""P2a replication on the Ogden frozen test split (pre-registered).

Protocol: protocol/p2a_ogden_gate_frozen_protocol.json (frozen before any gate computation).
Calibrates the TRGS gate on the Ogden dev split and evaluates once on the frozen test split.
"""
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_p2a_ogden_gate_v1")
OGDEN = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_independent_ogden_v1")
PROTOCOL_PATH = ROOT / "protocol/p2a_ogden_gate_frozen_protocol.json"
AA_ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INT = {aa: i for i, aa in enumerate(AA_ALPHABET)}
CAP = 16
SEEDS = list(range(20261129, 20261329))
REPLICATES = 2000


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


def choose(order, scores, ids, cap=CAP):
    return sorted(order[:cap], key=lambda i: (-scores[i], ids[i], int(i)))[0]


def selected_regrets(labels, scores, ids, perms):
    oracle_value = labels[oracle_index(labels, ids)]
    regrets = np.empty(len(perms))
    for k, order in enumerate(perms):
        index = int(order[0]) if scores is None else choose(order, scores, ids, CAP)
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


def cnn_predict_all(frame, tokens):
    import torch
    from torch import nn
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
        if any(not p.is_cuda for p in model.parameters()):
            raise RuntimeError("CPU model fallback")
        x = torch.from_numpy(tokens).to(device)
        with torch.inference_mode():
            out = model(x)
            if out.device != device:
                raise RuntimeError("CPU output fallback")
        members.append(out.detach().cpu().numpy() * checkpoint["y_std"] + checkpoint["y_mean"])
        torch.cuda.synchronize(device)
    return np.stack(members).mean(axis=0), str(torch.cuda.get_device_name(0))


def main():
    protocol = json.loads(PROTOCOL_PATH.read_text())
    recorded = ROOT / "protocol/p2a_ogden_protocol_sha256.txt"
    digest = sha256(PROTOCOL_PATH)
    if recorded.exists():
        assert recorded.read_text().strip() == digest, "protocol hash changed after freezing"
    else:
        recorded.write_text(digest + "\n")
    run_dir = ROOT / "results"
    run_dir.mkdir(parents=True, exist_ok=True)

    pool = pd.read_csv(OGDEN / "derived/ogden_aav2_liver_tropism_pool.tsv.gz", sep="\t")
    ridge = pd.read_csv(OGDEN / "derived/ridge_predictions.tsv", sep="\t")
    merged = pool.merge(ridge, on=["sequence", "split", "component_id"], validate="one_to_one",
                        suffixes=("", "_ridge"))
    if len(merged) != len(pool):
        raise RuntimeError("Ridge join failed")
    if not np.allclose(merged["endpoint_log2_tropism"], merged["endpoint_log2_tropism_ridge"],
                       rtol=0, atol=1e-12):
        raise RuntimeError("Endpoint mismatch between pool and ridge predictions")
    merged = merged.drop(columns=["endpoint_log2_tropism_ridge"])

    tokens = np.asarray([[AA_TO_INT[aa] for aa in seq] for seq in merged["sequence"]], dtype=np.int64)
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
    cnn_scores, gpu_name = cnn_predict_all(merged, tokens)
    dump_json({"gpu": gpu_name, "cpu_fallback": False, "labels_read": False,
               "note": "Frozen checkpoints re-scored on the full pool; identical to the P1b inference"},
              run_dir / "cuda_inference.json")

    labels_all = merged["endpoint_log2_tropism"].to_numpy(dtype=float)
    ridge_scores = merged["prediction"].to_numpy(dtype=float)
    ids_all = merged["sequence"].astype(str).tolist()
    dev_mask = (merged["split"] == "dev").to_numpy()
    test_mask = (merged["split"] == "test").to_numpy()

    # --- dev calibration ---
    dev_labels = labels_all[dev_mask]
    dev_ids = [ids_all[i] for i in np.flatnonzero(dev_mask)]
    dev_perms = [order_for_seed(len(dev_labels), seed) for seed in SEEDS]
    cnn_recall, k_dev = tail_recall(dev_labels, cnn_scores[dev_mask])
    ridge_recall, _ = tail_recall(dev_labels, ridge_scores[dev_mask])
    cnn_dev, _ = selected_regrets(dev_labels, cnn_scores[dev_mask], dev_ids, dev_perms)
    ridge_dev, _ = selected_regrets(dev_labels, ridge_scores[dev_mask], dev_ids, dev_perms)
    random_dev, _ = selected_regrets(dev_labels, None, dev_ids, dev_perms)
    g1 = cnn_recall > ridge_recall
    g2 = cnn_dev.mean() < ridge_dev.mean()
    gate_trusts = bool(g1 and g2)
    gate_audit = {
        "dev_constructs": int(dev_mask.sum()), "k_decile": k_dev,
        "cnn_tail_recall": cnn_recall, "ridge_tail_recall": ridge_recall,
        "cnn_dev_bon16_regret": float(cnn_dev.mean()),
        "ridge_dev_bon16_regret": float(ridge_dev.mean()),
        "random_dev_regret": float(random_dev.mean()),
        "g1_reliability": bool(g1), "g2_decision": bool(g2), "gate_trusts": gate_trusts,
        "recorded_before_test_evaluation": True,
    }
    dump_json(gate_audit, run_dir / "gate_audit.json")
    print(json.dumps(gate_audit, indent=1), flush=True)

    # --- frozen test evaluation ---
    test_labels = labels_all[test_mask]
    test_ids = [ids_all[i] for i in np.flatnonzero(test_mask)]
    test_components = merged.loc[test_mask, "component_id"].astype(str).tolist()
    test_perms = [order_for_seed(int(test_mask.sum()), seed) for seed in SEEDS]
    trgs_scores = cnn_scores[test_mask] if gate_trusts else ridge_scores[test_mask]
    arms = {"blind_cnn_bon": cnn_scores[test_mask], "random_n": None,
            "ridge_bon": ridge_scores[test_mask], "trgs": trgs_scores}
    arm_regrets = {}
    for name, scores in arms.items():
        regrets, _ = selected_regrets(test_labels, scores, test_ids, test_perms)
        arm_regrets[name] = regrets

    comp_list = sorted(set(test_components))
    comp_rows = [np.asarray([i for i, c in enumerate(test_components) if c == comp], dtype=int)
                 for comp in comp_list]
    rng = np.random.default_rng(20261213)
    boot = {name: np.empty(REPLICATES) for name in arms}
    for b in range(REPLICATES):
        sampled = rng.integers(0, len(comp_list), size=len(comp_list))
        indices = np.concatenate([comp_rows[i] for i in sampled])
        b_labels = test_labels[indices]
        b_ids = [f"{test_ids[i]}#{rank}" for rank, i in enumerate(indices)]
        b_perms = [order_for_seed(len(b_labels), seed) for seed in SEEDS]
        for name, scores_full in arms.items():
            if scores_full is None:
                regrets, _ = selected_regrets(b_labels, None, b_ids, b_perms)
            else:
                regrets, _ = selected_regrets(b_labels, scores_full[indices], b_ids, b_perms)
            boot[name][b] = regrets.mean()
        if (b + 1) % 500 == 0:
            print(f"bootstrap {b + 1}/{REPLICATES}", flush=True)

    def arm_summary(name):
        regrets = arm_regrets[name]
        random_regret = float(arm_regrets["random_n"].mean())
        arm_regret = float(regrets.mean())
        relative = 100.0 * (random_regret - arm_regret) / random_regret
        return {"mean_regret": arm_regret,
                "regret_ci95": [float(x) for x in np.percentile(boot[name], [2.5, 97.5])],
                "random_regret_mean": random_regret,
                "relative_regret_reduction_pct": relative}

    arm_results = {name: arm_summary(name) for name in arms}

    def contrast(name_a, name_b):
        point = float(arm_regrets[name_b].mean() - arm_regrets[name_a].mean())
        distribution = boot[name_b] - boot[name_a]
        ci = [float(x) for x in np.percentile(distribution, [2.5, 97.5])]
        p = sign_p(distribution, REPLICATES)
        return {"delta": point, "ci95": ci, "p_two_sided_sign": float(p),
                "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}

    contrasts = {
        "trgs_minus_blind_cnn": contrast("blind_cnn_bon", "trgs"),
        "trgs_minus_random": contrast("random_n", "trgs"),
        "trgs_minus_ridge": contrast("ridge_bon", "trgs"),
        "blind_cnn_minus_ridge": contrast("ridge_bon", "blind_cnn_bon"),
        "blind_cnn_minus_random": contrast("random_n", "blind_cnn_bon"),
        "ridge_minus_random": contrast("random_n", "ridge_bon"),
    }
    if gate_trusts:
        success = bool(contrasts["blind_cnn_minus_ridge"]["significant"]
                       and contrasts["blind_cnn_minus_ridge"]["delta"] < 0
                       and contrasts["blind_cnn_minus_random"]["significant"]
                       and contrasts["blind_cnn_minus_random"]["delta"] < 0
                       and arm_results["blind_cnn_bon"]["relative_regret_reduction_pct"] >= 10.0)
    else:
        success = bool(contrasts["trgs_minus_blind_cnn"]["significant"]
                       and contrasts["trgs_minus_blind_cnn"]["delta"] < 0
                       and arm_results["trgs"]["relative_regret_reduction_pct"] >= 10.0)
    summary = {
        "analysis_id": protocol["analysis_id"],
        "evidence_boundary": protocol["evidence_boundary"],
        "gate": gate_audit,
        "test_constructs": int(test_mask.sum()),
        "test_components": len(comp_list),
        "algorithm_seeds": len(SEEDS),
        "bootstrap_replicates": REPLICATES,
        "arms": arm_results,
        "contrasts": contrasts,
        "branch": "trusts" if gate_trusts else "rejects",
        "success_rule_met": success,
        "success_rule": protocol["success_rule"],
        "statistical_compute": "CPU only; CUDA used exclusively for frozen model inference",
        "outer_tuning": False,
        "negative_results_retained": True,
    }
    dump_json(summary, run_dir / "summary.json")
    print(json.dumps({"branch": "trusts" if gate_trusts else "rejects",
                      "arms": {k: {"regret": round(v["mean_regret"], 4),
                                   "rel_pct": round(v["relative_regret_reduction_pct"], 3),
                                   "ci95": [round(x, 4) for x in v["regret_ci95"]]}
                               for k, v in arm_results.items()},
                      "contrasts": {k: {"delta": round(v["delta"], 4), "ci95": [round(x, 4) for x in v["ci95"]],
                                        "p": v["p_two_sided_sign"]} for k, v in contrasts.items()},
                      "success_rule_met": success}, indent=1), flush=True)


if __name__ == "__main__":
    sys.exit(main())
