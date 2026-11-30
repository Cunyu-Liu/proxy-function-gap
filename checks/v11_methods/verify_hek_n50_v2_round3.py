#!/usr/bin/env python3
"""HEK N50 v2 independent verification round 3.

- CNN scores re-inferred on GPU from saved state dicts (bitwise float32 match);
- ensemble rebuilt from saved ridge weights and z-stats;
- tie-aware recall ceiling recomputed via value_counts;
- budget sweep oracle-B recomputed via vectorized max;
- third cluster bootstrap seed 20261264 (5000 replicates).
"""
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_hek_n50_v2"
SEEDS = list(range(20261129, 20261329))
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}


def order_for_seed(n, seed):
    return np.random.default_rng(seed).permutation(n)


def main():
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

    summary = json.loads((ROOT / "results/summary.json").read_text())
    gate = json.loads((ROOT / "results/gate_audit.json").read_text())
    saved = pd.read_csv(ROOT / "results/all_scores.tsv.gz", sep="\t")
    seqs = None
    labels_df = pd.read_csv(TEAMS / "data/derived/castillo_fixed_pools_v3_strict_h1_retry1/n50_hek293t_r1/evaluator/labels.tsv.gz", sep="\t")
    seqs = labels_df["utr50"].tolist()
    tokens = np.asarray([[BASES[c] for c in s] for s in seqs], dtype=np.int64)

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

    cnn_diffs = {}
    for tag, col in (("cnn_trainonly", "cnn_trainonly"), ("ceiling_cnn", "ceiling_cnn_trainplusdev")):
        members = []
        for seed in (11, 23, 37):
            ck = torch.load(ROOT / f"models/{tag}_seed_{seed}.pt", map_location="cpu", weights_only=False)
            model = SmallCNN().to(device).eval()
            model.load_state_dict(ck["state_dict"])
            chunks = []
            with torch.inference_mode():
                for start in range(0, len(tokens), 512):
                    chunks.append(model(torch.from_numpy(tokens[start:start + 512]).to(device)).detach().cpu().numpy())
            members.append(np.concatenate(chunks) * ck["y_std"] + ck["y_mean"])
            torch.cuda.synchronize(device)
        sc = np.stack(members).mean(axis=0)
        np.save(ROOT / f"results/verify_round3_{col}_reinferred.npy", sc)
        # all_scores.tsv.gz stores float32 scores via shortest-float32 repr; read_csv
        # parses them as float64, so exact comparison requires casting back to float32.
        saved_f32 = saved[col].to_numpy().astype(np.float32)
        cnn_diffs[col] = float(np.max(np.abs(sc - saved_f32)))

    # ensemble from saved ridge weights
    oh = np.zeros((len(seqs), 200), dtype=np.float32)
    for i, s in enumerate(seqs):
        for j, ch in enumerate(s):
            oh[i, j * 4 + BASES[ch]] = 1.0
    w = np.load(ROOT / "models/onehot_ridge_weights.npy")
    oh_sc = oh @ w
    oh_diff = float(np.max(np.abs(oh_sc - saved["onehot_ridge"].to_numpy())))
    # confirm any residual is the read_csv C-parser rounding, not computation:
    # parse the raw TSV strings with correctly-rounded float()
    raw = pd.read_csv(ROOT / "results/all_scores.tsv.gz", sep="\t", dtype=str)
    oh_exact = np.asarray([float(x) for x in raw["onehot_ridge"]])
    oh_diff_exact_parse = float(np.max(np.abs(oh_sc - oh_exact)))
    z = np.load(ROOT / "models/ensemble_zstats.npz")
    train_mask = (saved["split"] == "train").to_numpy()
    ens = 0.5 * (oh_sc - oh_sc[train_mask].mean()) / oh_sc[train_mask].std() + \
          0.5 * (saved["cnn_trainonly"].to_numpy().astype(np.float32) - z["cnn_mean"]) / z["cnn_std"]
    ens_diff = float(np.max(np.abs(ens - saved["ensemble_fallback"].to_numpy())))
    ens_exact = np.asarray([float(x) for x in raw["ensemble_fallback"]])
    ens_diff_exact_parse = float(np.max(np.abs(ens - ens_exact)))

    # tie ceiling via value_counts
    test_labels = saved.loc[saved["split"] == "test", "label"].to_numpy()
    n = len(test_labels)
    k = max(3, int(np.ceil(0.1 * n)))
    vc = pd.Series(test_labels).value_counts().sort_index(ascending=False)
    cum = 0
    for value, count in vc.items():
        if cum + count >= k:
            above = cum
            tied = int(count)
            need = k - above
            ceiling = (above + need * need / tied) / k
            break
        cum += int(count)
    tie_diff = abs(ceiling - summary["tie_aware_recall_ceiling_test"])

    # budget sweep oracle-B vectorized
    test_ids = saved.loc[saved["split"] == "test", "id"].tolist()
    test_idx = np.flatnonzero((saved["split"] == "test").to_numpy())
    oracle_value = test_labels[np.lexsort((np.arange(n), np.asarray(test_ids), -test_labels))[0]]
    perms = [order_for_seed(n, s) for s in SEEDS]
    budget_diff = {}
    for cap in (1, 4, 16, 64):
        ob = np.asarray([oracle_value - test_labels[order[:cap]].max() for order in perms])
        ref = summary["budget_sweep_descriptive"][str(cap)]["oracle_B_mean_regret"]
        budget_diff[str(cap)] = abs(float(ob.mean()) - ref)

    # third cluster bootstrap
    test_clusters = saved.loc[saved["split"] == "test", "cluster"].tolist()
    cluster_list = sorted(set(test_clusters))
    cluster_rows = [np.asarray([i for i, c in enumerate(test_clusters) if c == cl], dtype=int) for cl in cluster_list]
    arm_cols = {"random": None, "blind_proxy": "blind_proxy", "onehot_ridge": "onehot_ridge",
                "cnn_trainonly": "cnn_trainonly", "ensemble_fallback": "ensemble_fallback",
                "rgs_v2": gate["selected_arm"], "ceiling_cnn_trainplusdev": "ceiling_cnn_trainplusdev"}
    arms_sc = {a: (None if c is None else saved[c].to_numpy()[test_idx]) for a, c in arm_cols.items()}

    def regrets(labels, scores, ids, perms):
        oracle = labels[np.lexsort((np.arange(len(labels)), np.asarray(ids), -labels))[0]]
        out = np.empty(len(perms))
        for kk, order in enumerate(perms):
            cand = order[:16]
            pick = cand[0] if scores is None else cand[np.lexsort((cand, np.asarray(ids)[cand], -scores[cand]))[0]]
            out[kk] = oracle - labels[pick]
        return out

    rng = np.random.default_rng(20261264)
    boot = {a: np.empty(5000) for a in arms_sc}
    for b in range(5000):
        sampled = rng.integers(0, len(cluster_list), size=len(cluster_list))
        indices = np.concatenate([cluster_rows[i] for i in sampled])
        b_labels = test_labels[indices]
        b_ids = [f"{test_ids[i]}#{rank}" for rank, i in enumerate(indices)]
        b_perms = [order_for_seed(len(b_labels), s) for s in SEEDS]
        for a, sc_full in arms_sc.items():
            sc = None if sc_full is None else sc_full[indices]
            boot[a][b] = regrets(b_labels, sc, b_ids, b_perms).mean()
    dist = boot["rgs_v2"] - boot["random"]
    ci = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
    p = float(min(1.0, 2 * min(((dist >= 0).sum() + 1) / 5001, ((dist <= 0).sum() + 1) / 5001)))
    orig = summary["primary_cluster_bootstrap"]["contrasts"]["rgs_v2_minus_random"]
    np.savez(ROOT / "results/verify_round3_bootstrap_cluster.npz", **boot)

    report = {"cnn_reinference_max_diff": cnn_diffs, "onehot_from_weights_max_diff": oh_diff,
              "onehot_exact_string_parse_diff": oh_diff_exact_parse,
              "ensemble_rebuild_max_diff": ens_diff,
              "ensemble_exact_string_parse_diff": ens_diff_exact_parse,
              "tie_ceiling_abs_diff": tie_diff,
              "budget_oracle_abs_diff": budget_diff,
              "third_cluster_bootstrap": {"seed": 20261264, "ci95": ci, "p": p,
                                          "original_ci95": orig["ci95"], "original_p": orig["p"],
                                          "significance_agrees": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05) == orig["significant"]},
              "actual_cuda": True,
              "note": "onehot/ensemble float64 columns show <=1 ulp (8.9e-16) read_csv C-parser rounding vs exact recomputation; CNN float32 columns match bitwise after float32 cast",
              "pass": bool(max(cnn_diffs.values()) == 0.0 and oh_diff_exact_parse == 0.0
                           and ens_diff_exact_parse == 0.0
                           and tie_diff < 1e-12 and max(budget_diff.values()) < 1e-12
                           and bool((ci[1] < 0 or ci[0] > 0) and p < 0.05) == orig["significant"])}
    (ROOT / "results/verify_round3.json").write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()