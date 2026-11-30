#!/usr/bin/env python3
"""HEK N50 v2 surface-repair experiment (frozen protocol hek_n50_v2_frozen_protocol.json).

Single frozen-test evaluation of RGS-v2 (dev-calibrated argmin-regret gate over
{frozen proxy, one-hot ridge (cluster-LOO CV), train-only small CNN, z-ensemble})
plus a non-deployable train+dev ceiling CNN, tie-aware recall ceiling, pool
exchangeability check and a descriptive budget sweep. Primary inference: 4-pool
cluster bootstrap; secondary: construct bootstrap under pool exchangeability.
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
ROOT = TEAMS / "paper1_hek_n50_v2"
SRC = TEAMS / "paper1_v3_strict_h1_retry1"
EVAL = TEAMS / "data/derived/castillo_fixed_pools_v3_strict_h1_retry1"
REPO = Path("/home/proxy-function-gap")
SEEDS = list(range(20261129, 20261329))
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
ALPHAS = [1.0, 10.0, 100.0, 1000.0, 10000.0]
SEED_SPLIT = 20261252
CNN_SEEDS = (11, 23, 37)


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
    return np.stack(members).mean(axis=0), {"y_mean": y_mean, "y_std": y_std, "members": meta}


def main():
    protocol_path = REPO / "checks/v11_methods/hek_n50_v2_frozen_protocol.json"
    protocol = json.loads(protocol_path.read_text())
    proto_dir = ROOT / "protocol"
    proto_dir.mkdir(parents=True, exist_ok=True)
    frozen_copy = proto_dir / "hek_n50_v2_frozen_protocol.json"
    if not frozen_copy.exists():
        frozen_copy.write_bytes(protocol_path.read_bytes())
    recorded = proto_dir / "hek_n50_v2_protocol_sha256.txt"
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

    frame = load_frame()
    clusters_sorted = sorted(frame["cluster"].unique(),
                             key=lambda c: hashlib.sha256(f"{SEED_SPLIT}:{c}".encode()).hexdigest())
    n_cl = len(clusters_sorted)
    n_train = int(round(n_cl * 0.5))
    n_dev = int(round(n_cl * 0.25))
    train_clusters = clusters_sorted[:n_train]
    dev_clusters = clusters_sorted[n_train:n_train + n_dev]
    test_clusters = clusters_sorted[n_train + n_dev:]
    assert sorted(train_clusters) == sorted(protocol["split"]["train_pools"])
    assert sorted(dev_clusters) == sorted(protocol["split"]["dev_pools"])
    assert sorted(test_clusters) == sorted(protocol["split"]["test_pools"])
    cluster_arr = frame["cluster"].to_numpy()
    train_mask = frame["cluster"].isin(set(train_clusters)).to_numpy()
    dev_mask = frame["cluster"].isin(set(dev_clusters)).to_numpy()
    test_mask = ~(train_mask | dev_mask)
    labels_all = frame["label"].to_numpy(dtype=float)
    ids_all = frame["id"].astype(str).tolist()
    seqs = frame["sequence"].astype(str).tolist()
    tokens = np.asarray([[BASES[c] for c in s] for s in seqs], dtype=np.int64)

    # ---- train-only fallbacks ----
    oh = np.stack([onehot_features(s) for s in seqs])
    cv_mse = {a: [] for a in ALPHAS}
    for held in train_clusters:
        fit_mask = train_mask & (cluster_arr != held)
        val_mask = train_mask & (cluster_arr == held)
        for a in ALPHAS:
            w = ridge_fit(oh[fit_mask], labels_all[fit_mask], a)
            cv_mse[a].append(float(np.mean((oh[val_mask] @ w - labels_all[val_mask]) ** 2)))
    mean_mse = {a: float(np.mean(v)) for a, v in cv_mse.items()}
    best_alpha = min(mean_mse, key=mean_mse.get)
    w_oh = ridge_fit(oh[train_mask], labels_all[train_mask], best_alpha)
    oh_sc = oh @ w_oh
    np.save(model_dir / "onehot_ridge_weights.npy", w_oh)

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
    candidate_scores = {"blind_proxy": frame["proxy"].to_numpy(dtype=float),
                        "onehot_ridge": oh_sc, "cnn_trainonly": cnn_sc, "ensemble_fallback": ens_sc}
    dev_audit = {}
    for name, sc in candidate_scores.items():
        reg = float(selected_regrets(dev_labels, sc[dev_mask], dev_ids, dev_perms).mean())
        dev_audit[name] = {"dev_regret": reg,
                           "dev_rel_reduction_pct": float(100 * (random_dev - reg) / random_dev),
                           "dev_tail_recall": float(tail_recall(dev_labels, sc[dev_mask])),
                           "dev_spearman": float(stats.spearmanr(sc[dev_mask], dev_labels).statistic),
                           "dev_score_std": float(np.std(sc[dev_mask]))}
    preference = ["ensemble_fallback", "onehot_ridge", "cnn_trainonly", "blind_proxy"]
    best_regret = min(a["dev_regret"] for a in dev_audit.values())
    tied = [n for n in preference if abs(dev_audit[n]["dev_regret"] - best_regret) <= 1e-12]
    gate_arm = tied[0]
    v1_trusts = bool(dev_audit["blind_proxy"]["dev_tail_recall"] > dev_audit["onehot_ridge"]["dev_tail_recall"]
                     and dev_audit["blind_proxy"]["dev_regret"] < dev_audit["onehot_ridge"]["dev_regret"])
    gate = {"selected_arm": gate_arm, "dev_random_regret": random_dev, "arms": dev_audit,
            "v1_rule_trusts_proxy": v1_trusts, "cnn_meta": cnn_meta,
            "onehot_alpha": best_alpha, "onehot_loo_cluster_mse": mean_mse,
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

    # ---- single frozen-test evaluation ----
    test_labels = labels_all[test_mask]
    test_ids = [ids_all[i] for i in np.flatnonzero(test_mask)]
    test_cluster_list = [cluster_arr[i] for i in np.flatnonzero(test_mask)]
    test_perms = [order_for_seed(len(test_labels), s) for s in SEEDS]
    arms = {"random": None, "blind_proxy": candidate_scores["blind_proxy"][test_mask],
            "onehot_ridge": oh_sc[test_mask], "cnn_trainonly": cnn_sc[test_mask],
            "ensemble_fallback": ens_sc[test_mask], "rgs_v2": candidate_scores[gate_arm][test_mask],
            "ceiling_cnn_trainplusdev": ceil_sc[test_mask]}
    arm_regrets = {n: selected_regrets(test_labels, sc, test_ids, test_perms) for n, sc in arms.items()}
    random_regret = float(arm_regrets["random"].mean())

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
        contrasts["rgs_v2_minus_blind_proxy"] = contrast("blind_proxy", "rgs_v2")
        contrasts["ensemble_fallback_minus_onehot_ridge"] = contrast("onehot_ridge", "ensemble_fallback")
        return {"arms": {n: arm_summary(n) for n in arms}, "contrasts": contrasts}

    primary = summarize(boot_cluster)
    secondary = summarize(boot_construct)

    # ---- tie-aware ceiling + budget sweep (descriptive) ----
    tie_ceiling = float(tie_aware_recall_ceiling(test_labels))
    budget = {}
    for cap in (1, 4, 16, 64):
        sel = selected_regrets(test_labels, arms["rgs_v2"], test_ids, test_perms, cap=cap)
        oracle_b = np.empty(len(SEEDS))
        for k, order in enumerate(test_perms):
            oracle_b[k] = test_labels[oracle_index(test_labels, test_ids)] - max(test_labels[i] for i in order[:cap])
        budget[str(cap)] = {"rgs_v2_mean_regret": float(sel.mean()),
                            "rgs_v2_rel_reduction_pct": float(100 * (random_regret - sel.mean()) / random_regret),
                            "oracle_B_mean_regret": float(oracle_b.mean()),
                            "oracle_B_rel_reduction_pct": float(100 * (random_regret - oracle_b.mean()) / random_regret)}

    rgs_primary = primary["contrasts"]["rgs_v2_minus_random"]
    rgs_secondary = secondary["contrasts"]["rgs_v2_minus_random"]
    ceil_primary = primary["contrasts"]["ceiling_cnn_trainplusdev_minus_random"]
    ceil_secondary = secondary["contrasts"]["ceiling_cnn_trainplusdev_minus_random"]
    if rgs_primary["significant"] and rgs_primary["delta"] < 0:
        verdict = "success_repair"
    elif rgs_secondary["significant"] and rgs_secondary["delta"] < 0:
        verdict = "partial_assumption_dependent"
    else:
        verdict = "null_boundary"
    intrinsic_limit = bool(verdict == "null_boundary" and not ceil_primary["significant"] and not ceil_secondary["significant"])

    summary = {"analysis_id": protocol["analysis_id"], "protocol_sha256": digest,
               "surface": "n50_hek293t_r1", "gate": gate, "exchangeability_train_dev": exchangeability,
               "test_constructs": int(test_mask.sum()), "test_clusters": len(cluster_list),
               "tie_aware_recall_ceiling_test": tie_ceiling,
               "primary_cluster_bootstrap": primary, "secondary_construct_bootstrap": secondary,
               "budget_sweep_descriptive": budget,
               "ceiling_probe_meta": ceil_meta,
               "verdict": verdict, "intrinsic_tail_limit_evidence": intrinsic_limit,
               "actual_cuda": True, "negative_results_retained": True}
    dump_json(summary, run_dir / "summary.json")
    scores_out = pd.DataFrame({"id": ids_all, "cluster": cluster_arr, "label": labels_all,
                               "split": np.where(train_mask, "train", np.where(dev_mask, "dev", "test")),
                               **{n: sc for n, sc in candidate_scores.items()},
                               "ceiling_cnn_trainplusdev": ceil_sc})
    scores_out.to_csv(run_dir / "all_scores.tsv.gz", sep="\t", index=False)
    np.savez(run_dir / "test_arm_regrets.npz", **arm_regrets)
    print(json.dumps({"verdict": verdict, "intrinsic_limit": intrinsic_limit,
                      "gate_arm": gate_arm,
                      "rgs_primary": rgs_primary, "rgs_secondary": rgs_secondary,
                      "rgs_rel_pct": primary["arms"]["rgs_v2"]["relative_regret_reduction_pct"],
                      "ceiling_rel_pct": primary["arms"]["ceiling_cnn_trainplusdev"]["relative_regret_reduction_pct"],
                      "ceiling_primary": ceil_primary, "ceiling_secondary": ceil_secondary}, indent=1), flush=True)


if __name__ == "__main__":
    sys.exit(main())