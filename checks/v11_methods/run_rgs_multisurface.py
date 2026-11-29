#!/usr/bin/env python3
"""RGS multi-surface gate validation (methods-paper main experiment).

Applies the pre-registered RGS gate (dev-calibrated tail-reliability + dev-regret comparison
against a dev-trained additive ridge fallback) to each frozen surface with a within-surface
cluster split, and evaluates the four arms once on the frozen test half.

Surfaces: defined_tcell_r1/r2, n50_hek293t_r1, defined_hepg2_r1 (mRNA, frozen CNN scores),
cao_pc3 (frozen 4-mer MLP), gse349290 (frozen 4-mer MLP), ogden (frozen CNN).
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
ROOT = TEAMS / "paper1_rgs_multisurface_v1"
SRC = TEAMS / "paper1_v3_strict_h1_retry1"
EVAL = TEAMS / "data/derived/castillo_fixed_pools_v3_strict_h1_retry1"
SEEDS = list(range(20261129, 20261329))
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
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


def load_mrna(context):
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
    merged = merged.rename(columns={"utr50_x": "sequence"})
    return pd.DataFrame({"id": merged["sequence_id"], "sequence": merged["sequence"],
                         "label": merged["measured_rl"], "proxy": merged["proxy_mean"],
                         "cluster": merged["pool_id"]})


def load_cao():
    frame = pd.read_csv(TEAMS / "paper1_independent_cao_v1/protocol/cao_pc3_eligible.tsv.gz", sep="\t")
    pred = pd.read_csv(TEAMS / "paper1_independent_cao_v1/results/pc3/predictions.tsv", sep="\t")
    merged = frame.merge(pred, on="transcript_id", validate="one_to_one", suffixes=("", "_p"))
    return pd.DataFrame({"id": merged["transcript_id"], "sequence": merged["sequence"],
                         "label": merged["endpoint_te"], "proxy": merged["prediction"],
                         "cluster": merged["gene_symbol"]})


def load_gse():
    frame = pd.read_csv(TEAMS / "paper1_gse349290_quasiprospective_v1/derived/gse349290_5utr_derived.tsv.gz", sep="\t")
    frame["id"] = frame["tile"] + "|" + frame["allele"] + "|" + frame["mr"]
    # frozen proxy scores recomputed here on GPU below; placeholder filled by caller
    return pd.DataFrame({"id": frame["id"], "sequence": frame["construct"],
                         "label": frame["endpoint_mrl"], "proxy": np.nan,
                         "cluster": frame["tile"]})


def load_ogden():
    pool = pd.read_csv(TEAMS / "paper1_independent_ogden_v1/derived/ogden_aav2_liver_tropism_pool.tsv.gz", sep="\t")
    return pd.DataFrame({"id": pool["sequence"], "sequence": pool["sequence"],
                         "label": pool["endpoint_log2_tropism"], "proxy": np.nan,
                         "cluster": pool["component_id"]})


def score_frozen(frame, kind, device):
    import torch
    from torch import nn
    if kind == "kmer":
        features = np.stack([kmer_features(s) for s in frame["sequence"].astype(str)])

        class KmerRegressor(nn.Module):
            def __init__(self):
                super().__init__()
                self.layers = nn.Sequential(nn.Linear(259, 32), nn.ReLU(), nn.Linear(32, 1))

            def forward(self, x):
                return self.layers(x).squeeze(1)

        members = []
        for seed in (101, 202, 303):
            ck = torch.load(TEAMS / f"kmer_proxy_v1_retry1/training/seed_{seed}/best.pt",
                            map_location="cpu", weights_only=False)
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
        return np.stack(members).mean(axis=0)
    aa = "ACDEFGHIKLMNPQRSTVWY"
    aa_to_int = {a: i for i, a in enumerate(aa)}
    tokens = np.asarray([[aa_to_int[a] for a in s] for s in frame["sequence"]], dtype=np.int64)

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
        ck = torch.load(TEAMS / f"paper1_independent_ogden_v1/training/seed_{seed}/best.pt",
                        map_location="cpu", weights_only=False)
        model = SequenceCNN().to(device).eval()
        model.load_state_dict(ck["state_dict"])
        chunks = []
        with torch.inference_mode():
            for start in range(0, len(tokens), 512):
                chunks.append(model(torch.from_numpy(tokens[start:start + 512]).to(device)).detach().cpu().numpy())
        members.append(np.concatenate(chunks) * ck["y_std"] + ck["y_mean"])
        torch.cuda.synchronize(device)
    return np.stack(members).mean(axis=0)


def run_surface(name, frame, seed_split, seed_boot, replicates, device):
    clusters_sorted = sorted(frame["cluster"].unique(),
                             key=lambda c: hashlib.sha256(f"{seed_split}:{c}".encode()).hexdigest())
    n_cl = len(clusters_sorted)
    n_train = int(round(n_cl * 0.5))
    n_dev = int(round(n_cl * 0.25))
    train_clusters = set(clusters_sorted[:n_train])
    dev_clusters = set(clusters_sorted[n_train:n_train + n_dev])
    train_mask = frame["cluster"].isin(train_clusters).to_numpy()
    dev_mask = frame["cluster"].isin(dev_clusters).to_numpy()
    test_mask = ~(train_mask | dev_mask)
    labels_all = frame["label"].to_numpy(dtype=float)
    ids_all = frame["id"].astype(str).tolist()
    clusters_all = frame["cluster"].astype(str).tolist()
    proxy_all = frame["proxy"].to_numpy(dtype=float)

    if name in ("cao_pc3", "gse349290"):
        features = np.stack([kmer_features(s) for s in frame["sequence"].astype(str)])
    else:
        # one-hot position features for mRNA/protein fallback
        maxlen = max(len(s) for s in frame["sequence"])
        alphabet = BASES if name.startswith(("defined", "n50", "cao", "gse")) else {a: i for i, a in enumerate("ACDEFGHIKLMNPQRSTVWY")}
        features = np.zeros((len(frame), len(alphabet) * maxlen), dtype=np.float32)
        for i, s in enumerate(frame["sequence"]):
            for j, ch in enumerate(s):
                if ch in alphabet:
                    features[i, j * len(alphabet) + alphabet[ch]] = 1.0
    train_genes = frame.loc[train_mask, "cluster"].to_numpy()
    select_rank = np.asarray([hashlib.sha256(f"{seed_split + 1}:{c}".encode()).hexdigest() for c in train_genes])
    order = np.argsort(select_rank, kind="stable")
    cut = int(0.8 * len(order))
    best_alpha, best_mse = None, float("inf")
    for alpha in ALPHAS:
        w = ridge_fit(features[train_mask][order[:cut]], labels_all[train_mask][order[:cut]], alpha)
        mse = float(np.mean((features[train_mask][order[cut:]] @ w - labels_all[train_mask][order[cut:]]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    w = ridge_fit(features[train_mask], labels_all[train_mask], best_alpha)
    ridge_all = features @ w

    dev_labels = labels_all[dev_mask]
    dev_ids = [ids_all[i] for i in np.flatnonzero(dev_mask)]
    dev_perms = [order_for_seed(len(dev_labels), s) for s in SEEDS]
    p_recall = tail_recall(dev_labels, proxy_all[dev_mask])
    r_recall = tail_recall(dev_labels, ridge_all[dev_mask])
    p_dev = selected_regrets(dev_labels, proxy_all[dev_mask], dev_ids, dev_perms).mean()
    r_dev = selected_regrets(dev_labels, ridge_all[dev_mask], dev_ids, dev_perms).mean()
    gate_trusts = bool(p_recall > r_recall and p_dev < r_dev)
    p_spear = float(stats.spearmanr(proxy_all[dev_mask], dev_labels).statistic)
    r_spear = float(stats.spearmanr(ridge_all[dev_mask], dev_labels).statistic)
    gate_s_trusts = bool(p_spear > r_spear and p_dev < r_dev)

    test_labels = labels_all[test_mask]
    test_ids = [ids_all[i] for i in np.flatnonzero(test_mask)]
    test_clusters = [clusters_all[i] for i in np.flatnonzero(test_mask)]
    test_perms = [order_for_seed(len(test_labels), s) for s in SEEDS]
    rgs_scores = proxy_all[test_mask] if gate_trusts else ridge_all[test_mask]
    rgs_s_scores = proxy_all[test_mask] if gate_s_trusts else ridge_all[test_mask]
    arms = {"blind_proxy": proxy_all[test_mask], "random": None,
            "ridge": ridge_all[test_mask], "rgs": rgs_scores, "rgs_spearman": rgs_s_scores}
    arm_regrets = {n: selected_regrets(test_labels, sc, test_ids, test_perms) for n, sc in arms.items()}
    cluster_list = sorted(set(test_clusters))
    cluster_rows = [np.asarray([i for i, c in enumerate(test_clusters) if c == cl], dtype=int) for cl in cluster_list]
    rng = np.random.default_rng(seed_boot)
    boot = {n: np.empty(replicates) for n in arms}
    for b in range(replicates):
        sampled = rng.integers(0, len(cluster_list), size=len(cluster_list))
        indices = np.concatenate([cluster_rows[i] for i in sampled])
        b_labels = test_labels[indices]
        b_ids = [f"{test_ids[i]}#{rank}" for rank, i in enumerate(indices)]
        b_perms = [order_for_seed(len(b_labels), s) for s in SEEDS]
        for n, sc_full in arms.items():
            sc = None if sc_full is None else sc_full[indices]
            boot[n][b] = selected_regrets(b_labels, sc, b_ids, b_perms).mean()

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
        p = sign_p(dist, replicates)
        return {"delta": point, "ci95": ci, "p": float(p),
                "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}

    return {
        "surface": name, "test_constructs": int(test_mask.sum()), "test_clusters": len(cluster_list),
        "gate": {"proxy_recall": p_recall, "ridge_recall": r_recall,
                 "proxy_dev_regret": float(p_dev), "ridge_dev_regret": float(r_dev),
                 "gate_trusts": gate_trusts, "ridge_alpha": best_alpha},
        "arms": {n: arm_summary(n) for n in arms},
        "contrasts": {
            "blind_proxy_minus_random": contrast("random", "blind_proxy"),
            "rgs_minus_random": contrast("random", "rgs"),
            "rgs_minus_blind_proxy": contrast("blind_proxy", "rgs"),
            "ridge_minus_random": contrast("random", "ridge"),
        },
        "gate_selected_better_arm": bool(
            (gate_trusts and arm_regrets["blind_proxy"].mean() <= arm_regrets["ridge"].mean())
            or (not gate_trusts and arm_regrets["ridge"].mean() <= arm_regrets["blind_proxy"].mean())),
        "gate_spearman": {"trusts": gate_s_trusts,
                          "selected_better_arm": bool(
                              (gate_s_trusts and arm_regrets["blind_proxy"].mean() <= arm_regrets["ridge"].mean())
                              or (not gate_s_trusts and arm_regrets["ridge"].mean() <= arm_regrets["blind_proxy"].mean())),
                          "disagrees_with_tail": bool(gate_s_trusts != gate_trusts)},
        "rgs_spearman_regret": float(arm_regrets["rgs_spearman"].mean()),
        "tail_minus_spearman_gate_regret": float(arm_regrets["rgs"].mean() - arm_regrets["rgs_spearman"].mean()),
    }


def main():
    protocol_path = ROOT / "protocol/rgs_multisurface_frozen_protocol.json"
    protocol = json.loads(protocol_path.read_text())
    recorded = ROOT / "protocol/rgs_protocol_sha256.txt"
    digest = sha256(protocol_path)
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
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    device = torch.device("cuda:0")

    surfaces = {}
    for ctx in ["defined_tcell_r1", "defined_tcell_r2", "n50_hek293t_r1", "defined_hepg2_r1"]:
        surfaces[ctx] = (load_mrna(ctx), None)
    surfaces["cao_pc3"] = (load_cao(), None)
    gse = load_gse()
    gse["proxy"] = score_frozen(gse, "kmer", device)
    surfaces["gse349290"] = (gse, None)
    og = load_ogden()
    og["proxy"] = score_frozen(og, "cnn", device)
    surfaces["ogden"] = (og, None)

    results = {}
    for i, (name, (frame, _)) in enumerate(surfaces.items()):
        res = run_surface(name, frame, 20261250 + i, 20261260 + i, 5000, device)
        results[name] = res
        print(json.dumps({name: {"gate_trusts": res["gate"]["gate_trusts"],
                                 "selected_better": res["gate_selected_better_arm"],
                                 "blind_rel": round(res["arms"]["blind_proxy"]["relative_regret_reduction_pct"], 2),
                                 "rgs_rel": round(res["arms"]["rgs"]["relative_regret_reduction_pct"], 2),
                                 "rgs_minus_random_sig": res["contrasts"]["rgs_minus_random"]["significant"]}}, indent=1), flush=True)
    n_better = sum(r["gate_selected_better_arm"] for r in results.values())
    n_better_s = sum(r["gate_spearman"]["selected_better_arm"] for r in results.values())
    n_disagree = sum(r["gate_spearman"]["disagrees_with_tail"] for r in results.values())
    summary = {"analysis_id": protocol["analysis_id"], "surfaces": results,
               "gate_selected_better_arm_count": n_better, "n_surfaces": len(results),
               "gate_spearman_better_arm_count": n_better_s, "gate_signal_disagreements": n_disagree,
               "statistical_compute": "CPU only; CUDA for frozen inference",
               "negative_results_retained": True}
    dump_json(summary, run_dir / "summary.json")
    print(json.dumps({"gate_selected_better_arm_count": n_better, "n_surfaces": len(results)}, indent=1))


if __name__ == "__main__":
    sys.exit(main())
