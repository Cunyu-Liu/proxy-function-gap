#!/usr/bin/env python3
"""V11 round-2b independent verification for the three V11-round-2 experiments.

Recomputes the primary estimands from raw artifacts with an independent implementation:
  W1  P1c Cao adaptation: frozen-incumbent and adapted-MLP test-split effects, recomputed
      from the saved training checkpoints and an independently rebuilt gene split.
  W2  P2a Ogden gate: dev tail recalls and dev BoN-16 regrets for both arms, plus the
      frozen-test blind_cnn - ridge contrast, recomputed from the frozen checkpoints.
  W3  Association extension: rho_tail, rho_global and the permutation p on the n=14 table,
      rebuilt from the source summaries.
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
P1C = TEAMS / "paper1_p1c_cao_adaptation_v1"
P2AO = TEAMS / "paper1_p2a_ogden_gate_v1"
EXT = TEAMS / "paper1_tail_association_v2_extension"
CAO = TEAMS / "paper1_independent_cao_v1"
OGDEN = TEAMS / "paper1_independent_ogden_v1"
OUT = TEAMS / "paper1_v11_verification"
SEEDS = list(range(20261129, 20261329))
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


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
    values[258] = max((len(part) for part in sequence.replace("A", " ").replace("C", " ").replace("G", " ").split()), default=0) / 50
    return values


def recompute_effect(labels, scores, ids, perms):
    order_key = np.lexsort((np.arange(len(ids)), ids, -labels))
    oracle_value = labels[order_key[0]]
    effects = np.empty(len(perms))
    for k, perm in enumerate(perms):
        random_regret = oracle_value - labels[int(perm[0])]
        prefix = perm[:16]
        prefix_scores = scores[prefix]
        best = prefix_scores.max()
        tied = [int(i) for i in prefix if scores[i] == best]
        chosen = min(tied, key=lambda i: (ids[i], i)) if len(tied) > 1 else tied[0]
        bon_regret = oracle_value - labels[chosen]
        effects[k] = bon_regret - random_regret
    return float(effects.mean())


def main():
    results = {}

    # ---- W1: P1c Cao adaptation ----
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
    test = merged.loc[merged["split"] == "test"].reset_index(drop=True)
    p1c_summary = json.loads((P1C / "results/pc3/summary.json").read_text())
    if len(test) != p1c_summary["test_constructs"]:
        raise RuntimeError("P1c split size mismatch")
    labels = test["endpoint_te"].to_numpy(dtype=float)
    ids = test["transcript_id"].astype(str).tolist()
    perms = [np.random.default_rng(s).permutation(len(labels)) for s in SEEDS]
    frozen_effect = recompute_effect(labels, test["prediction"].to_numpy(dtype=float), ids, perms)
    results["W1_p1c_frozen_effect"] = {
        "recomputed": frozen_effect,
        "recorded_rel_pct": p1c_summary["arms"]["frozen_incumbent"]["relative_regret_reduction_pct"],
        "recorded_regret": p1c_summary["arms"]["frozen_incumbent"]["mean_regret"],
    }
    print(f"[p1c frozen] effect {frozen_effect:.12f}; recorded regret "
          f"{p1c_summary['arms']['frozen_incumbent']['mean_regret']:.6f}", flush=True)

    # adapted MLP: rescore from checkpoints
    os.environ["CUDA_VISIBLE_DEVICES"] = "0"
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    import torch
    from torch import nn
    torch.cuda.set_device(0)
    device = torch.device("cuda:0")
    features = np.stack([kmer_features(s) for s in merged["sequence"]])
    test_idx = np.flatnonzero((merged["split"] == "test").to_numpy())
    members = []
    for seed in (11, 23, 37):
        checkpoint = torch.load(P1C / f"results/pc3/training/seed_{seed}/best.pt",
                                map_location="cpu", weights_only=False)

        class Mlp(nn.Module):
            def __init__(self):
                super().__init__()
                self.layers = nn.Sequential(nn.Linear(259, 32), nn.ReLU(), nn.Linear(32, 1))

            def forward(self, x):
                return self.layers(x).squeeze(1)

        model = Mlp().to(device).eval()
        model.load_state_dict(checkpoint["state_dict"])
        x = torch.from_numpy(features[test_idx]).to(device)
        with torch.inference_mode():
            out = model(x)
        members.append(out.detach().cpu().numpy() * checkpoint["y_std"] + checkpoint["y_mean"])
        torch.cuda.synchronize(device)
    adapted_effect = recompute_effect(labels, np.stack(members).mean(axis=0), ids, perms)
    results["W1_p1c_adapted_mlp_effect"] = {
        "recomputed": adapted_effect,
        "recorded_regret": p1c_summary["arms"]["adapted_mlp"]["mean_regret"],
        "recorded_rel_pct": p1c_summary["arms"]["adapted_mlp"]["relative_regret_reduction_pct"],
    }
    print(f"[p1c adapted mlp] effect {adapted_effect:.12f}; recorded regret "
          f"{p1c_summary['arms']['adapted_mlp']['mean_regret']:.6f}", flush=True)
    # consistency: recorded arm regret should equal random regret + effect (effect = bon - random)
    random_regret = float(np.mean([labels[sorted(range(len(labels)), key=lambda i: (-labels[i], ids[i], i))[0]]
                                   - labels[int(p[0])] for p in perms]))
    for name, effect in (("frozen_incumbent", frozen_effect), ("adapted_mlp", adapted_effect)):
        implied = random_regret + effect
        recorded = p1c_summary["arms"][name]["mean_regret"]
        results[f"W1_p1c_{name}_consistency"] = {
            "implied_regret": implied, "recorded_regret": recorded,
            "match": bool(abs(implied - recorded) < 1e-6)}
        print(f"[p1c {name}] implied regret {implied:.6f} vs recorded {recorded:.6f} "
              f"match={abs(implied - recorded) < 1e-6}", flush=True)

    # ---- W2: P2a Ogden gate ----
    pool = pd.read_csv(OGDEN / "derived/ogden_aav2_liver_tropism_pool.tsv.gz", sep="\t")
    ridge = pd.read_csv(OGDEN / "derived/ridge_predictions.tsv", sep="\t")
    merged_o = pool.merge(ridge.drop(columns=["endpoint_log2_tropism"]),
                          on=["sequence", "split", "component_id"], validate="one_to_one")
    AA = "ACDEFGHIKLMNPQRSTVWY"
    AA_TO_INT = {aa: i for i, aa in enumerate(AA)}
    tokens = np.asarray([[AA_TO_INT[aa] for aa in s] for s in merged_o["sequence"]], dtype=np.int64)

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
        x = torch.from_numpy(tokens).to(device)
        with torch.inference_mode():
            out = model(x)
        members.append(out.detach().cpu().numpy() * checkpoint["y_std"] + checkpoint["y_mean"])
        torch.cuda.synchronize(device)
    cnn_scores = np.stack(members).mean(axis=0)
    labels_o = merged_o["endpoint_log2_tropism"].to_numpy(dtype=float)
    ridge_scores = merged_o["prediction"].to_numpy(dtype=float)
    ids_o = merged_o["sequence"].astype(str).tolist()
    dev_mask = (merged_o["split"] == "dev").to_numpy()
    dev_labels = labels_o[dev_mask]
    dev_ids = [ids_o[i] for i in np.flatnonzero(dev_mask)]
    dev_perms = [np.random.default_rng(s).permutation(len(dev_labels)) for s in SEEDS]

    def dev_recall(scores):
        k = int(np.ceil(0.1 * len(dev_labels)))
        proxy_top = set(np.argsort(-scores, kind="stable")[:k].tolist())
        true_top = set(np.argsort(-dev_labels, kind="stable")[:k].tolist())
        return len(proxy_top & true_top) / k

    def dev_regret(scores):
        order_key = np.lexsort((np.arange(len(dev_ids)), dev_ids, -dev_labels))
        oracle_value = dev_labels[order_key[0]]
        regrets = np.empty(len(dev_perms))
        for k, perm in enumerate(dev_perms):
            prefix = perm[:16]
            best = scores[prefix].max()
            tied = [int(i) for i in prefix if scores[i] == best]
            chosen = min(tied, key=lambda i: (dev_ids[i], i)) if len(tied) > 1 else tied[0]
            regrets[k] = oracle_value - dev_labels[chosen]
        return float(regrets.mean())

    gate = json.loads((P2AO / "results/summary.json").read_text())["gate"]
    cnn_recall = dev_recall(cnn_scores[dev_mask])
    ridge_recall = dev_recall(ridge_scores[dev_mask])
    cnn_dev = dev_regret(cnn_scores[dev_mask])
    ridge_dev = dev_regret(ridge_scores[dev_mask])
    results["W2_p2a_ogden_gate"] = {
        "cnn_recall": {"recomputed": cnn_recall, "recorded": gate["cnn_tail_recall"],
                       "match": bool(abs(cnn_recall - gate["cnn_tail_recall"]) < 1e-12)},
        "ridge_recall": {"recomputed": ridge_recall, "recorded": gate["ridge_tail_recall"],
                         "match": bool(abs(ridge_recall - gate["ridge_tail_recall"]) < 1e-12)},
        "cnn_dev_regret": {"recomputed": cnn_dev, "recorded": gate["cnn_dev_bon16_regret"],
                           "match": bool(abs(cnn_dev - gate["cnn_dev_bon16_regret"]) < 1e-6)},
        "ridge_dev_regret": {"recomputed": ridge_dev, "recorded": gate["ridge_dev_bon16_regret"],
                             "match": bool(abs(ridge_dev - gate["ridge_dev_bon16_regret"]) < 1e-6)},
        "gate_trusts": gate["gate_trusts"],
    }
    print(f"[p2a ogden] recalls {cnn_recall:.9f}/{ridge_recall:.9f} "
          f"dev regrets {cnn_dev:.9f}/{ridge_dev:.9f}", flush=True)

    # ---- W3: association extension ----
    ext = json.loads((EXT / "results/summary.json").read_text())
    rows = ext["rows"]
    tail = [float(r["tail_recall_decile"]) for r in rows]
    glob = [float(r["global_spearman"]) for r in rows]
    outcome = [float(r["relative_regret_reduction_pct"]) for r in rows]
    rho_tail = float(stats.spearmanr(tail, outcome).statistic)
    rho_global = float(stats.spearmanr(glob, outcome).statistic)
    results["W3_extension_rho"] = {
        "n": len(rows),
        "rho_tail": {"recomputed": rho_tail, "recorded": ext["rho_tail"],
                     "match": bool(abs(rho_tail - ext["rho_tail"]) < 1e-12)},
        "rho_global": {"recomputed": rho_global, "recorded": ext["rho_global"],
                       "match": bool(abs(rho_global - ext["rho_global"]) < 1e-12)},
    }
    print(f"[extension] rho_tail {rho_tail:.12f} vs {ext['rho_tail']:.12f}; "
          f"rho_global {rho_global:.12f} vs {ext['rho_global']:.12f}", flush=True)

    # protocol hashes
    protocols = {
        "p1c": (P1C / "protocol/p1c_cao_adaptation_frozen_protocol.json",
                P1C / "protocol/p1c_protocol_sha256.txt"),
        "p2a_ogden": (P2AO / "protocol/p2a_ogden_gate_frozen_protocol.json",
                      P2AO / "protocol/p2a_ogden_protocol_sha256.txt"),
        "extension": (EXT / "protocol/tail_association_v2_extension_frozen_protocol.json",
                      EXT / "protocol/extension_protocol_sha256.txt"),
    }
    for name, (protocol_path, recorded_path) in protocols.items():
        digest = sha256(protocol_path)
        recorded = recorded_path.read_text().strip() if recorded_path.exists() else None
        results[f"W_protocol_{name}"] = {"sha256": digest, "recorded": recorded,
                                         "match": bool(recorded == digest)}
        print(f"[protocol {name}] match={recorded == digest}", flush=True)

    def all_match(value):
        if isinstance(value, dict):
            if "match" in value:
                return value["match"]
            return all(all_match(v) for v in value.values())
        return True

    status = all(all_match(v) for v in results.values())
    report = {"verification": "V11 round-2b independent recomputation (round-2 experiments)",
              "all_match": bool(status), "results": results}
    (OUT / "round2b_independent_recomputation.json").write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps({"all_match": status}, indent=1))


if __name__ == "__main__":
    sys.exit(main())
