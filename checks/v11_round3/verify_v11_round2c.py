#!/usr/bin/env python3
"""V11 round-2c independent verification for the architecture-upgrade experiments.

Recomputes the primary estimands from the saved training checkpoints with an independent
implementation (no imports of the analysis script):
  X1  Cao PC3: transformer_mse and transformer_edl test-split effects versus random,
      recomputed from the saved checkpoints and an independently rebuilt gene split.
  X2  Ogden: transformer_mse and transformer_edl cap16 effects versus random, recomputed
      from the saved checkpoints on the frozen test split.
  X3  Protocol hash and amendment record for paper1_architecture_upgrade_v1.
"""
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ARCH = TEAMS / "paper1_architecture_upgrade_v1"
CAO = TEAMS / "paper1_independent_cao_v1"
OGDEN = TEAMS / "paper1_independent_ogden_v1"
OUT = TEAMS / "paper1_v11_verification"
SEEDS = list(range(20261129, 20261329))
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
MAX_LEN = 256


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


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


def build_cao_split():
    eligible = pd.read_csv(CAO / "protocol/cao_pc3_eligible.tsv.gz", sep="\t")
    genes_sorted = sorted(eligible["gene_symbol"].unique(),
                          key=lambda g: hashlib.sha256(f"20261210:{g}".encode()).hexdigest())
    n_total = len(eligible)
    train_target = int(round(n_total * 0.70))
    dev_target = int(round(n_total * 0.15))
    counts = {"train": 0, "dev": 0, "test": 0}
    split_map = {}
    gene_rows = eligible.groupby("gene_symbol").size().to_dict()
    for gene in genes_sorted:
        size = gene_rows[gene]
        if counts["train"] < train_target:
            split_map[gene] = "train"; counts["train"] += size
        elif counts["dev"] < dev_target:
            split_map[gene] = "dev"; counts["dev"] += size
        else:
            split_map[gene] = "test"; counts["test"] += size
    eligible["split"] = eligible["gene_symbol"].map(split_map)
    return eligible


def load_tokens_cao(frame):
    tokens = np.zeros((len(frame), MAX_LEN), dtype=np.int64)
    mask = np.zeros((len(frame), MAX_LEN), dtype=bool)
    for i, seq in enumerate(frame["sequence"].astype(str)):
        encoded = [BASES[b] for b in seq[:MAX_LEN]]
        tokens[i, :len(encoded)] = encoded
        mask[i, :len(encoded)] = True
    return tokens, mask


def main():
    results = {}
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

    class Block(nn.Module):
        def __init__(self):
            super().__init__()
            self.layer = nn.TransformerEncoderLayer(d_model=128, nhead=4, dim_feedforward=256,
                                                    dropout=0.1, activation="gelu",
                                                    batch_first=True, norm_first=True)
            self.norm = nn.LayerNorm(128)

        def forward(self, x, key_padding_mask):
            return self.norm(self.layer(x, src_key_padding_mask=key_padding_mask))

    class Model(nn.Module):
        def __init__(self, vocab, max_len, head):
            super().__init__()
            self.embedding = nn.Embedding(vocab + 1, 128, padding_idx=vocab)
            self.position = nn.Embedding(max_len, 128)
            self.blocks = nn.ModuleList([Block() for _ in range(2)])
            self.head_kind = head
            self.out = nn.Linear(128, 4 if head == "edl" else 1)

        def forward(self, tokens, mask):
            positions = torch.arange(tokens.shape[1], device=tokens.device).unsqueeze(0).expand(tokens.shape[0], -1)
            x = self.embedding(tokens) + self.position(positions)
            key_padding = ~mask
            for block in self.blocks:
                x = block(x, key_padding)
            valid = mask.unsqueeze(-1).float()
            pooled = (x * valid).sum(1) / valid.sum(1).clamp(min=1.0)
            return self.out(pooled)

    def score(frame, tokens, mask, surface, head):
        vocab, max_len = (4, MAX_LEN) if surface == "cao_pc3" else (20, tokens.shape[1])
        members = []
        for seed in (11, 23, 37):
            checkpoint = torch.load(ARCH / f"results/{surface}/{head}/seed_{seed}/best.pt",
                                    map_location="cpu", weights_only=False)
            model = Model(vocab, max_len, head).to(device).eval()
            model.load_state_dict(checkpoint["state_dict"])
            if any(not p.is_cuda for p in model.parameters()):
                raise RuntimeError("CPU model fallback")
            chunks = []
            with torch.inference_mode():
                for start in range(0, len(tokens), 512):
                    chunk = model(torch.from_numpy(tokens[start:start + 512]).to(device),
                                  torch.from_numpy(mask[start:start + 512]).to(device))
                    chunks.append(chunk.detach().cpu().numpy())
            out = np.concatenate(chunks)
            members.append(out[:, 0] * checkpoint["y_std"] + checkpoint["y_mean"])
            torch.cuda.synchronize(device)
        return np.stack(members).mean(axis=0)

    # X1: Cao
    frame = build_cao_split()
    tokens, mask = load_tokens_cao(frame)
    labels_all = frame["endpoint_te"].to_numpy(dtype=float)
    test_mask = (frame["split"] == "test").to_numpy()
    test_labels = labels_all[test_mask]
    test_ids = frame.loc[test_mask, "transcript_id"].astype(str).tolist()
    test_tokens = tokens[test_mask]
    test_mask_arr = mask[test_mask]
    perms = [np.random.default_rng(s).permutation(len(test_labels)) for s in SEEDS]
    summary = json.loads((ARCH / "results/cao_pc3/summary.json").read_text())
    if len(test_labels) != summary["test_constructs"]:
        raise RuntimeError("Cao split size mismatch")
    for head in ("mse", "edl"):
        scores = score(frame, test_tokens, test_mask_arr, "cao_pc3", head)
        effect = recompute_effect(test_labels, scores, test_ids, perms)
        random_regret = float(np.mean([
            test_labels[sorted(range(len(test_labels)), key=lambda i: (-test_labels[i], test_ids[i], i))[0]]
            - test_labels[int(p[0])] for p in perms]))
        recorded = summary["arms"][f"transformer_{head}"]["mean_regret"]
        implied = random_regret + effect
        results[f"X1_cao_{head}"] = {"recomputed_effect": effect, "implied_regret": implied,
                                     "recorded_regret": recorded,
                                     "match": bool(abs(implied - recorded) < 1e-6)}
        print(f"[cao {head}] effect {effect:.12f} implied {implied:.6f} recorded {recorded:.6f} "
              f"match={abs(implied - recorded) < 1e-6}", flush=True)

    # X2: Ogden
    pool = pd.read_csv(OGDEN / "derived/ogden_aav2_liver_tropism_pool.tsv.gz", sep="\t")
    aa = "ACDEFGHIKLMNPQRSTVWY"
    aa_to_int = {a: i for i, a in enumerate(aa)}
    ogden_tokens = np.asarray([[aa_to_int[a] for a in s] for s in pool["sequence"]], dtype=np.int64)
    ogden_mask = np.ones(ogden_tokens.shape, dtype=bool)
    ogden_labels = pool["endpoint_log2_tropism"].to_numpy(dtype=float)
    ogden_test_mask = (pool["split"] == "test").to_numpy()
    ogden_test_labels = ogden_labels[ogden_test_mask]
    ogden_test_ids = pool.loc[ogden_test_mask, "sequence"].astype(str).tolist()
    ogden_test_tokens = ogden_tokens[ogden_test_mask]
    ogden_test_mask_arr = ogden_mask[ogden_test_mask]
    ogden_perms = [np.random.default_rng(s).permutation(len(ogden_test_labels)) for s in SEEDS]
    ogden_summary = json.loads((ARCH / "results/ogden/summary.json").read_text())
    if len(ogden_test_labels) != ogden_summary["test_constructs"]:
        raise RuntimeError("Ogden split size mismatch")
    for head in ("mse", "edl"):
        scores = score(pool, ogden_test_tokens, ogden_test_mask_arr, "ogden", head)
        effect = recompute_effect(ogden_test_labels, scores, ogden_test_ids, ogden_perms)
        random_regret = float(np.mean([
            ogden_test_labels[sorted(range(len(ogden_test_labels)),
                                    key=lambda i: (-ogden_test_labels[i], ogden_test_ids[i], i))[0]]
            - ogden_test_labels[int(p[0])] for p in ogden_perms]))
        recorded = ogden_summary["arms"][f"transformer_{head}"]["mean_regret"]
        implied = random_regret + effect
        results[f"X2_ogden_{head}"] = {"recomputed_effect": effect, "implied_regret": implied,
                                       "recorded_regret": recorded,
                                       "match": bool(abs(implied - recorded) < 1e-6)}
        print(f"[ogden {head}] effect {effect:.12f} implied {implied:.6f} recorded {recorded:.6f} "
              f"match={abs(implied - recorded) < 1e-6}", flush=True)

    # X3: protocol hash
    protocol_path = ARCH / "protocol/architecture_upgrade_frozen_protocol.json"
    recorded_path = ARCH / "protocol/arch_protocol_sha256.txt"
    digest = sha256(protocol_path)
    recorded = recorded_path.read_text().strip() if recorded_path.exists() else None
    results["X3_protocol"] = {"sha256": digest, "recorded": recorded, "match": bool(recorded == digest)}
    print(f"[protocol] match={recorded == digest}", flush=True)

    status = all(v["match"] for v in results.values())
    report = {"verification": "V11 round-2c independent recomputation (architecture upgrade)",
              "all_match": bool(status), "results": results}
    (OUT / "round2c_independent_recomputation.json").write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps({"all_match": status}, indent=1))


if __name__ == "__main__":
    sys.exit(main())
