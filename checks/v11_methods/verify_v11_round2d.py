#!/usr/bin/env python3
"""V11 round-2d independent verification: GSE349290, COM, study-level association, RGS-Ogden."""
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
OUT = TEAMS / "paper1_v11_verification"
SEEDS = list(range(20261129, 20261329))
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}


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


def effect(labels, scores, ids, perms):
    key = np.lexsort((np.arange(len(ids)), ids, -labels))
    oracle = labels[key[0]]
    out = np.empty(len(perms))
    for k, perm in enumerate(perms):
        rr = oracle - labels[int(perm[0])]
        prefix = perm[:16]
        best = scores[prefix].max()
        tied = [int(i) for i in prefix if scores[i] == best]
        chosen = min(tied, key=lambda i: (ids[i], i)) if len(tied) > 1 else tied[0]
        out[k] = (oracle - labels[chosen]) - rr
    return float(out.mean())


def main():
    results = {}
    os.environ["CUDA_VISIBLE_DEVICES"] = "0"
    os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
    import torch
    from torch import nn
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cuda.matmul.allow_tf32 = False
    device = torch.device("cuda:0")

    # D1: GSE349290 blind frozen effect on test half (independent split)
    frame = pd.read_csv(TEAMS / "paper1_gse349290_quasiprospective_v1/derived/gse349290_5utr_derived.tsv.gz", sep="\t")
    frame["id"] = frame["tile"] + "|" + frame["allele"] + "|" + frame["mr"]
    tiles = sorted(frame["tile"].unique(), key=lambda t: hashlib.sha256(f"20261240:{t}".encode()).hexdigest())
    half = len(tiles) // 2
    test = frame.loc[~frame["tile"].isin(set(tiles[:half]))].reset_index(drop=True)
    feats = np.stack([kmer_features(s) for s in test["construct"].astype(str)])

    class Kmer(nn.Module):
        def __init__(self):
            super().__init__()
            self.layers = nn.Sequential(nn.Linear(259, 32), nn.ReLU(), nn.Linear(32, 1))

        def forward(self, x):
            return self.layers(x).squeeze(1)

    members = []
    for seed in (101, 202, 303):
        ck = torch.load(TEAMS / f"kmer_proxy_v1_retry1/training/seed_{seed}/best.pt", map_location="cpu", weights_only=False)
        m = Kmer().to(device).eval()
        m.load_state_dict(ck["model_state"])
        chunks = []
        with torch.inference_mode():
            for s in range(0, len(feats), 4096):
                x = torch.from_numpy(feats[s:s + 4096]).to(device)
                chunks.append((m(x) * ck["scaler"]["scale"] + ck["scaler"]["mean"]).cpu().numpy())
        members.append(np.concatenate(chunks))
    scores = np.stack(members).mean(axis=0)
    labels = test["endpoint_mrl"].to_numpy(dtype=float)
    ids = test["id"].astype(str).tolist()
    perms = [np.random.default_rng(s).permutation(len(labels)) for s in SEEDS]
    eff = effect(labels, scores, ids, perms)
    rec = json.loads((TEAMS / "paper1_gse349290_quasiprospective_v1/results/summary.json").read_text())
    recorded = rec["contrasts"]["blind_frozen_minus_random"]["delta"]
    results["D1_gse349290"] = {"recomputed": eff, "recorded": recorded, "match": bool(abs(eff - recorded) < 1e-6)}
    print(f"[gse349290] {eff:.9f} vs {recorded:.9f} match={abs(eff-recorded)<1e-6}", flush=True)

    # D2: COM minus CNN on defined_tcell_r1
    labels_f = pd.read_csv(TEAMS / "data/derived/castillo_fixed_pools_v3_strict_h1_retry1/defined_tcell_r1/evaluator/labels.tsv.gz", sep="\t")
    records = []
    for path in sorted((TEAMS / "paper1_v3_strict_h1_retry1/defined_tcell_r1/cnn_scores").glob("castillo_*.json")):
        payload = json.loads(path.read_text())
        for r in payload["records"]:
            r = dict(r); r["pool_id"] = path.stem; records.append(r)
    sc = pd.DataFrame(records)
    merged = labels_f.merge(sc, on="sequence_id", validate="one_to_one")
    seqs = merged["utr50_x"].astype(str).tolist()
    onehot = np.zeros((len(seqs), 4, 50), dtype=np.float32)
    for i, s in enumerate(seqs):
        for j, b in enumerate(s[:50]):
            onehot[i, BASES[b], j] = 1.0

    class FreshCNN(nn.Module):
        def __init__(self):
            super().__init__()
            self.features = nn.Sequential(nn.Conv1d(4, 32, 5), nn.ReLU(), nn.MaxPool1d(2), nn.Conv1d(32, 64, 5), nn.ReLU())
            self.regressor = nn.Sequential(nn.Flatten(), nn.Linear(64, 32), nn.ReLU(), nn.Linear(32, 1))

        def forward(self, x):
            return self.regressor(self.features(x).mean(dim=2)).squeeze(1)

    com_members = []
    for seed in (11, 23, 37):
        ck = torch.load(TEAMS / f"paper2_baselines_v1/com_training/seed_{seed}/best.pt", map_location="cpu", weights_only=False)
        m = FreshCNN().to(device).eval()
        m.load_state_dict(ck["best_model_state"])
        chunks = []
        with torch.inference_mode():
            for s in range(0, len(onehot), 2048):
                chunks.append(m(torch.from_numpy(onehot[s:s + 2048]).to(device)).cpu().numpy())
        com_members.append(np.concatenate(chunks) * ck["scaler"]["scale"] + ck["scaler"]["mean"])
    com = np.stack(com_members).mean(axis=0)
    cnn = merged["proxy_mean"].to_numpy(dtype=float)
    lab = merged["measured_rl"].to_numpy(dtype=float)
    cid = merged["sequence_id"].astype(str).tolist()
    pools = sorted(merged["pool_id"].unique())
    rows = [np.flatnonzero((merged["pool_id"] == p).to_numpy()) for p in pools]
    perms_p = [[np.random.default_rng(s).permutation(len(r)) for s in SEEDS] for r in rows]
    com_eff = np.mean([effect(lab[r], com[r], [cid[i] for i in r], pp) for r, pp in zip(rows, perms_p)])
    cnn_eff = np.mean([effect(lab[r], cnn[r], [cid[i] for i in r], pp) for r, pp in zip(rows, perms_p)])
    com_rec = json.loads((TEAMS / "paper1_com_fixed_pool_comparison_v1/results/summary.json").read_text())
    recorded = com_rec["contexts"]["defined_tcell_r1"]["com_minus_cnn"]
    results["D2_com_tcell_r1"] = {"recomputed": com_eff - cnn_eff, "recorded": recorded,
                                  "match": bool(abs((com_eff - cnn_eff) - recorded) < 1e-6)}
    print(f"[com tcell r1] {com_eff - cnn_eff:.9f} vs {recorded:.9f}", flush=True)

    # D3: study-level rho
    v3 = json.loads((TEAMS / "paper1_tail_association_v3_extension/results/tail_audit_v3_extension.json").read_text())
    rows3 = v3["rows"]
    proto = json.loads((TEAMS / "paper1_study_level_association_v1/protocol/study_level_association_frozen_protocol.json").read_text())
    by = {r["scenario"]: r for r in rows3}
    tails, globs, outs = [], [], []
    for study, scenarios in proto["aggregation"]["study_map"].items():
        mem = [by[s] for s in scenarios if s in by and by[s]["relative_regret_reduction_pct"] is not None]
        if not mem:
            continue
        tails.append(np.mean([m["tail_recall_decile"] for m in mem]))
        globs.append(np.mean([m["global_spearman"] for m in mem]))
        outs.append(np.mean([m["relative_regret_reduction_pct"] for m in mem]))
    rho_t = float(stats.spearmanr(tails, outs).statistic)
    rec_s = json.loads((TEAMS / "paper1_study_level_association_v1/results/summary.json").read_text())
    results["D3_study_rho"] = {"recomputed": rho_t, "recorded": rec_s["rho_tail"],
                               "match": bool(abs(rho_t - rec_s["rho_tail"]) < 1e-9)}
    print(f"[study rho] {rho_t:.9f} vs {rec_s['rho_tail']:.9f}", flush=True)

    status = all(v["match"] for v in results.values())
    (OUT / "round2d_independent_recomputation.json").write_text(
        json.dumps({"verification": "V11 round-2d", "all_match": bool(status), "results": results}, indent=1) + "\n")
    print(json.dumps({"all_match": status}, indent=1))


if __name__ == "__main__":
    sys.exit(main())
