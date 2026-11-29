#!/usr/bin/env python3
"""Pure one-hot ridge baseline on the four frozen mRNA contexts (pre-registered supplement).

Trained on the identical Sample gate0 train data as the CNN proxies; alpha selected on the
Sample dev split; evaluated under the identical equal-budget protocol. Closes the disclosed
"pure one-hot ridge for T-cell" baseline gap. Not a re-claim of any frozen test.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_onehot_ridge_baseline_v1"
LEARNER = TEAMS / "data/derived/gate0_fresh_proxy_v1/build_a/learner"
SRC = TEAMS / "paper1_v3_strict_h1_retry1"
EVAL = TEAMS / "data/derived/castillo_fixed_pools_v3_strict_h1_retry1"
CONTEXTS = ["defined_tcell_r1", "defined_tcell_r2", "n50_hek293t_r1", "defined_hepg2_r1"]
SEEDS = list(range(20261129, 20261329))
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]


def onehot(seqs):
    arr = np.zeros((len(seqs), 200), dtype=np.float64)
    for i, s in enumerate(seqs):
        for j, b in enumerate(s[:50]):
            arr[i, j * 4 + BASES[b]] = 1.0
    return arr


def ridge_fit(x, y, alpha):
    return np.linalg.solve(x.T @ x + alpha * np.eye(x.shape[1]), x.T @ y)


def effect(labels, scores, ids, perms):
    key = np.lexsort((np.arange(len(ids)), ids, -labels))
    oracle = labels[key[0]]
    out = np.empty(len(perms))
    for k, perm in enumerate(perms):
        rr = oracle - labels[int(perm[0])]
        if scores is None:
            out[k] = 0.0
            continue
        prefix = perm[:16]
        best = scores[prefix].max()
        tied = [int(i) for i in prefix if scores[i] == best]
        chosen = min(tied, key=lambda i: (ids[i], i)) if len(tied) > 1 else tied[0]
        out[k] = (oracle - labels[chosen]) - rr
    return float(out.mean())


def main():
    ROOT.mkdir(parents=True, exist_ok=True)
    (ROOT / "results").mkdir(exist_ok=True)
    train = pd.read_csv(LEARNER / "train.tsv.gz", sep="\t")
    dev = pd.read_csv(LEARNER / "dev.tsv.gz", sep="\t")
    xt = onehot(train["utr50"].astype(str).tolist())
    yt = train["measured_rl"].to_numpy(dtype=float)
    xd = onehot(dev["utr50"].astype(str).tolist())
    yd = dev["measured_rl"].to_numpy(dtype=float)
    best_alpha, best_mse = None, float("inf")
    for alpha in ALPHAS:
        w = ridge_fit(xt, yt, alpha)
        mse = float(np.mean((xd @ w - yd) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    w = ridge_fit(xt, yt, best_alpha)
    print(f"ridge alpha={best_alpha} dev_mse={best_mse:.4f}", flush=True)

    results = {}
    for ctx in CONTEXTS:
        labels_f = pd.read_csv(EVAL / ctx / "evaluator/labels.tsv.gz", sep="\t")
        records = []
        for path in sorted((SRC / ctx / "cnn_scores").glob("castillo_*.json")):
            payload = json.loads(path.read_text())
            for r in payload["records"]:
                r = dict(r); r["pool_id"] = path.stem; records.append(r)
        sc = pd.DataFrame(records)
        merged = labels_f.merge(sc, on="sequence_id", validate="one_to_one")
        seqs = merged["utr50_x"].astype(str).tolist()
        ridge_scores = onehot(seqs) @ w
        cnn = merged["proxy_mean"].to_numpy(dtype=float)
        lab = merged["measured_rl"].to_numpy(dtype=float)
        cid = merged["sequence_id"].astype(str).tolist()
        pools = sorted(merged["pool_id"].unique())
        rows = [np.flatnonzero((merged["pool_id"] == p).to_numpy()) for p in pools]
        perms_p = [[np.random.default_rng(s).permutation(len(r)) for s in SEEDS] for r in rows]
        ridge_eff = np.mean([effect(lab[r], ridge_scores[r], [cid[i] for i in r], pp) for r, pp in zip(rows, perms_p)])
        cnn_eff = np.mean([effect(lab[r], cnn[r], [cid[i] for i in r], pp) for r, pp in zip(rows, perms_p)])
        rand_eff = np.mean([effect(lab[r], None, [cid[i] for i in r], pp) for r, pp in zip(rows, perms_p)])
        results[ctx] = {"ridge_minus_random": float(ridge_eff), "cnn_minus_random": float(cnn_eff),
                        "ridge_minus_cnn": float(ridge_eff - cnn_eff)}
        print(ctx, results[ctx], flush=True)
    summary = {"analysis_id": "paper1_onehot_ridge_baseline_v1", "alpha": best_alpha,
               "dev_mse": best_mse, "contexts": results,
               "note": "pure one-hot ridge trained on identical Sample train data; supplement, not a re-claim"}
    (ROOT / "results/summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    sys.exit(main())
