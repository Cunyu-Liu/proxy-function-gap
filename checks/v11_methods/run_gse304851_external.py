#!/usr/bin/env python3
"""GSE304851 external-BENEFIT surface: protein proxy on a 2026-public DMS, held-out positions.

Position-cluster split train/dev/test; one-hot ridge trained on train (alpha dev-selected);
equal-budget BoN-16 vs RandomN on the frozen test positions; position-cluster bootstrap.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_gse304851_external_benefit_v1"
SEEDS = list(range(20261129, 20261329))
AA = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INT = {a: i for i, a in enumerate(AA)}
ALPHAS = [1.0, 10.0, 100.0, 1000.0]


def onehot(seqs, maxlen):
    x = np.zeros((len(seqs), maxlen * 20), dtype=np.float64)
    for i, s in enumerate(seqs):
        for j, ch in enumerate(s[:maxlen]):
            if ch in AA_TO_INT:
                x[i, j * 20 + AA_TO_INT[ch]] = 1.0
    return x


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
    frame = pd.read_csv(ROOT / "derived/gse304851_derived.tsv.gz", sep="\t")
    maxlen = max(len(s) for s in frame["sequence"])
    positions = sorted(frame["pos"].unique(),
                       key=lambda p: hashlib.sha256(f"20261280:{p}".encode()).hexdigest())
    n = len(positions); n_train = int(round(n * 0.7)); n_dev = int(round(n * 0.15))
    train_p = set(positions[:n_train]); dev_p = set(positions[n_train:n_train + n_dev])
    train_mask = frame["pos"].isin(train_p).to_numpy()
    dev_mask = frame["pos"].isin(dev_p).to_numpy()
    test_mask = ~(train_mask | dev_mask)
    X = onehot(frame["sequence"].tolist(), maxlen)
    y = frame["score"].to_numpy(dtype=float)
    best_alpha, best_mse = None, float("inf")
    for alpha in ALPHAS:
        w = np.linalg.solve(X[train_mask].T @ X[train_mask] + alpha * np.eye(X.shape[1]), X[train_mask].T @ y[train_mask])
        mse = float(np.mean((X[dev_mask] @ w - y[dev_mask]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    w = np.linalg.solve(X[train_mask].T @ X[train_mask] + best_alpha * np.eye(X.shape[1]), X[train_mask].T @ y[train_mask])
    scores = X @ w
    tl = y[test_mask]
    ts = scores[test_mask]
    tids = frame.loc[test_mask, "hgvs"].astype(str).tolist()
    tpos = frame.loc[test_mask, "pos"].tolist()
    perms = [np.random.default_rng(s).permutation(len(tl)) for s in SEEDS]
    proxy_eff = effect(tl, ts, tids, perms)
    rand_eff = effect(tl, None, tids, perms)
    key = np.lexsort((np.arange(len(tids)), tids, -tl))
    oracle = tl[key[0]]
    random_regret = float(np.mean([oracle - tl[int(p[0])] for p in perms]))
    # position-cluster bootstrap of the paired effect
    plist = sorted(set(tpos))
    prows = [np.asarray([i for i, p in enumerate(tpos) if p == pl], dtype=int) for pl in plist]
    per_seed_proxy = np.empty(len(SEEDS)); per_seed_rand = np.empty(len(SEEDS))
    for k, perm in enumerate(perms):
        rr = oracle - tl[int(perm[0])]
        prefix = perm[:16]; best = ts[prefix].max()
        tied = [int(i) for i in prefix if ts[i] == best]
        chosen = min(tied, key=lambda i: (tids[i], i)) if len(tied) > 1 else tied[0]
        per_seed_proxy[k] = (oracle - tl[chosen]) - rr
        per_seed_rand[k] = 0.0
    rng = np.random.default_rng(20261281)
    reps = np.empty(5000)
    for b in range(5000):
        sampled = rng.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in sampled])
        # recompute per-seed effect on resampled positions
        bl = tl[idx]; bs = ts[idx]; bids = [f"{tids[i]}#{r}" for r, i in enumerate(idx)]
        bperms = [np.random.default_rng(s).permutation(len(bl)) for s in SEEDS]
        reps[b] = effect(bl, bs, bids, bperms)
    ci = [float(v) for v in np.percentile(reps, [2.5, 97.5])]
    p = min(1.0, 2 * min(((reps >= 0).sum() + 1) / 5001, ((reps <= 0).sum() + 1) / 5001))
    summary = {"analysis_id": "paper1_gse304851_external_benefit_v1",
               "source": "GSE304851 (2026-08-31), GCK Y2H DMS",
               "variants": len(frame), "test_variants": int(test_mask.sum()), "test_positions": len(plist),
               "alpha": best_alpha, "proxy_minus_random": proxy_eff,
               "random_regret_mean": random_regret,
               "relative_regret_reduction_pct": 100.0 * (-proxy_eff) / random_regret,
               "ci95": ci, "p_two_sided_sign": float(p),
               "significant_benefit": bool(ci[1] < 0 and p < 0.05),
               "note": "external 2026-public surface; protein proxy trained on train positions; held-out test positions"}
    (ROOT / "results/summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    sys.exit(main())
