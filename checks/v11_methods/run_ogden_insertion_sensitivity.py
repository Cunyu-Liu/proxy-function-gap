#!/usr/bin/env python3
"""Ogden insertion-variant pool sensitivity (pre-registered supplement).

The primary P1b pool excluded insertion/length-invalid variants. This sensitivity trains a
position-additive ridge on padded-to-36 one-hot features over ALL finite-endpoint variants
(canonical + insertion), with the same Hamming-component isolation split logic applied to
the padded sequences, and evaluates BoN-16 vs RandomN on the insertion-only test variants.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
OGDEN = TEAMS / "paper1_independent_ogden_v1"
ROOT = TEAMS / "paper1_ogden_insertion_sensitivity_v1"
SEEDS = list(range(20261129, 20261329))
AA = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INT = {a: i for i, a in enumerate(AA)}
MAXLEN = 36
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]


def load_all():
    import gzip
    with gzip.open(OGDEN / "raw/GSE139657_LiverTropism.csv.gz", "rt") as h:
        frame = pd.read_csv(h)
    frame["endpoint"] = pd.to_numeric(frame["log2_mean_sel_m1m2"], errors="coerce")
    frame = frame.loc[np.isfinite(frame["endpoint"])].copy()
    frame["aa_upper"] = frame["aa_seq"].str.upper()
    frame = frame.loc[frame["aa_upper"].map(lambda s: set(s) <= set(AA))].copy()
    agg = frame.groupby("aa_upper", as_index=False).agg(endpoint=("endpoint", "mean"))
    return agg


def padded(seq):
    v = np.zeros(MAXLEN * 20, dtype=np.float64)
    for j, ch in enumerate(seq[:MAXLEN]):
        v[j * 20 + AA_TO_INT[ch]] = 1.0
    return v


def components(seqs):
    n = len(seqs)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    keymap = {}
    for i, s in enumerate(seqs):
        for p in range(len(s)):
            keymap.setdefault(s[:p] + "*" + s[p + 1:], []).append(i)
    for idxs in keymap.values():
        for j in idxs[1:]:
            union(idxs[0], j)
    groups = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(i)
    return list(groups.values())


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
    agg = load_all()
    seqs = agg["aa_upper"].tolist()
    comps = components(seqs)
    ordered = sorted(comps, key=lambda idxs: hashlib.sha256(
        ("20261270:" + min(seqs[i] for i in idxs)).encode()).hexdigest())
    n = len(seqs)
    n_train = int(round(n * 0.7)); n_dev = int(round(n * 0.15))
    train_idx, dev_idx, test_idx = [], [], []
    for idxs in ordered:
        if len(train_idx) < n_train:
            train_idx.extend(idxs)
        elif len(dev_idx) < n_dev:
            dev_idx.extend(idxs)
        else:
            test_idx.extend(idxs)
    X = np.stack([padded(s) for s in seqs])
    y = agg["endpoint"].to_numpy(dtype=float)
    best_alpha, best_mse = None, float("inf")
    for alpha in ALPHAS:
        w = np.linalg.solve(X[train_idx].T @ X[train_idx] + alpha * np.eye(X.shape[1]), X[train_idx].T @ y[train_idx])
        mse = float(np.mean((X[dev_idx] @ w - y[dev_idx]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    w = np.linalg.solve(X[train_idx].T @ X[train_idx] + best_alpha * np.eye(X.shape[1]), X[train_idx].T @ y[train_idx])
    scores = X @ w
    ins_test = [i for i in test_idx if len(seqs[i]) != 28]
    lab = y[test_idx]
    sc = scores[test_idx]
    ids = [seqs[i] for i in test_idx]
    perms = [np.random.default_rng(s).permutation(len(lab)) for s in SEEDS]
    ridge_eff = effect(lab, sc, ids, perms)
    key = np.lexsort((np.arange(len(ids)), ids, -lab))
    oracle = lab[key[0]]
    random_regret = float(np.mean([oracle - lab[int(p[0])] for p in perms]))
    summary = {"analysis_id": "paper1_ogden_insertion_sensitivity_v1",
               "all_variants": n, "test_variants": len(test_idx), "insertion_test_variants": len(ins_test),
               "alpha": best_alpha, "ridge_minus_random": ridge_eff,
               "random_regret_mean": random_regret,
               "relative_regret_reduction_pct": 100.0 * (-ridge_eff) / random_regret if random_regret > 0 else None,
               "note": "insertion-only test sensitivity; padded one-hot ridge; supplement"}
    (ROOT / "results/summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    sys.exit(main())
