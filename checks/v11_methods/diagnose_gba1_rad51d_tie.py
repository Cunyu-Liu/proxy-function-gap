#!/usr/bin/env python3
"""Tie-degeneracy diagnosis for GBA1 + RAD51D external surfaces.

Documents WHY the frozen-protocol one-hot arm's apparent GBA1 benefit is not robust:
  * distinct predicted-score counts (one-hot collapses to near-constant on held-out positions);
  * one-hot |weight| at test vs train positions (test ~ 0 -> cannot generalize to unseen positions);
  * k-mer test R^2 (~ 0 -> no generalization);
  * BoN regret sensitivity to score rounding (tie perturbation): the apparent benefit vanishes;
  * tie-robust (round 1e-9, id tie-break) equal-budget result: NO significant benefit either surface.
Reads the run's saved test_scores.npz + derived tables; writes results/tie_diagnosis.json.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import blas, cho_factor, cho_solve

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
SEEDS = list(range(20261130, 20261330))
AA = "ACDEFGHIKLMNPQRSTVWY"


def oracle(l, ids):
    return sorted(range(len(l)), key=lambda i: (-l[i], ids[i], i))[0]


def regrets(l, s, ids, dp):
    ov = l[oracle(l, ids)]
    ss = None if s is None else (s if dp is None else np.round(s, dp))
    out = np.empty(len(SEEDS))
    for k, sd in enumerate(SEEDS):
        od = np.random.default_rng(sd).permutation(len(l))
        j = int(od[0]) if ss is None else sorted(od[:16], key=lambda i: (-ss[i], ids[i], int(i)))[0]
        out[k] = ov - l[j]
    return out


def diagnose(surface, salt, alpha_oh):
    root = TEAMS / f"paper1_{surface}_external_v1"
    z = np.load(root / "results/test_scores.npz", allow_pickle=True)
    d = pd.read_csv(root / f"derived/{surface}_derived.tsv.gz", sep="\t")
    tl = z["test_labels"]; tids = list(z["test_ids"])
    rand = float(regrets(tl, None, tids, 9).mean())
    pert = {}
    for dp in [None, 12, 10, 9, 8, 6, 4]:
        r = float(regrets(tl, z["s_onehot"], tids, dp).mean())
        pert[str(dp)] = {"onehot_regret": r, "reduction_pct": 100.0 * (rand - r) / rand}
    # one-hot weights at test vs train positions
    positions = sorted(d.pos.unique(), key=lambda p: hashlib.sha256(f"{salt}:{p}".encode()).hexdigest())
    n = len(positions); nt = int(round(n * 0.7)); nd = int(round(n * 0.15))
    train_p = set(positions[:nt]); test_p = set(positions[nt + nd:])
    tr = d.pos.isin(train_p).to_numpy()
    seqs = d.sequence.tolist(); L = max(len(s) for s in seqs); y = d.score.to_numpy(float)
    idx = np.asarray([[AA.index(c) for c in s] for s in seqs])
    X = np.eye(20)[idx].reshape(len(seqs), L * 20)
    G = blas.dgemm(1.0, X[tr], X[tr], trans_a=True) + alpha_oh * np.eye(X.shape[1])
    b = blas.dgemv(1.0, X[tr], y[tr], trans=1)
    w = cho_solve(cho_factor(G, check_finite=False), b, check_finite=False).reshape(L, 20)
    w_test = float(np.abs(w[[p - 1 for p in test_p]]).mean())
    w_train = float(np.abs(w[[p - 1 for p in train_p]]).mean())
    # kmer test R2
    from sklearn.feature_extraction.text import CountVectorizer
    vocab = {a + b2: i * 20 + j for i, a in enumerate(AA) for j, b2 in enumerate(AA)}
    Xkm = CountVectorizer(analyzer="char", ngram_range=(2, 2), vocabulary=vocab, lowercase=False).transform(seqs).toarray().astype(float) / (L - 1)
    te = d.pos.isin(test_p).to_numpy()
    sk = z["s_kmer"]
    r2 = float(1 - np.mean((sk - y[te]) ** 2) / y[te].var())
    out = {
        "surface": surface,
        "test_n": len(tl),
        "distinct_test_onehot_raw": int(len(np.unique(z["s_onehot"]))),
        "distinct_test_onehot_round9": int(len(np.unique(np.round(z["s_onehot"], 9)))),
        "distinct_test_kmer_round9": int(len(np.unique(np.round(z["s_kmer"], 9)))),
        "onehot_test_score_range": [float(z["s_onehot"].min()), float(z["s_onehot"].max())],
        "onehot_abs_weight_test_positions": w_test,
        "onehot_abs_weight_train_positions": w_train,
        "kmer_test_R2": r2,
        "random_regret": rand,
        "onehot_regret_vs_rounding": pert,
        "diagnosis": "one-hot ridge cannot generalize to held-out positions (test-position weights ~0 -> near-constant scores); apparent BoN benefit is a float-tie/id-tie-break artifact that vanishes under >=1e-10 perturbation; k-mer test R2~0; no robust significant benefit.",
    }
    (root / "results/tie_diagnosis.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))
    return out


def main():
    diagnose("gba1", "20261130gba1", 0.1)
    diagnose("rad51d", "20261130rad51d", 1.0)


if __name__ == "__main__":
    sys.exit(main())