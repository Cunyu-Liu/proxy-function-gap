#!/usr/bin/env python3
"""Round-3 independent verification (local macOS) of GBA1 + RAD51D surfaces (honest-null target).

Third implementation path: independent split + features (np.eye one-hot, sklearn CountVectorizer
k-mer) + bootstrap, heavy BLAS via scipy bundled OpenBLAS (local Apple Accelerate numpy matmul
corrupts the large one-hot ridge). Verifies the implementation-independent facts:
  (1) scores reproduce the run's saved npz to < 1e-6;
  (2) degeneracy (distinct test score counts) reproduces;
  (3) tie-robust evaluation (round 1e-9, id tie-break) yields NO significant benefit either surface.

Usage: python verify_gba1_rad51d_round3.py <base_dir>
  <base_dir>/<surface>_derived.tsv.gz, <surface>_summary.json, <surface>_test_scores.npz
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import blas, cho_factor, cho_solve
from sklearn.feature_extraction.text import CountVectorizer

SEEDS = list(range(20261130, 20261330))
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
AA = "ACDEFGHIKLMNPQRSTVWY"
DP = 9


def features(seqs):
    L = max(len(s) for s in seqs)
    idx = np.asarray([[AA.index(c) for c in s] for s in seqs])
    oh = np.eye(20)[idx].reshape(len(seqs), L * 20)
    vocab = {a + b: i * 20 + j for i, a in enumerate(AA) for j, b in enumerate(AA)}
    km = CountVectorizer(analyzer="char", ngram_range=(2, 2), vocabulary=vocab, lowercase=False).transform(seqs).toarray().astype(float) / (L - 1)
    return oh, km


def fit(X, y, a):
    G = blas.dgemm(1.0, X, X, trans_a=True) + a * np.eye(X.shape[1])
    b = blas.dgemv(1.0, X, y, trans=1)
    return cho_solve(cho_factor(G, check_finite=False), b, check_finite=False)


def predict(X, w):
    return blas.dgemv(1.0, X, w)


def select_alpha(X, y, train_pos, salt):
    rank = [hashlib.sha256(f"{salt}_sub:{p}".encode()).hexdigest() for p in train_pos]
    order = np.argsort(np.asarray(rank), kind="stable")
    cut = int(0.8 * len(order))
    best, bm = None, float("inf")
    for a in ALPHAS:
        w = fit(X[order[:cut]], y[order[:cut]], a)
        m = float(np.mean((predict(X[order[cut:]], w) - y[order[cut:]]) ** 2))
        if m < bm:
            bm, best = m, a
    return best


def oracle(labels, ids):
    return sorted(range(len(labels)), key=lambda i: (-labels[i], ids[i], i))[0]


def robust_regrets(labels, scores, ids):
    ov = labels[oracle(labels, ids)]
    ss = None if scores is None else np.round(scores, DP)
    out = np.empty(len(SEEDS))
    for k, sd in enumerate(SEEDS):
        od = np.random.default_rng(sd).permutation(len(labels))
        j = int(od[0]) if ss is None else sorted(od[:16], key=lambda i: (-ss[i], ids[i], int(i)))[0]
        out[k] = ov - labels[j]
    return out


def crecall(labels, scores, ids):
    k = max(3, int(np.ceil(0.1 * len(labels)))); sc = np.round(scores, DP)
    pt = set(sorted(range(len(labels)), key=lambda i: (-sc[i], ids[i], i))[:k])
    tt = set(sorted(range(len(labels)), key=lambda i: (-labels[i], ids[i], i))[:k])
    return len(pt & tt) / k


def verify(base, surface, salt, boot_seed):
    d = pd.read_csv(base / f"{surface}_derived.tsv.gz", sep="\t")
    s = json.loads((base / f"{surface}_summary.json").read_text())
    z = np.load(base / f"{surface}_test_scores.npz", allow_pickle=True)
    positions = sorted(d.pos.unique(), key=lambda p: hashlib.sha256(f"{salt}:{p}".encode()).hexdigest())
    n = len(positions); nt = int(round(n * 0.7)); nd = int(round(n * 0.15))
    tr = d.pos.isin(set(positions[:nt])).to_numpy()
    dv = d.pos.isin(set(positions[nt:nt + nd])).to_numpy()
    te = ~(tr | dv)
    seqs = d.sequence.tolist(); y = d.score.to_numpy(float)
    ids = d.hgvs.astype(str).tolist(); pos = d.pos.tolist()
    Xoh, Xkm = features(seqs)
    tp = d.loc[tr, "pos"].tolist()
    a_oh = select_alpha(Xoh[tr], y[tr], tp, salt)
    a_km = select_alpha(Xkm[tr], y[tr], tp, salt)
    s_oh = predict(Xoh, fit(Xoh[tr], y[tr], a_oh))
    s_km = predict(Xkm, fit(Xkm[tr], y[tr], a_km))
    checks = []
    for nm, mine, run in [("dev_kmer", s_km[dv], z["s_kmer_dev"]), ("dev_onehot", s_oh[dv], z["s_onehot_dev"]),
                          ("test_kmer", s_km[te], z["s_kmer"]), ("test_onehot", s_oh[te], z["s_onehot"])]:
        dmax = float(np.abs(mine - run).max())
        checks.append((f"score_{nm}_maxdiff", dmax, 0.0, dmax < 1e-6))
    for nm, mine, run in [("test_onehot", s_oh[te], z["s_onehot"]), ("test_kmer", s_km[te], z["s_kmer"])]:
        a = len(np.unique(np.round(mine, DP))); b = len(np.unique(np.round(run, DP)))
        checks.append((f"distinct_{nm}", a, b, a == b))
    di = [ids[i] for i in np.flatnonzero(dv)]
    kr = crecall(y[dv], s_km[dv], di); orr = crecall(y[dv], s_oh[dv], di)
    kd = float(robust_regrets(y[dv], s_km[dv], di).mean())
    od = float(robust_regrets(y[dv], s_oh[dv], di).mean())
    trusts = bool(kr > orr and kd < od)
    ti = [ids[i] for i in np.flatnonzero(te)]; tpos = [pos[i] for i in np.flatnonzero(te)]
    arms = {"blind_kmer": s_km[te], "onehot": s_oh[te], "random": None, "rgs": s_km[te] if trusts else s_oh[te]}
    R = {nm: robust_regrets(y[te], sc, ti) for nm, sc in arms.items()}
    plist = sorted(set(tpos))
    prows = [np.asarray([i for i, p in enumerate(tpos) if p == pl]) for pl in plist]
    rng = np.random.default_rng(boot_seed)
    boot = {nm: np.empty(5000) for nm in arms}
    for b in range(5000):
        samp = rng.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in samp])
        bl = y[te][idx]; bids = [f"{ti[i]}#{r}" for r, i in enumerate(idx)]
        for nm, sc in arms.items():
            boot[nm][b] = robust_regrets(bl, None if sc is None else sc[idx], bids).mean()
    rand = float(R["random"].mean())
    dist = boot["rgs"] - boot["random"]
    ci = [float(v) for v in np.percentile(dist, [2.5, 97.5])]
    p = min(1.0, 2 * min(((dist >= 0).sum() + 1) / 5001, ((dist <= 0).sum() + 1) / 5001))
    sig = bool(ci[1] < 0 and p < 0.05)
    red = 100.0 * (rand - float(R["rgs"].mean())) / rand
    checks.append(("robust_null_holds", sig, False, sig == False))
    nf = sum(not ok for _, _, _, ok in checks)
    print(f"=== {surface}: alpha_oh={a_oh} alpha_km={a_km} robust_trusts={trusts} robust_rgs_reduction={red:.2f}% p={p:.4f} significant={sig} checks={len(checks)} failures={nf} ===")
    for nm, g, w, ok in checks:
        if not ok:
            print("  FAIL", nm, g, w)
    return nf, {"surface": surface, "robust_trusts": trusts, "robust_rgs_reduction_pct": red,
                "robust_rgs_minus_random_ci95": ci, "robust_p": p, "robust_significant": sig,
                "distinct_test_onehot": len(np.unique(np.round(s_oh[te], DP))),
                "distinct_test_kmer": len(np.unique(np.round(s_km[te], DP)))}


def main():
    base = Path(sys.argv[1])
    total = 0; diag = {}
    for s, salt, bs in [("gba1", "20261130gba1", 20261131), ("rad51d", "20261130rad51d", 20261132)]:
        nf, d = verify(base, s, salt, bs); total += nf; diag[s] = d
    (base / "round3_diag.json").write_text(json.dumps(diag, indent=1) + "\n")
    print("ROUND3 TOTAL FAILURES:", total)
    return 1 if total else 0


if __name__ == "__main__":
    sys.exit(main())