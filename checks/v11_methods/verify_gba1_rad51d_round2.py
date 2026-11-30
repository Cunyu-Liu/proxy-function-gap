#!/usr/bin/env python3
"""Round-2 independent verification of GBA1 + RAD51D external surfaces (honest-null target).

Three-round verification revealed the one-hot ridge arm is DEGENERATE on held-out positions
(test-position weights ~0 -> near-constant scores -> massive exact ties), so the run's raw
BoN regret / tail-recall point values are float-tie-fragile and do NOT reproduce across solvers.
This verifier therefore checks the implementation-independent facts:
  (1) independent reconstruction matches the frozen derived table (content);
  (2) independent scores (scipy Cholesky + sklearn CountVectorizer / np.eye features) reproduce
      the run's saved scores to < 1e-6 (max abs diff);
  (3) degeneracy metrics (distinct test score counts) reproduce;
  (4) the TIE-ROBUST evaluation (scores rounded to 1e-9, id tie-break) yields NO significant
      equal-budget benefit for either surface, and reproduces across implementations.
Released rgs.py harness is used for the robust regrets. Protocol SHA-256 re-asserted.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from sklearn.feature_extraction.text import CountVectorizer

REPO = Path("/home/proxy-function-gap")
sys.path.insert(0, str(REPO / "src"))
from proxy_function_gap import rgs  # noqa: E402

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
SEEDS = list(range(20261130, 20261330))
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
AA = "ACDEFGHIKLMNPQRSTVWY"
TOL = 1e-6
DP = 9  # tie-robust rounding


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def read_fasta(p):
    return "".join(l for l in Path(p).read_text().splitlines() if not l.startswith(">"))


def build_features(seqs):
    L = max(len(s) for s in seqs)
    idx = np.asarray([[AA.index(c) for c in s] for s in seqs])
    oh = np.eye(20)[idx].reshape(len(seqs), L * 20)
    vocab = {a + b: i * 20 + j for i, a in enumerate(AA) for j, b in enumerate(AA)}
    km = CountVectorizer(analyzer="char", ngram_range=(2, 2), vocabulary=vocab, lowercase=False).transform(seqs).toarray().astype(float) / (L - 1)
    return oh, km


def ridge_scipy(X, y, alpha):
    gram = X.T @ X + alpha * np.eye(X.shape[1])
    return cho_solve(cho_factor(gram, check_finite=False), X.T @ y, check_finite=False)


def select_alpha(X, y, train_pos, salt):
    rank = [hashlib.sha256(f"{salt}_sub:{p}".encode()).hexdigest() for p in train_pos]
    order = np.argsort(np.asarray(rank), kind="stable")
    cut = int(0.8 * len(order))
    best, bm = None, float("inf")
    for a in ALPHAS:
        w = ridge_scipy(X[order[:cut]], y[order[:cut]], a)
        m = float(np.mean((X[order[cut:]] @ w - y[order[cut:]]) ** 2))
        if m < bm:
            bm, best = m, a
    return best


def robust_regrets(labels, scores, ids, perms):
    ss = None if scores is None else np.round(scores, DP)
    return rgs.bon_random_regrets(labels, ss, ids, SEEDS, cap=16)[1]


def robust_bootstrap(labels, arm_scores, ids, pos, seed, reps):
    plist = sorted(set(pos))
    prows = [np.asarray([i for i, p in enumerate(pos) if p == pl]) for pl in plist]
    rng = np.random.default_rng(seed)
    out = {nm: np.empty(reps) for nm in arm_scores}
    for b in range(reps):
        samp = rng.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in samp])
        bl = labels[idx]
        bids = [f"{ids[i]}#{r}" for r, i in enumerate(idx)]
        for nm, sc in arm_scores.items():
            out[nm][b] = robust_regrets(bl, None if sc is None else sc[idx], bids, None).mean()
    return out


def verify(surface):
    root = TEAMS / f"paper1_{surface}_external_v1"
    proto = json.loads((REPO / f"checks/v11_methods/{surface}_external_frozen_protocol.json").read_text())
    assert sha256(REPO / f"checks/v11_methods/{surface}_external_frozen_protocol.json") == (root / "protocol/protocol_sha256.txt").read_text().strip()
    summary = json.loads((root / "results/summary.json").read_text())
    derived = pd.read_csv(root / f"derived/{surface}_derived.tsv.gz", sep="\t")
    z = np.load(root / "results/test_scores.npz", allow_pickle=True)

    if surface == "gba1":
        ref = read_fasta(root / "raw/P04062.fasta")
        raw = pd.read_csv(root / "raw/gba1_mavedb_scores.csv")
        t2o = dict(zip("Ala Arg Asn Asp Cys Gln Glu Gly His Ile Leu Lys Met Phe Pro Ser Thr Trp Tyr Val".split(), "ARNDCQEGHILKMFPSTWYV"))
        rows = []
        for h, sc in zip(raw.hgvs_pro, raw.score):
            body = h[2:]; r3 = body[:3]; a3 = body[-3:]; pos = int(body[3:-3])
            if a3 == "Ter" or a3 not in t2o:
                continue
            ro, ao = t2o[r3], t2o[a3]
            if ref[pos - 1] != ro or ro == ao:
                continue
            rows.append({"hgvs": h, "pos": pos, "sequence": ref[:pos - 1] + ao + ref[pos:], "score": float(sc)})
        rec = pd.DataFrame(rows)
    else:
        ref = read_fasta(root / "raw/O75771.fasta")
        paper = pd.read_csv(root / "raw/rad51d_paper_scores.tsv", sep="\t")
        keep = paper[(paper.varclass == "MIS") & paper.aascore.notna() & (paper.pass_cpm_filter == True)]
        rows = []
        for r in keep.itertuples():
            pos = int(r.aa_num)
            if ref[pos - 1] != r.aa_ref or r.aa_mut not in AA or r.aa_mut == r.aa_ref:
                continue
            rows.append({"hgvs": r.HGVSp, "pos": pos, "sequence": ref[:pos - 1] + r.aa_mut + ref[pos:], "score": float(r.aascore)})
        rec = pd.DataFrame(rows)
    assert len(rec) == len(derived) == proto["eligibility"]["expected_n"]
    m = rec.merge(derived, on="hgvs", suffixes=("_r", "_d"), validate="one_to_one")
    assert (m.sequence_r == m.sequence_d).all() and (m.pos_r == m.pos_d).all()
    assert np.allclose(m.score_r, m.score_d, atol=1e-9)

    salt = proto["split"]["salt"]
    positions = sorted(rec.pos.unique(), key=lambda p: hashlib.sha256(f"{salt}:{p}".encode()).hexdigest())
    n = len(positions); nt = int(round(n * 0.7)); nd = int(round(n * 0.15))
    tr = rec.pos.isin(set(positions[:nt])).to_numpy()
    dv = rec.pos.isin(set(positions[nt:nt + nd])).to_numpy()
    te = ~(tr | dv)
    seqs = rec.sequence.tolist(); y = rec.score.to_numpy(float)
    ids = rec.hgvs.astype(str).tolist(); pos = rec.pos.tolist()
    Xoh, Xkm = build_features(seqs)
    tp = rec.loc[tr, "pos"].tolist()
    a_oh = select_alpha(Xoh[tr], y[tr], tp, salt)
    a_km = select_alpha(Xkm[tr], y[tr], tp, salt)
    s_oh = Xoh @ ridge_scipy(Xoh[tr], y[tr], a_oh)
    s_km = Xkm @ ridge_scipy(Xkm[tr], y[tr], a_km)

    checks = []
    # (2) score reproduction
    for nm, mine, run in [("dev_kmer", s_km[dv], z["s_kmer_dev"]), ("dev_onehot", s_oh[dv], z["s_onehot_dev"]),
                          ("test_kmer", s_km[te], z["s_kmer"]), ("test_onehot", s_oh[te], z["s_onehot"])]:
        dmax = float(np.abs(mine - run).max())
        checks.append((f"score_{nm}_maxdiff", dmax, 0.0, dmax < 1e-6))
    # (3) degeneracy reproduction
    for nm, mine, run in [("test_onehot", s_oh[te], z["s_onehot"]), ("test_kmer", s_km[te], z["s_kmer"])]:
        nd_mine = len(np.unique(np.round(mine, DP))); nd_run = len(np.unique(np.round(run, DP)))
        checks.append((f"distinct_{nm}", nd_mine, nd_run, nd_mine == nd_run))
    # (4) tie-robust evaluation -> null
    di = [ids[i] for i in np.flatnonzero(dv)]
    dperms = [np.random.default_rng(sd).permutation(int(dv.sum())) for sd in SEEDS]

    def crecall(l, sc, ids):
        k = max(3, int(np.ceil(0.1 * len(l)))); sc = np.round(sc, DP)
        pt = set(sorted(range(len(l)), key=lambda i: (-sc[i], ids[i], i))[:k])
        tt = set(sorted(range(len(l)), key=lambda i: (-l[i], ids[i], i))[:k])
        return len(pt & tt) / k

    kr = crecall(y[dv], s_km[dv], di); orr = crecall(y[dv], s_oh[dv], di)
    kd = float(robust_regrets(y[dv], s_km[dv], di, dperms).mean())
    od = float(robust_regrets(y[dv], s_oh[dv], di, dperms).mean())
    trusts = bool(kr > orr and kd < od)
    ti = [ids[i] for i in np.flatnonzero(te)]; tpos = [pos[i] for i in np.flatnonzero(te)]
    arms = {"blind_kmer": s_km[te], "onehot": s_oh[te], "random": None, "rgs": s_km[te] if trusts else s_oh[te]}
    R = {nm: robust_regrets(y[te], sc, ti, None) for nm, sc in arms.items()}
    boot = robust_bootstrap(y[te], arms, ti, tpos, proto["evaluation"]["bootstrap"]["seed"], 5000)
    rand = float(R["random"].mean())
    dist = boot["rgs"] - boot["random"]
    ci = [float(v) for v in np.percentile(dist, [2.5, 97.5])]
    p = min(1.0, 2 * min(((dist >= 0).sum() + 1) / 5001, ((dist <= 0).sum() + 1) / 5001))
    sig = bool(ci[1] < 0 and p < 0.05)
    red = 100.0 * (rand - float(R["rgs"].mean())) / rand
    checks.append((f"robust_rgs_reduction_pct", red, None, True))
    checks.append((f"robust_rgs_p", p, None, True))
    checks.append((f"robust_null_holds", sig, False, sig == False))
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
    total = 0; diag = {}
    for s in ["gba1", "rad51d"]:
        nf, d = verify(s); total += nf; diag[s] = d
    (TEAMS / "paper1_gba1_external_v1/results/round2_diag.json").write_text(json.dumps(diag, indent=1) + "\n")
    print("ROUND2 TOTAL FAILURES:", total)
    return 1 if total else 0


if __name__ == "__main__":
    sys.exit(main())