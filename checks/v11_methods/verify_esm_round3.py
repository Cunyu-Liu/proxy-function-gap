#!/usr/bin/env python3
"""Round-3 independent verifier for the ESM2 surfaces (local macOS).

Fully independent of esm_common.py and verify_esm_round2.py. Heavy linear algebra via
scipy OpenBLAS (blas.dgemm/dgemv + cho_factor) and scipy.sparse one-hot gram — NOT
Apple Accelerate numpy matmul (known unreliable locally for large one-hot ridge).
Inputs per surface: derived tsv, embeddings.npz, test_scores.npz, summary.json,
predictability.json (downloaded read-only from remote). Recomputes split, alpha
selection, ridge fits, tie-robust gate/evaluation/bootstrap and checks the frozen-run
summary numbers. Usage: python3 verify_esm_round3.py <staging_dir>
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.linalg import cho_factor, cho_solve, blas
from scipy.stats import spearmanr

SEEDS = list(range(20261130, 20261330))
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
AA = "ACDEFGHIKLMNPQRSTVWY"
SURFACES = {
    "gba1": {"analysis_id": "paper1_gba1_esm_v1", "salt": "20261130gba1", "boot_seed": 20261131,
             "n": 9886, "npos": 536,
             "derived_sha": "e9fc9e8e757fb5cf09775323e76197e7072e4e4f7035e21b19a9d12b10adbb4b",
             "ref_sha": "38e97d50880fc5ed6f0b961be3eff31062d9e7c8ddaa271c5384bb59ca0ce846"},
    "rad51d": {"analysis_id": "paper1_rad51d_esm_v1", "salt": "20261130rad51d", "boot_seed": 20261132,
               "n": 6205, "npos": 328,
               "derived_sha": "b6baeb8e0d6587df5b1e2e9d3f747d83ea9fe80cff055653b61e893905e49c3a",
               "ref_sha": "f2939789a24de9a38805f84db91e7d8e992ea7f3bc620c68d361ac25eaa3c537"},
}
FAILURES = []


def check(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'} {name} {detail}", flush=True)
    if not ok:
        FAILURES.append(name)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def ridge_dense(X, y, alpha, gram=None):
    if gram is None:
        gram = blas.dgemm(1.0, X, X, trans_a=1, trans_b=0)
    g = gram + alpha * np.eye(X.shape[1])
    rhs = blas.dgemv(1.0, X, y, trans=1)
    return cho_solve(cho_factor(g, lower=True), rhs)


def alpha_search(gram, Xsub, ysub, Xval, yval):
    best = (float("inf"), None)
    for a in ALPHAS:
        w = ridge_dense(Xsub, ysub, a, gram=gram)
        pred = blas.dgemv(1.0, Xval, w)
        mse = float(np.mean((pred - yval) ** 2))
        if mse < best[0]:
            best = (mse, a)
    return best[1], best[0]


def keysort(scores, ids):
    return sorted(range(len(ids)), key=lambda i: (-scores[i], ids[i], i))


def recall(y, s, ids):
    k = max(3, int(np.ceil(0.1 * len(y))))
    return len(set(keysort(s, ids)[:k]) & set(keysort(y, ids)[:k])) / k


def mean_regret(y, s, ids, perms):
    ov = y[keysort(y, ids)[0]]
    tot = 0.0
    for perm in perms:
        head = list(perm[:16])
        sel = head[0] if s is None else min(head, key=lambda i: (-s[i], ids[i], i))
        tot += ov - y[sel]
    return tot / len(perms)


def make_perms(n):
    return [np.random.default_rng(sd).permutation(n) for sd in SEEDS]


def sign_p(dist, reps):
    return min(1.0, 2 * min(((dist >= 0).sum() + 1) / (reps + 1), ((dist <= 0).sum() + 1) / (reps + 1)))


def verify(surface, staging):
    cfg = SURFACES[surface]
    d = Path(staging) / surface
    summary = json.loads((d / "summary.json").read_text())
    frame = pd.read_csv(d / "derived.tsv.gz", sep="\t")
    check(f"{surface}:derived_hash", sha(d / "derived.tsv.gz") == cfg["derived_sha"])
    check(f"{surface}:n", len(frame) == cfg["n"] and frame["pos"].nunique() == cfg["npos"])
    wt = frame.groupby("pos")["ref"].first()
    ref = "".join(wt[p] for p in range(1, cfg["npos"] + 1))
    check(f"{surface}:ref_sha", hashlib.sha256(ref.encode()).hexdigest() == cfg["ref_sha"])

    salt = cfg["salt"]
    order = sorted(frame["pos"].unique(), key=lambda p: hashlib.sha256(f"{salt}:{p}".encode()).hexdigest())
    ntr, ndv = int(round(len(order) * 0.7)), int(round(len(order) * 0.15))
    tr = frame["pos"].isin(set(order[:ntr])).to_numpy()
    dv = frame["pos"].isin(set(order[ntr:ntr + ndv])).to_numpy()
    te = ~(tr | dv)
    check(f"{surface}:split", int(tr.sum()) == summary["train_variants"] and int(dv.sum()) == summary["dev_variants"]
          and int(te.sum()) == summary["test_variants"])

    emb = np.load(d / "embeddings.npz", allow_pickle=False)
    X_esm = emb["X_esm"].astype(np.float64)
    L = len(ref)
    rows, cols = [], []
    for i, s in enumerate(frame["sequence"]):
        for j, ch in enumerate(s):
            rows.append(i)
            cols.append(j * 20 + AA.index(ch))
    Xsp = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(frame), L * 20))
    y = frame["score"].to_numpy(dtype=float)
    ids_all = frame["hgvs"].astype(str).tolist()

    sub_keys = {p: hashlib.sha256(f"{salt}_sub:{p}".encode()).hexdigest() for p in set(frame.loc[tr, "pos"])}
    sub_order = np.argsort([sub_keys[p] for p in frame.loc[tr, "pos"]], kind="stable")
    cut = int(0.8 * len(sub_order))
    tr_idx = np.flatnonzero(tr)
    si, vi = tr_idx[sub_order[:cut]], tr_idx[sub_order[cut:]]

    gram_esm_sub = blas.dgemm(1.0, X_esm[si], X_esm[si], trans_a=1, trans_b=0)
    a_esm, mse_esm = alpha_search(gram_esm_sub, X_esm[si], y[si], X_esm[vi], y[vi])
    gram_esm = blas.dgemm(1.0, X_esm[tr], X_esm[tr], trans_a=1, trans_b=0)
    gram_oh_sub = (Xsp[si].T @ Xsp[si]).toarray()
    gram_oh = (Xsp[tr].T @ Xsp[tr]).toarray()
    best = (float("inf"), None)
    for a in ALPHAS:
        g = gram_oh_sub + a * np.eye(L * 20)
        w = cho_solve(cho_factor(g, lower=True), Xsp[si].T @ y[si])
        mse = float(np.mean((Xsp[vi] @ w - y[vi]) ** 2))
        if mse < best[0]:
            best = (mse, a)
    a_oh, mse_oh = best[1], best[0]
    check(f"{surface}:alpha", a_esm == summary["alpha"]["esm"] and a_oh == summary["alpha"]["onehot"],
          f"esm={a_esm} oh={a_oh}")
    w_esm = ridge_dense(X_esm[tr], y[tr], a_esm, gram=gram_esm)
    w_oh = cho_solve(cho_factor(gram_oh + a_oh * np.eye(L * 20), lower=True), Xsp[tr].T @ y[tr])
    s_esm_raw = blas.dgemv(1.0, X_esm, w_esm)
    s_oh_raw = Xsp @ w_oh

    run_npz = np.load(d / "test_scores.npz", allow_pickle=False)
    dm = max(float(np.abs(s_esm_raw[te] - run_npz["s_esm"]).max()),
             float(np.abs(s_oh_raw[te] - run_npz["s_onehot"]).max()),
             float(np.abs(s_esm_raw[dv] - run_npz["s_esm_dev"]).max()),
             float(np.abs(s_oh_raw[dv] - run_npz["s_onehot_dev"]).max()))
    check(f"{surface}:scores_reproduce", dm < 1e-5, f"maxdiff={dm:.2e}")

    s_esm, s_oh = np.round(s_esm_raw, 9), np.round(s_oh_raw, 9)
    dv_ids = [ids_all[i] for i in np.flatnonzero(dv)]
    r_esm = recall(y[dv], s_esm[dv], dv_ids)
    r_oh = recall(y[dv], s_oh[dv], dv_ids)
    dperms = make_perms(int(dv.sum()))
    dev_esm = mean_regret(y[dv], s_esm[dv], dv_ids, dperms)
    dev_oh = mean_regret(y[dv], s_oh[dv], dv_ids, dperms)
    trusts = bool(r_esm > r_oh and dev_esm < dev_oh)
    g = summary["gate"]
    check(f"{surface}:gate", trusts == g["trusts_esm"] and abs(r_esm - g["esm_tail_recall"]) < 1e-12
          and abs(r_oh - g["onehot_tail_recall"]) < 1e-12 and abs(dev_esm - g["esm_dev_regret"]) < 1e-9
          and abs(dev_oh - g["onehot_dev_regret"]) < 1e-9,
          f"trusts={trusts} recall {r_esm:.4f}/{r_oh:.4f}")

    te_idx = np.flatnonzero(te)
    ty = y[te]
    tids = [ids_all[i] for i in te_idx]
    tpos = frame["pos"].to_numpy()[te]
    tperms = make_perms(len(ty))
    arms = {"esm": s_esm[te], "onehot": s_oh[te], "random": None, "rgs": s_esm[te] if trusts else s_oh[te]}
    means = {nm: mean_regret(ty, sc, tids, tperms) for nm, sc in arms.items()}
    rr = means["random"]
    for nm in arms:
        red = 100.0 * (rr - means[nm]) / rr
        want = summary["arms"][nm]
        check(f"{surface}:arm_{nm}", abs(means[nm] - want["mean_regret"]) < 1e-9
              and abs(red - want["relative_regret_reduction_pct"]) < 1e-7,
              f"regret={means[nm]:.6f} reduction={red:.4f}%")

    plist = sorted(set(tpos.tolist()))
    prows = [np.flatnonzero(tpos == p) for p in plist]
    rng = np.random.default_rng(cfg["boot_seed"])
    reps = 5000
    boot = {nm: np.empty(reps) for nm in arms}
    for b in range(reps):
        sampled = rng.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in sampled])
        bl = ty[idx]
        bids = [f"{tids[i]}#{r}" for r, i in enumerate(idx)]
        bperms = make_perms(len(bl))
        for nm, sc in arms.items():
            boot[nm][b] = mean_regret(bl, None if sc is None else sc[idx], bids, bperms)
        if b % 1000 == 0:
            print(f"{surface} boot {b}/{reps}", flush=True)
    for nm in arms:
        ci = np.percentile(boot[nm], [2.5, 97.5])
        want = summary["arms"][nm]["regret_ci95"]
        check(f"{surface}:ci_{nm}", abs(ci[0] - want[0]) < 1e-9 and abs(ci[1] - want[1]) < 1e-9,
              f"[{ci[0]:.4f},{ci[1]:.4f}]")
    for cname, (a, bnm) in {"rgs_minus_random": ("random", "rgs"), "esm_minus_random": ("random", "esm"),
                            "onehot_minus_random": ("random", "onehot"), "rgs_minus_onehot": ("onehot", "rgs"),
                            "rgs_minus_esm": ("esm", "rgs")}.items():
        dist = boot[bnm] - boot[a]
        ci = np.percentile(dist, [2.5, 97.5])
        p = sign_p(dist, reps)
        want = summary["contrasts"][cname]
        check(f"{surface}:contrast_{cname}", abs(ci[0] - want["ci95"][0]) < 1e-9
              and abs(ci[1] - want["ci95"][1]) < 1e-9 and abs(p - want["p"]) < 1e-12,
              f"CI[{ci[0]:.4f},{ci[1]:.4f}] p={p:.4f}")

    diag = summary["diagnostics"]
    raw_distinct_observed = {}
    for nm, raw in [("esm", s_esm_raw[te]), ("onehot", s_oh_raw[te])]:
        dr = int(np.unique(raw).size)
        d9 = int(np.unique(np.round(raw, 9)).size)
        raw_distinct_observed[nm] = dr
        if nm == "onehot":
            # degenerate near-constant predictor: raw distinct count is solver-dependent
            # floating-tie noise (v1 report §6.1); only round9 count is implementation-independent
            check(f"{surface}:distinct_{nm}_round9", d9 == diag["distinct_test_scores"][nm]["round9"],
                  f"round9={d9} raw_observed={dr} (raw run={diag['distinct_test_scores'][nm]['raw']}, solver-dependent)")
        else:
            check(f"{surface}:distinct_{nm}", dr == diag["distinct_test_scores"][nm]["raw"]
                  and d9 == diag["distinct_test_scores"][nm]["round9"], f"raw={dr} round9={d9}")
        r2 = 1 - float(((ty - raw) ** 2).sum()) / float(((ty - ty.mean()) ** 2).sum())
        check(f"{surface}:r2_{nm}", abs(r2 - diag["test_r2"][nm]) < 1e-8, f"{r2:.6f}")

    pred = json.loads((d / "predictability.json").read_text())
    pp = pred["per_position"]
    red_v = np.asarray([r["regret_reduction"] for r in pp])
    cov_v = np.asarray([emb["wt_masked_logprob"][r["pos"] - 1] for r in pp])
    rho = float(spearmanr(red_v, cov_v).statistic)
    check(f"{surface}:predictability_rho", abs(rho - pred["spearman_rho"]) < 1e-8,
          f"rho={rho:.4f} vs {pred['spearman_rho']:.4f}")

    return {"surface": surface, "failures": [f for f in FAILURES if f.startswith(surface)],
            "score_maxdiff": dm, "gate_trusts_esm": trusts,
            "raw_distinct_observed": raw_distinct_observed,
            "arms_reduction_pct": {nm: 100.0 * (rr - means[nm]) / rr for nm in arms}}


if __name__ == "__main__":
    staging = sys.argv[1]
    surfaces = sys.argv[2:] or ["gba1", "rad51d"]
    outs = [verify(s, staging) for s in surfaces]
    Path(staging, f"round3_diag_{'_'.join(surfaces)}.json").write_text(json.dumps(outs, indent=1) + "\n")
    print(f"ROUND3 {'PASS' if not FAILURES else 'FAIL'} failures={FAILURES}", flush=True)
    sys.exit(1 if FAILURES else 0)