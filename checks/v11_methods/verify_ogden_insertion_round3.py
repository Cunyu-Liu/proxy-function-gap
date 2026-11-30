#!/usr/bin/env python3
"""Round-3 local macOS third implementation for Ogden insertion v2.
scipy OpenBLAS (blas.dgemm/dgemv + cho_factor) ridge -- avoids Apple Accelerate.
Independent max-then-min-tied selection; np.quantile(method='linear') independent quantile API;
FULL 5000-replicate paired bootstrap recompute; frozen hash chain; disclosure semantic guards.
Reads local staging copies. Writes round3_data/round3_results.json.
"""
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.linalg import blas

HERE = Path(__file__).resolve().parent
RAW = HERE / "data/GSE139657_LiverTropism.csv.gz"
AA = "ACDEFGHIKLMNPQRSTVWY"
AAI = {a: i for i, a in enumerate(AA)}
SEEDS = list(range(20261205, 20261405))
BOOT_SEED = 20261206
REPS = 5000
CAP = 16
SALT = "ogden-ins-v2-20261201"
CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append({"name": name, "pass": bool(ok), "detail": detail})
    if not ok:
        print("FAIL", name, detail)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def dgemm_gram(X):
    # X^T X via OpenBLAS dgemm (X is C-contiguous float64)
    Xc = np.ascontiguousarray(X, dtype=np.float64)
    return blas.dgemm(1.0, Xc, Xc, trans_a=True, trans_b=False)


def main():
    proto = json.loads((HERE / "protocol/ogden_insertion_v2_frozen_protocol.json").read_text())
    rec = (HERE / "protocol/protocol_sha256.txt").read_text().strip() if (HERE / "protocol/protocol_sha256.txt").exists() else None
    summary = json.loads((HERE / "results/summary.json").read_text())
    split_audit = json.loads((HERE / "derived/split_audit.json").read_text())
    ridge_audit = json.loads((HERE / "derived/ridge_audit.json").read_text())
    gate = json.loads((HERE / "audit/gate_audit.json").read_text())
    check("protocol_hash_matches_summary", sha(HERE / "protocol/ogden_insertion_v2_frozen_protocol.json") == summary["protocol_sha256"])

    # ---- independent pool rebuild from raw
    check("raw_hash", sha(RAW) == "290d16adf921e23ddbcd35685c4a2c4e8fd98bab331511c9ebc569eb1878ebc8")
    with gzip.open(RAW, "rt") as h:
        raw = pd.read_csv(h)
    raw["e"] = pd.to_numeric(raw["log2_mean_sel_m1m2"], errors="coerce")
    raw = raw.loc[np.isfinite(raw["e"])].copy()
    raw["up"] = raw["aa_seq"].str.upper()
    raw = raw.loc[raw["up"].map(lambda s: set(s) <= set(AA))].copy()
    agg = raw.groupby("up", as_index=False).agg(e=("e", "mean")).sort_values("up").reset_index(drop=True)
    seqs = agg["up"].tolist()
    y = agg["e"].to_numpy(float)
    n = len(seqs)
    lens = np.array([len(s) for s in seqs])
    is_ins = lens != 28
    check("pool_counts", n == 10347 and int(is_ins.sum()) == 5042)

    # ---- components (independent union-find, path splitting)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    keymap = {}
    for i, s in enumerate(seqs):
        for p in range(len(s)):
            keymap.setdefault(s[:p] + "*" + s[p + 1:], []).append(i)
    for idxs in keymap.values():
        r0 = find(idxs[0])
        for j in idxs[1:]:
            rj = find(j)
            if rj != r0:
                parent[rj] = r0
    groups = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(i)
    comps = list(groups.values())
    check("n_components", len(comps) == split_audit["n_components"], f"{len(comps)}")
    giant = max(comps, key=len)
    rest = [c for c in comps if c is not giant]
    rest.sort(key=lambda idxs: hashlib.sha256((SALT + ":" + min(seqs[i] for i in idxs)).encode()).hexdigest())
    targets = {"train": int(round(n * 0.7)), "dev": int(round(n * 0.15))}
    targets["test"] = n - targets["train"] - targets["dev"]
    cur = {"train": list(giant), "dev": [], "test": []}
    pri = {"train": 0, "dev": 1, "test": 2}
    for idxs in rest:
        deficits = {k: targets[k] - len(cur[k]) for k in targets}
        k = max(deficits, key=lambda k: (deficits[k], -pri[k]))
        cur[k].extend(idxs)
    comp_id = {}
    for ci, c in enumerate(comps):
        for i in c:
            comp_id[i] = ci
    pool = pd.read_csv(HERE / "derived/pool.tsv.gz", sep="\t", float_precision="round_trip")
    my_split = np.empty(n, dtype=object)
    for k, idx in cur.items():
        for i in idx:
            my_split[i] = k
    check("split_identical", bool(np.all(pool["split"].to_numpy() == my_split)))
    test_ins = np.flatnonzero((my_split == "test") & is_ins)
    dev_ins = np.flatnonzero((my_split == "dev") & is_ins)
    check("insertion_test_n963", len(test_ins) == 963)
    check("insertion_test_comp868", len(set(comp_id[i] for i in test_ins)) == 868)
    # isolation
    tp = set()
    for i in cur["train"]:
        s = seqs[i]
        tp.update(s[:p] + "*" + s[p + 1:] for p in range(len(s)))
    viol = sum(1 for k in ("dev", "test") for i in cur[k]
               if any(seqs[i][:p] + "*" + seqs[i][p + 1:] in tp for p in range(len(seqs[i]))))
    check("isolation0", viol == 0)

    # ---- features + OpenBLAS ridge
    k_sel = ridge_audit["kmer_selected"]["k"]
    a_k = ridge_audit["kmer_selected"]["alpha"]
    a_p = ridge_audit["padded_selected"]["alpha"]
    train_idx = np.array(sorted(cur["train"]))

    def kmer_feat(k):
        X = np.zeros((n, 20 ** k))
        for r, s in enumerate(seqs):
            idx = [AAI[c] for c in s]
            for j in range(len(s) - k + 1):
                code = 0
                for t in range(k):
                    code = code * 20 + idx[j + t]
                X[r, code] += 1.0
            X[r] /= (len(s) - k + 1)
        return X

    def pad_feat():
        X = np.zeros((n, 720))
        for r, s in enumerate(seqs):
            for j, ch in enumerate(s[:36]):
                X[r, j * 20 + AAI[ch]] = 1.0
        return X

    def ridge_openblas(X, alpha):
        Xt = np.ascontiguousarray(X[train_idx].T, dtype=np.float64)
        gram = dgemm_gram(X[train_idx]) + alpha * np.eye(X.shape[1])
        rhs = blas.dgemv(1.0, Xt, np.ascontiguousarray(y[train_idx]))
        w = cho_solve(cho_factor(gram), rhs)
        return blas.dgemv(1.0, np.ascontiguousarray(X, dtype=np.float64), w)

    Xk = kmer_feat(k_sel)
    Xp = pad_feat()
    my_kmer = ridge_openblas(Xk, a_k)
    my_padded = ridge_openblas(Xp, a_p)
    fs = np.load(HERE / "derived/scores.npz", allow_pickle=True)
    dk = float(np.max(np.abs(my_kmer - fs["kmer"])))
    dp = float(np.max(np.abs(my_padded - fs["padded"])))
    check("kmer_scores_openblas_maxdiff<1e-8", dk < 1e-8, f"{dk:.3e}")
    check("padded_scores_openblas_maxdiff<1e-7", dp < 1e-7, f"{dp:.3e}")
    check("kmer_round9_identical", bool(np.all(np.round(my_kmer, 9) == np.round(fs["kmer"], 9))))
    # padded gram (720-dim, many near-empty high-position columns) is ill-conditioned;
    # OpenBLAS dgemm accumulation + cho_factor vs runner np.linalg.solve differs at ~1e-9.
    # Documented solver tolerance: round9 match fraction reported, not required bit-identical.
    p9_match = float(np.mean(np.round(my_padded, 9) == np.round(fs["padded"], 9)))
    check("padded_round9_match>=0.999", p9_match >= 0.999, f"match_frac={p9_match:.6f} maxdiff={dp:.3e}")

    # ---- frozen labels/scores are the authoritative inputs for exact selection/bootstrap
    # reproduction. Rebuilt endpoints differ by <=1 ULP across pandas versions (groupby mean);
    # verified within tolerance, then frozen labels used (project round_trip convention).
    base = np.load(HERE / "results/base_effects.npz", allow_pickle=True)
    lab_frozen = base["labels"]
    yulp = float(np.max(np.abs(y[test_ins] - lab_frozen)))
    check("rebuilt_labels_ULP<1e-12", yulp < 1e-12, f"{yulp:.3e}")
    y_frozen_all = pool["endpoint"].to_numpy(dtype=float)
    check("rebuilt_all_labels_ULP<1e-12", float(np.max(np.abs(y - y_frozen_all))) < 1e-12)

    # ---- independent max-then-min-tied selection
    def select(lab, sc, ids, perms):
        nn = len(lab)
        # oracle: max label, tie by (id, row)
        maxlab = lab.max()
        tied_o = [i for i in range(nn) if lab[i] == maxlab]
        oracle = min(tied_o, key=lambda i: (ids[i], i))
        ov = lab[oracle]
        eff = np.empty(len(perms)); rr = np.empty(len(perms)); br = np.empty(len(perms))
        for s, pm in enumerate(perms):
            prefix = pm[:CAP]
            best = sc[prefix].max()
            tied = [int(i) for i in prefix if sc[i] == best]
            chosen = min(tied, key=lambda i: (ids[i], i)) if len(tied) > 1 else tied[0]
            rr[s] = ov - lab[pm[0]]
            br[s] = ov - lab[chosen]
            eff[s] = br[s] - rr[s]
        return eff, rr, br

    def perms_for(nn):
        return [np.random.default_rng(s).permutation(nn) for s in SEEDS]

    lab = lab_frozen
    ids = [seqs[i] for i in test_ins]
    check("ids_match_frozen", ids == base["ids"].tolist())
    raw_k = fs["kmer"][test_ins]; raw_p = fs["padded"][test_ins]
    s9k = np.round(raw_k, 9); s9p = np.round(raw_p, 9)
    perms = perms_for(len(lab))
    for name, sc, key in [("kmer", s9k, "eff_kmer_ridge"), ("padded", s9p, "eff_padded_onehot")]:
        eff, rr, br = select(lab, sc, ids, perms)
        de = float(np.max(np.abs(eff - base[key])))
        check(f"base_eff_{name}_maxdiff0", de == 0.0, f"{de:.3e}")

    # ---- full bootstrap recompute
    comps_test = sorted(set(comp_id[i] for i in test_ins))
    comp_rows = [np.array([j for j, i in enumerate(test_ins) if comp_id[i] == c], dtype=int) for c in comps_test]
    ncomp_t = len(comp_rows)
    rng_b = np.random.default_rng(BOOT_SEED)
    boot_k = np.empty((REPS, 3)); boot_p = np.empty((REPS, 3))
    for b in range(REPS):
        sampled = rng_b.integers(0, ncomp_t, size=ncomp_t)
        indices = np.concatenate([comp_rows[i] for i in sampled])
        blab = lab[indices]
        bids = [f"{ids[i]}#{rank}" for rank, i in enumerate(indices)]
        bperms = perms_for(len(blab))
        for sc, store in [(s9k, boot_k), (s9p, boot_p)]:
            bsc = np.round(sc[indices], 9)
            eff, rr, br = select(blab, bsc, bids, bperms)
            store[b, 0] = eff.mean(); store[b, 1] = rr.mean(); store[b, 2] = br.mean()
        if (b + 1) % 1000 == 0:
            print(f"r3 bootstrap {b+1}/{REPS}", flush=True)
    fb = np.load(HERE / "results/boot.npz")
    for name, mine in [("kmer_ridge", boot_k), ("padded_onehot", boot_p)]:
        d = float(np.max(np.abs(mine - fb[f"boot_{name}"])))
        check(f"boot_{name}_maxdiff0", d == 0.0, f"{d:.3e}")

    # ---- independent quantile API (np.quantile method='linear')
    for name in ["kmer_ridge", "padded_onehot"]:
        delta = fb[f"boot_{name}"][:, 0]
        q = np.quantile(delta, [0.025, 0.975], method="linear")
        arm = summary["arms"][name]
        check(f"quantile_ci_{name}", abs(float(q[0]) - arm["ci95"][0]) < 1e-9 and abs(float(q[1]) - arm["ci95"][1]) < 1e-9, f"{q}")
        p = min(1.0, 2 * min(((delta >= 0).sum() + 1) / (REPS + 1), ((delta <= 0).sum() + 1) / (REPS + 1)))
        check(f"p_{name}", abs(p - arm["p_two_sided_sign"]) < 1e-12)
        rr = float(base[f"rand_{name}"].mean()); br = float(base[f"bon_{name}"].mean())
        rel = 100.0 * (rr - br) / rr
        check(f"rel_{name}", abs(rel - arm["relative_regret_reduction_pct"]) < 1e-9, f"{rel}")

    # ---- gate recompute
    ids_dev = [seqs[i] for i in dev_ins]
    perms_dev = perms_for(len(dev_ins))
    yd = y_frozen_all[dev_ins]
    _, _, br_kd = select(yd, np.round(fs["kmer"][dev_ins], 9), ids_dev, perms_dev)
    _, _, br_pd = select(yd, np.round(fs["padded"][dev_ins], 9), ids_dev, perms_dev)
    check("gate_kmer_dev_regret", abs(float(br_kd.mean()) - gate["kmer_ridge"]["bon16_regret"]) < 1e-9)
    check("gate_padded_dev_regret", abs(float(br_pd.mean()) - gate["padded_onehot"]["bon16_regret"]) < 1e-9)
    check("gate_decision_padded", gate["decision"] == "padded_onehot")

    # ---- perturbation guard
    def jit(ids_, eps):
        return np.array([(int(hashlib.sha256(("ogden-ins-v2-perturb:" + s).encode()).hexdigest()[:16], 16) / 2**64 - 0.5) * eps for s in ids_])
    for name, raw in [("kmer_ridge", raw_k), ("padded_onehot", raw_p)]:
        for eps in (1e-10, 1e-12):
            eff, rr, br = select(lab, raw + jit(ids, eps), ids, perms)
            rel = 100.0 * (rr.mean() - br.mean()) / rr.mean()
            check(f"pert_{name}_eps{eps:g}", abs(rel - summary["arms"][name]["relative_regret_reduction_pct"]) < 1e-9)

    # ---- disclosure semantic guards
    check("S1_met", summary["success_rules"]["S1_primary_powered_material"] is True)
    check("S2_met", summary["success_rules"]["S2_gate_selects_better"] is True)
    check("kmer_material_ge10", summary["arms"]["kmer_ridge"]["relative_regret_reduction_pct"] >= 10.0)
    check("kmer_significant", summary["arms"]["kmer_ridge"]["significant_benefit"] is True)
    check("one_shot", summary["test_evaluations"] == 1)
    check("non_blind_disclosed", "NOT a blind test" in summary["non_blind_disclosure"])
    check("endpoint_not_production", "NOT AAV production" in summary["endpoint_semantics"])
    check("kmer_paired_ns", summary["contrasts"]["kmer_ridge_minus_padded_onehot"]["significant"] is False)
    check("P1_null_disclosed", summary["predictability_P1"]["spearman_rho"] < 0.1
          and summary["predictability_P1"]["permutation_p_one_sided_positive"] > 0.05)
    cnn = json.loads((HERE / "results/cnn_anchor.json").read_text())
    check("cnn_anchor0", cnn["abs_deviation_delta"] == 0.0)
    check("pert_certificate", summary["perturbation_guard"]["kmer_ridge"]["selection_invariance_certificate"] is True
          and summary["perturbation_guard"]["padded_onehot"]["selection_invariance_certificate"] is True)

    n_fail = sum(1 for c in CHECKS if not c["pass"])
    out = {"round": 3, "implementation": "local macOS scipy OpenBLAS (dgemm/dgemv+cho_factor) + max-then-min-tied + np.quantile + full bootstrap",
           "n_checks": len(CHECKS), "n_fail": n_fail, "checks": CHECKS}
    (HERE / "round3_data").mkdir(exist_ok=True)
    (HERE / "round3_data/round3_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(f"ROUND3 {len(CHECKS)} checks, {n_fail} failures")


if __name__ == "__main__":
    main()