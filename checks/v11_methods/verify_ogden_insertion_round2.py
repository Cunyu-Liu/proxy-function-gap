#!/usr/bin/env python3
"""Round-2 independent verifier for Ogden insertion v2 (remote).
Does NOT import the runner. Independently rebuilds pool/split/features/ridge (scipy Cholesky),
selection (pure-Python sorted key), and the FULL 5000-replicate paired bootstrap; checks against
frozen outputs. Writes verification/round2_results.json.
"""
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
OGDEN = TEAMS / "paper1_independent_ogden_v1"
ROOT = TEAMS / "paper1_ogden_insertion_v2"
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


def main():
    proto = json.loads((ROOT / "protocol/ogden_insertion_v2_frozen_protocol.json").read_text())
    rec = (ROOT / "protocol/protocol_sha256.txt").read_text().strip()
    check("protocol_hash_chain", rec == sha(ROOT / "protocol/ogden_insertion_v2_frozen_protocol.json")
          == sha(Path("/home/proxy-function-gap/checks/v11_methods/ogden_insertion_v2_frozen_protocol.json")), rec)
    summary = json.loads((ROOT / "results/summary.json").read_text())
    split_audit = json.loads((ROOT / "derived/split_audit.json").read_text())
    ridge_audit = json.loads((ROOT / "derived/ridge_audit.json").read_text())
    gate = json.loads((ROOT / "audit/gate_audit.json").read_text())

    # ---- independent pool rebuild
    with gzip.open(OGDEN / "raw/GSE139657_LiverTropism.csv.gz", "rt") as h:
        raw = pd.read_csv(h)
    check("raw_hash", sha(OGDEN / "raw/GSE139657_LiverTropism.csv.gz")
          == "290d16adf921e23ddbcd35685c4a2c4e8fd98bab331511c9ebc569eb1878ebc8")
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
    check("pool_counts", n == 10347 and int(is_ins.sum()) == 5042 and int((~is_ins).sum()) == 5305, f"{n}")

    # ---- independent components via scipy sparse connected components on Hamming<=1 graph
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components
    pattern = {}
    for i, s in enumerate(seqs):
        for p in range(len(s)):
            pattern.setdefault(s[:p] + "*" + s[p + 1:], []).append(i)
    rows, cols = [], []
    for idxs in pattern.values():
        for j in idxs[1:]:
            rows.append(idxs[0]); cols.append(j)
            rows.append(j); cols.append(idxs[0])
    g = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    ncomp, labels = connected_components(g, directed=False)
    comps = [list(np.flatnonzero(labels == c)) for c in range(ncomp)]
    check("n_components", ncomp == split_audit["n_components"], f"{ncomp}")
    giant = max(comps, key=len)
    check("giant_size", len(giant) == split_audit["giant_component_size"], f"{len(giant)}")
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
    comp_id = np.array(labels)
    # compare split assignment to frozen pool
    pool = pd.read_csv(ROOT / "derived/pool.tsv.gz", sep="\t", float_precision="round_trip")
    frozen_split = pool["split"].to_numpy()
    my_split = np.empty(n, dtype=object)
    for k, idx in cur.items():
        for i in idx:
            my_split[i] = k
    check("split_assignment_identical", bool(np.all(frozen_split == my_split)))
    for k in targets:
        check(f"balance_{k}", len(cur[k]) == split_audit["balance"][k]["rows"]
              and abs(len(cur[k]) - targets[k]) <= 46, f"{len(cur[k])}")
    test_ins = np.flatnonzero((my_split == "test") & is_ins)
    dev_ins = np.flatnonzero((my_split == "dev") & is_ins)
    check("insertion_test_n", len(test_ins) == 963, f"{len(test_ins)}")
    check("insertion_test_components", len(set(comp_id[test_ins])) == 868)
    check("insertion_dev_n", len(dev_ins) == 942, f"{len(dev_ins)}")

    # ---- independent features + scipy Cholesky ridge
    k_sel = ridge_audit["kmer_selected"]["k"]
    a_k = ridge_audit["kmer_selected"]["alpha"]
    a_p = ridge_audit["padded_selected"]["alpha"]
    check("kmer_selected_k2_alpha0.1", k_sel == 2 and a_k == 0.1, f"k={k_sel} a={a_k}")
    check("padded_selected_alpha100", a_p == 100.0, f"a={a_p}")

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
        X = np.zeros((n, 36 * 20))
        for r, s in enumerate(seqs):
            for j, ch in enumerate(s[:36]):
                X[r, j * 20 + AAI[ch]] = 1.0
        return X

    train_idx = np.array(sorted(cur["train"]))

    def ridge(X, alpha):
        gram = X[train_idx].T @ X[train_idx] + alpha * np.eye(X.shape[1])
        c = cho_factor(gram)
        w = cho_solve(c, X[train_idx].T @ y[train_idx])
        return X @ w

    Xk = kmer_feat(k_sel)
    Xp = pad_feat()
    my_kmer = ridge(Xk, a_k)
    my_padded = ridge(Xp, a_p)
    frozen_scores = np.load(ROOT / "derived/scores.npz", allow_pickle=True)
    dk = float(np.max(np.abs(my_kmer - frozen_scores["kmer"])))
    dp = float(np.max(np.abs(my_padded - frozen_scores["padded"])))
    check("kmer_scores_maxdiff<1e-8", dk < 1e-8, f"{dk:.3e}")
    check("padded_scores_maxdiff<1e-8", dp < 1e-8, f"{dp:.3e}")
    check("kmer_round9_identical", bool(np.all(np.round(my_kmer, 9) == np.round(frozen_scores["kmer"], 9))))
    check("padded_round9_identical", bool(np.all(np.round(my_padded, 9) == np.round(frozen_scores["padded"], 9))))

    # ---- independent pure-Python sorted-key selection
    def select(lab, sc, ids, perms):
        nn = len(lab)
        oracle = min(range(nn), key=lambda i: (-lab[i], ids[i], i))
        ov = lab[oracle]
        eff = np.empty(len(perms)); rr = np.empty(len(perms)); br = np.empty(len(perms))
        sel = np.empty(len(perms), dtype=int)
        for s, pm in enumerate(perms):
            prefix = pm[:CAP]
            chosen = min(prefix, key=lambda i: (-sc[i], ids[i], i))
            sel[s] = chosen
            rr[s] = ov - lab[pm[0]]
            br[s] = ov - lab[chosen]
            eff[s] = br[s] - rr[s]
        return eff, rr, br, sel

    def perms_for(nn):
        return [np.random.default_rng(s).permutation(nn) for s in SEEDS]

    lab = y[test_ins]
    ids = [seqs[i] for i in test_ins]
    s9k = np.round(my_kmer[test_ins], 9)
    s9p = np.round(my_padded[test_ins], 9)
    perms = perms_for(len(lab))
    base = np.load(ROOT / "results/base_effects.npz", allow_pickle=True)
    for name, sc in [("kmer", s9k), ("padded", s9p)]:
        eff, rr, br, sel = select(lab, sc, ids, perms)
        de = float(np.max(np.abs(eff - base[f"eff_{name}_ridge" if name == "kmer" else "eff_padded_onehot"])))
        check(f"base_eff_{name}_maxdiff0", de == 0.0, f"{de:.3e}")
    # use frozen raw scores for downstream bootstrap to isolate selection independence
    raw_k = frozen_scores["kmer"][test_ins]
    raw_p = frozen_scores["padded"][test_ins]
    s9k = np.round(raw_k, 9); s9p = np.round(raw_p, 9)

    # ---- full bootstrap recompute (matching frozen RNG protocol)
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
        for name, sc, store in [("kmer", s9k, boot_k), ("padded", s9p, boot_p)]:
            bsc = np.round(sc[indices], 9)
            eff, rr, br, _ = select(blab, bsc, bids, bperms)
            store[b, 0] = eff.mean(); store[b, 1] = rr.mean(); store[b, 2] = br.mean()
        if (b + 1) % 1000 == 0:
            print(f"r2 bootstrap {b+1}/{REPS}", flush=True)
    frozen_boot = np.load(ROOT / "results/boot.npz")
    for name, mine in [("kmer_ridge", boot_k), ("padded_onehot", boot_p)]:
        d = float(np.max(np.abs(mine - frozen_boot[f"boot_{name}"])))
        check(f"boot_{name}_maxdiff0", d == 0.0, f"{d:.3e}")

    # ---- summary stats recompute
    def ci_p(delta):
        ci = [float(x) for x in np.percentile(delta, [2.5, 97.5])]
        p = min(1.0, 2 * min(((delta >= 0).sum() + 1) / (REPS + 1), ((delta <= 0).sum() + 1) / (REPS + 1)))
        return ci, p
    for name in ["kmer_ridge", "padded_onehot"]:
        ci, p = ci_p(frozen_boot[f"boot_{name}"][:, 0])
        arm = summary["arms"][name]
        check(f"ci_{name}", abs(ci[0] - arm["ci95"][0]) < 1e-9 and abs(ci[1] - arm["ci95"][1]) < 1e-9, f"{ci}")
        check(f"p_{name}", abs(p - arm["p_two_sided_sign"]) < 1e-12, f"{p}")
        check(f"sig_{name}", arm["significant_benefit"] == (ci[1] < 0 and p < 0.05))
    check("S1_true", summary["success_rules"]["S1_primary_powered_material"] is True)
    check("S2_true", summary["success_rules"]["S2_gate_selects_better"] is True)

    # ---- gate recompute (dev)
    ids_dev = [seqs[i] for i in dev_ins]
    perms_dev = perms_for(len(dev_ins))
    k9d = np.round(raw_k_dev := frozen_scores["kmer"][dev_ins], 9)
    p9d = np.round(frozen_scores["padded"][dev_ins], 9)
    yd = y[dev_ins]
    eff_kd, rr_kd, br_kd, _ = select(yd, k9d, ids_dev, perms_dev)
    eff_pd, rr_pd, br_pd, _ = select(yd, p9d, ids_dev, perms_dev)
    check("gate_kmer_dev_regret", abs(float(br_kd.mean()) - gate["kmer_ridge"]["bon16_regret"]) < 1e-9)
    check("gate_padded_dev_regret", abs(float(br_pd.mean()) - gate["padded_onehot"]["bon16_regret"]) < 1e-9)
    check("gate_decision", gate["decision"] == "padded_onehot" and gate["rule"] == "two_condition_fallback")
    check("gate_before_test", gate["written_before_test"] is True)

    # ---- perturbation guard recompute
    def jit(ids_, eps):
        return np.array([(int(hashlib.sha256(("ogden-ins-v2-perturb:" + s).encode()).hexdigest()[:16], 16) / 2**64 - 0.5) * eps for s in ids_])
    for name, raw in [("kmer_ridge", raw_k), ("padded_onehot", raw_p)]:
        for eps in (1e-10, 1e-12):
            j = raw + jit(ids, eps)
            eff, rr, br, _ = select(lab, j, ids, perms)
            rel = 100.0 * (rr.mean() - br.mean()) / rr.mean()
            check(f"pert_{name}_eps{eps:g}", abs(rel - summary["arms"][name]["relative_regret_reduction_pct"]) < 1e-9, f"{rel}")

    # ---- CNN anchor
    cnn = json.loads((ROOT / "results/cnn_anchor.json").read_text())
    check("cnn_anchor_delta0", cnn["abs_deviation_delta"] == 0.0 and cnn["abs_deviation_rel"] == 0.0)
    frozen_p1b = json.loads((OGDEN / "results/summary.json").read_text())["primary_cap16"]
    check("cnn_anchor_matches_frozen", cnn["bon_minus_random_regret"] == frozen_p1b["bon_minus_random_regret"])

    # ---- manifest after
    ma = json.loads((ROOT / "results/input_manifest_after.json").read_text())
    check("manifest_protocol", ma["protocol_sha256"] == rec)
    check("manifest_scores", ma["scores_sha256"] == sha(ROOT / "derived/scores.npz"))
    check("manifest_gate", ma["gate_audit_sha256"] == sha(ROOT / "audit/gate_audit.json"))

    n_fail = sum(1 for c in CHECKS if not c["pass"])
    out = {"round": 2, "implementation": "remote independent (scipy Cholesky + pure-Python sorted-key + full bootstrap)",
           "n_checks": len(CHECKS), "n_fail": n_fail, "checks": CHECKS}
    (ROOT / "verification").mkdir(exist_ok=True)
    (ROOT / "verification/round2_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(f"ROUND2 {len(CHECKS)} checks, {n_fail} failures")


if __name__ == "__main__":
    main()