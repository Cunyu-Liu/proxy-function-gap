#!/usr/bin/env python3
"""Round-3 local (macOS) third-implementation verification of the eTIS quasi-prospective run.

Third paths: pure-Python eligibility/split rebuild; scipy OpenBLAS (dgemm + cho_factor)
ridge refit (numpy links Apple Accelerate locally, unreliable for large matmul);
pandas stable-sort selection; exact integer conformal ceil; searchsorted quantile;
keyed jitter recompute; freeze hash chain; disclosure semantic guards.
Run: /usr/bin/python3 verify_etis_round3.py <staging_dir>
"""
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.linalg import blas, cho_factor, cho_solve

STAGING = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".pool_staging/etis_staging/round3")
SEEDS = list(range(20261201, 20261401))
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append({"name": name, "ok": bool(ok), "detail": str(detail)})
    if not ok:
        print(f"FAIL {name}: {detail}", flush=True)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def kmer_features(sequence):
    values = np.zeros(259, dtype=np.float64)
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


def pandas_order(labels_or_scores, ids, descending=True):
    df = pd.DataFrame({"v": labels_or_scores, "id": ids, "row": np.arange(len(ids))})
    return df.sort_values(["v", "id", "row"], ascending=[not descending, True, True], kind="mergesort")["row"].to_numpy()


def pandas_regrets(labels, scores, ids, seeds):
    order = pandas_order(labels, ids)
    ov = labels[order[0]]
    out = []
    for s in seeds:
        perm = np.random.default_rng(s).permutation(len(labels))
        cands = perm[:16]
        if scores is None:
            idx = int(cands[0])
        else:
            sub = pd.DataFrame({"v": scores[cands], "id": [ids[i] for i in cands], "row": cands})
            idx = int(sub.sort_values(["v", "id", "row"], ascending=[False, True, True], kind="mergesort")["row"].iloc[0])
        out.append(ov - labels[idx])
    return np.asarray(out)


def searchsorted_quantile(sorted_arr, q):
    n = len(sorted_arr)
    h = (n - 1) * q
    lo = int(math.floor(h))
    hi = min(lo + 1, n - 1)
    return float(sorted_arr[lo] + (h - lo) * (sorted_arr[hi] - sorted_arr[lo]))


def main():
    protocol = json.loads((STAGING / "etis_frozen_protocol.json").read_text())
    summary = json.loads((STAGING / "summary.json").read_text())
    gate = json.loads((STAGING / "gate_audit.json").read_text())
    ctc = json.loads((STAGING / "ctc_audit.json").read_text())
    z = np.load(STAGING / "scores_all.npz")
    boot = np.load(STAGING / "etis_boot.npz")
    # 1. freeze chain
    digest = sha256(STAGING / "etis_frozen_protocol.json")
    check("freeze_chain", digest == (STAGING / "etis_protocol_sha256.txt").read_text().strip()
          == summary["protocol_sha256"], digest)
    # 2. pure-Python eligibility / split rebuild
    raw = pd.read_csv(STAGING / "GSE324577_RiboScan_HEK_library1_processed_data.txt.gz", sep="\t", float_precision="round_trip")
    keep = []
    for i, row in raw.iterrows():
        seq = row["Sequence"]
        if seq[-20:-17] == "ATG" and len(seq) - 20 >= 50 and not math.isnan(row["mean"]):
            keep.append(i)
    check("eligible_n", len(keep) == 7319, len(keep))
    seqs = raw.Sequence.to_numpy()[keep]
    labels = raw["mean"].to_numpy(dtype=float)[keep]
    clusters = [s[-50:] for s in seqs]
    keys = sorted(set(clusters), key=lambda t: hashlib.sha256(("etis20261201:" + t).encode()).hexdigest())
    tr, dv = int(0.6 * len(keys)), int(0.2 * len(keys))
    kidx = {k: i for i, k in enumerate(keys)}
    split = np.array(["train" if kidx[c] < tr else ("dev" if kidx[c] < tr + dv else "test") for c in clusters])
    check("split_match", np.array_equal(split, z["split"]))
    check("label_match", np.array_equal(labels, z["label"]))
    check("id_match", np.array_equal(seqs, z["id"]))
    # 3. ridge refit via scipy OpenBLAS
    feats = np.stack([kmer_features(s) for s in seqs])
    train_m = split == "train"
    tr_clusters = sorted(set(clusters[i] for i in np.flatnonzero(train_m)),
                         key=lambda t: hashlib.sha256(f"etis-alpha:{t}".encode()).hexdigest())
    cut = int(0.8 * len(tr_clusters))
    fit_set = set(tr_clusters[:cut])
    fit_m = np.array([train_m[i] and clusters[i] in fit_set for i in range(len(seqs))])
    val_m = train_m & ~fit_m
    Xf = np.asfortranarray(feats[fit_m])
    yf = labels[fit_m]
    best_alpha, best_mse = None, float("inf")
    for alpha in [0.1, 1.0, 10.0, 100.0, 1000.0]:
        gram = blas.dgemm(1.0, Xf, Xf, trans_a=True) + alpha * np.eye(259)
        w = cho_solve(cho_factor(gram), blas.dgemv(1.0, Xf, yf, trans=True))
        pred = blas.dgemv(1.0, np.asfortranarray(feats[val_m]), w)
        mse = float(np.mean((pred - labels[val_m]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    Xt = np.asfortranarray(feats[train_m])
    gram = blas.dgemm(1.0, Xt, Xt, trans_a=True) + best_alpha * np.eye(259)
    w = cho_solve(cho_factor(gram), blas.dgemv(1.0, Xt, labels[train_m], trans=True))
    ridge3 = blas.dgemv(1.0, np.asfortranarray(feats), w)
    ridge_audit = json.loads((STAGING / "ridge_audit.json").read_text())
    check("ridge_alpha", best_alpha == ridge_audit["selected_alpha"])
    rdiff = float(np.abs(ridge3 - z["s_ridge_raw"]).max())
    check("ridge_openblas_maxdiff_lt_1e-8", rdiff < 1e-8, rdiff)
    # 4. pandas-sort test point estimates (third selection path)
    test_m = split == "test"
    tl = labels[test_m]
    tids = seqs[test_m].tolist()
    tcnn = np.round(z["s_cnn_raw"][test_m], 9)
    tridge = np.round(z["s_ridge_raw"][test_m], 9)
    regs = {"blind_frozen_bon": pandas_regrets(tl, tcnn, tids, SEEDS),
            "ridge_bon": pandas_regrets(tl, tridge, tids, SEEDS),
            "random_n": pandas_regrets(tl, None, tids, SEEDS)}
    sel = gate["selected_arm"]
    regs["rgs"] = regs["blind_frozen_bon"] if sel == "cnn" else regs["ridge_bon"]
    reg_map = {"blind_frozen_bon": "reg_cnn", "ridge_bon": "reg_ridge", "random_n": "reg_random", "rgs": "reg_rgs"}
    boot_map = {"blind_frozen_bon": "boot_cnn", "ridge_bon": "boot_ridge", "random_n": "boot_random", "rgs": "boot_rgs"}
    for arm in regs:
        check(f"perseed_{arm}", np.array_equal(regs[arm], boot[reg_map[arm]]))
        check(f"mean_{arm}", abs(regs[arm].mean() - summary["arms"][arm]["mean_regret"]) < 1e-9)
    random_mean = regs["random_n"].mean()
    for arm in regs:
        rel = 100.0 * (random_mean - regs[arm].mean()) / random_mean
        check(f"rel_{arm}", abs(rel - summary["arms"][arm]["relative_regret_reduction_pct"]) < 1e-9)
        sb = np.sort(boot[boot_map[arm]])
        ci = [searchsorted_quantile(sb, 0.025), searchsorted_quantile(sb, 0.975)]
        fci = summary["arms"][arm]["regret_ci95"]
        check(f"ci_{arm}", abs(ci[0] - fci[0]) < 1e-9 and abs(ci[1] - fci[1]) < 1e-9, (ci, fci))
    for cname, (a, b) in {"blind_frozen_minus_random": ("random_n", "blind_frozen_bon"),
                          "rgs_minus_random": ("random_n", "rgs"),
                          "ridge_minus_random": ("random_n", "ridge_bon"),
                          "rgs_minus_blind_frozen": ("blind_frozen_bon", "rgs"),
                          "blind_frozen_minus_ridge": ("ridge_bon", "blind_frozen_bon")}.items():
        dist = boot[boot_map[b]] - boot[boot_map[a]]
        sb = np.sort(dist)
        ci = [searchsorted_quantile(sb, 0.025), searchsorted_quantile(sb, 0.975)]
        p = min(1.0, 2 * min(((dist >= 0).sum() + 1) / (len(dist) + 1), ((dist <= 0).sum() + 1) / (len(dist) + 1)))
        fz = summary["contrasts"][cname]
        check(f"contrast_delta_{cname}", abs((regs[b].mean() - regs[a].mean()) - fz["delta"]) < 1e-9)
        check(f"contrast_ci_{cname}", abs(ci[0] - fz["ci95"][0]) < 1e-9 and abs(ci[1] - fz["ci95"][1]) < 1e-9)
        check(f"contrast_p_{cname}", p == fz["p_two_sided_sign"])
        check(f"contrast_sig_{cname}", bool((ci[1] < 0 or ci[0] > 0) and p < 0.05) == fz["significant"])
    # 5. CTC exact integer ceil + pandas ranks (dev)
    dev_m = split == "dev"
    dl = labels[dev_m]
    dids = seqs[dev_m].tolist()
    n_dev = len(dl)
    k = max(3, math.ceil(0.1 * n_dev))
    m = min(k, n_dev)
    q_int = (19 * (m + 1) + 19) // 20
    check("ctc_q_integer", q_int == ctc["cnn"]["q"] == ctc["ridge"]["q"])
    elite = pandas_order(dl, dids)[:m]
    for arm, raw in [("cnn", z["s_cnn_raw"][dev_m]), ("ridge", z["s_ridge_raw"][dev_m])]:
        s9 = np.round(raw, 9)
        order = pandas_order(s9, dids)
        rank = np.empty(n_dev, dtype=int)
        rank[order] = np.arange(1, n_dev + 1)
        er = sorted(rank[elite].tolist())
        t = er[q_int - 1] if q_int <= m else None
        check(f"ctc_t_{arm}", t == ctc[arm]["t"], (t, ctc[arm]["t"]))
        _, counts = np.unique(s9, return_counts=True)
        check(f"deg_{arm}", bool(counts.max() / n_dev >= 0.5) == gate["degeneracy"][arm]["degenerate"])
    # 6. jitter point sensitivity recompute
    for name, raw in [("cnn", z["s_cnn_raw"][test_m]), ("ridge", z["s_ridge_raw"][test_m])]:
        for eps in [1e-10, 1e-12]:
            u = np.array([int(hashlib.sha256(f"etis-jitter:{i}".encode()).hexdigest()[:16], 16) / 2**64 for i in tids])
            m_reg = pandas_regrets(tl, raw + u * eps, tids, SEEDS).mean()
            rel = 100.0 * (random_mean - m_reg) / random_mean
            fz = summary["jitter_point_sensitivity"][name][f"rel_pct_jitter_{eps:g}"]
            check(f"jitter_{name}_{eps:g}", abs(rel - fz) < 1e-9, (rel, fz))
    # 7. manifest invariance (local copies) + semantics
    manifest = json.loads((STAGING / "input_manifest.json").read_text())
    check("raw_hash_local", sha256(STAGING / "GSE324577_RiboScan_HEK_library1_processed_data.txt.gz") == manifest["raw_table"]["sha256"])
    check("endpoint_TIE", "TIE" in summary["endpoint_semantics"] and "NOT MRL" in summary["endpoint_semantics"])
    check("not_blind", "NOT a blind test" in summary["quasi_prospective_note"])
    check("family", "SAME translation-initiation endpoint family" in summary["family_disclosure"])
    check("n_test", summary["n_test"] == 1392 and int(test_m.sum()) == 1392)
    check("gate_before_test", gate["recorded_before_test_evaluation"] is True)
    # 8. round2 cross-check
    r2 = json.loads((STAGING / "round2_results.json").read_text())
    check("round2_pass", r2["status"] == "PASS" and r2["n_fail"] == 0, r2["n_fail"])
    n_fail = sum(1 for c in CHECKS if not c["ok"])
    result = {"round": 3, "n_checks": len(CHECKS), "n_fail": n_fail,
              "status": "PASS" if n_fail == 0 else "FAIL", "checks": CHECKS}
    out = STAGING / "round3_results.json"
    out.write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps({"round": 3, "n_checks": len(CHECKS), "n_fail": n_fail, "status": result["status"]}, indent=1))
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())