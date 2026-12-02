#!/usr/bin/env python3
"""Round-3 local macOS third-path verification of the analysis-prospective first evaluation.

Third independent implementations: pure-Python csv eligibility/split rebuild; scipy OpenBLAS
(dgemm + cho_factor) ridge refit avoiding Apple Accelerate; log-RECURRENCE hypergeom sf
(neither scipy.stats.hypergeom nor comb summation); itertools.groupby average-rank Spearman;
pandas stable-sort BoN selection; searchsorted linear-interpolation percentile; pandas
round_trip TSV serialization as a third numeric path for contrasts; keyed jitter recompute;
Fraction CTC; frozen hash chain; disclosure semantic guards.
"""
import csv
import gzip
import hashlib
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import blas, cho_factor, cho_solve

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RAW_DIR = HERE.parent / "etis_staging" / "data"
HEK_FILE = "GSE324577_RiboScan_HEK_library4-sublibrary1_processed_data.txt.gz"
CHO_FILE = "GSE324577_RiboScan_CHO_library4-sublibrary1_processed_data.txt.gz"
PROTO_SHA = "cec621f94941426aaa30dd577e89e0add4e3392bd97895da1aea8dcdbfb183c0"
SEEDS = list(range(20261202, 20261402))
SPLIT_SALT = "prospective-firsteval-20261202:"
ALPHA_SALT = "prospective-alpha-20261202:"
JITTER_SALT = "prospective-jitter-20261202:"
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


def hg_sf_recurrence(hits, N, K, n):
    """P(X>=hits) via pmf(0) from lgamma + forward recurrence, fsum tail. No comb, no scipy.stats."""
    lg = math.lgamma
    log_p0 = (lg(N - K + 1) - lg(n + 1) - lg(N - K - n + 1)) - (lg(N + 1) - lg(n + 1) - lg(N - n + 1))
    p = math.exp(log_p0)
    terms = []
    x = 0
    while x <= min(K, n):
        if x >= hits:
            terms.append(p)
        if x == min(K, n):
            break
        p *= ((K - x) * (n - x)) / ((x + 1) * (N - K - n + x + 1))
        x += 1
    return math.fsum(terms)


def groupby_ranks(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    pos = 0
    for _, grp in itertools.groupby(order, key=lambda i: values[i]):
        idx = list(grp)
        r = pos + (len(idx) + 1) / 2.0
        for i in idx:
            ranks[i] = r
        pos += len(idx)
    return ranks


def pearson_fsum(a, b):
    ma = math.fsum(a) / len(a)
    mb = math.fsum(b) / len(b)
    cov = math.fsum((x - ma) * (y - mb) for x, y in zip(a, b))
    va = math.fsum((x - ma) ** 2 for x in a)
    vb = math.fsum((y - mb) ** 2 for y in b)
    return cov / math.sqrt(va * vb)


def spearman_groupby(y, s):
    return pearson_fsum(groupby_ranks(list(y)), groupby_ranks(list(s)))


def percentile_searchsorted(sorted_arr, q):
    n = len(sorted_arr)
    pos = (n - 1) * q
    lo = int(math.floor(pos))
    hi = min(lo + 1, n - 1)
    frac = pos - lo
    return float(sorted_arr[lo] + (sorted_arr[hi] - sorted_arr[lo]) * frac)


def pandas_bon_regrets(labels, scores9, ids, seeds):
    """Third selection path: pandas stable mergesort on (-score9, id, row)."""
    n = len(labels)
    df = pd.DataFrame({"row": np.arange(n), "id": ids, "label": labels,
                       "s": scores9 if scores9 is not None else np.zeros(n)})
    oracle_idx = df.sort_values(["label", "id", "row"], ascending=[False, True, True], kind="mergesort").iloc[0]["row"]
    ov = labels[int(oracle_idx)]
    out = []
    for seed in seeds:
        perm = np.random.default_rng(seed).permutation(n)
        sub = df.iloc[perm[:16]]
        if scores9 is None:
            chosen = int(sub.iloc[0]["row"])
        else:
            chosen = int(sub.sort_values(["s", "id", "row"], ascending=[False, True, True], kind="mergesort").iloc[0]["row"])
        out.append(ov - labels[chosen])
    return np.asarray(out)


def main():
    protocol = json.loads((HERE / "prospective_firsteval_frozen_protocol.json").read_text())
    check("local_protocol_sha", sha256(HERE / "prospective_firsteval_frozen_protocol.json") == PROTO_SHA)
    check("hek_raw_sha", sha256(RAW_DIR / HEK_FILE) == protocol["surface"]["file_sha256"])
    check("cho_raw_sha", sha256(RAW_DIR / CHO_FILE) == protocol["secondary_descriptive_caliber"]["file_sha256"])
    summary = json.loads((RES / "summary.json").read_text())
    gate = json.loads((RES / "gate_audit.json").read_text())
    ctc = json.loads((RES / "ctc_audit.json").read_text())
    check("summary_protocol_sha", summary["protocol_sha256"] == PROTO_SHA)
    z = np.load(RES / "scores_all.npz")
    boot = np.load(RES / "boot/prospective.npz")

    # 1. pure-Python csv eligibility + split rebuild
    rows = []
    with gzip.open(RAW_DIR / HEK_FILE, "rt") as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            rows.append(rec)
    check("raw_n", len(rows) == 5741, len(rows))
    seqs = [r["Sequence"] for r in rows]
    cnt = {}
    for s in seqs:
        cnt[s] = cnt.get(s, 0) + 1
    elig_idx = []
    for i, r in enumerate(rows):
        s = r["Sequence"]
        if s[-35:-32] != "ATG":
            continue
        if len(s) - 35 < 50:
            continue
        if cnt[s] > 1:
            continue
        v = r["mean GFP intensity"]
        if v in ("", "NA", "NaN", "nan"):
            continue
        elig_idx.append(i)
    check("eligible_n", len(elig_idx) == 4226 == summary["gate"]["n_dev"] + 2544 + summary["n_test"], len(elig_idx))
    e_seqs = [seqs[i] for i in elig_idx]
    e_labels = [float(rows[i]["mean GFP intensity"]) for i in elig_idx]
    clusters = [s[-50:] for s in e_seqs]
    keys = sorted(set(clusters), key=lambda t: hashlib.sha256((SPLIT_SALT + t).encode()).hexdigest())
    tr, dv = int(0.6 * len(keys)), int(0.2 * len(keys))
    key_split = {k: ("train" if i < tr else "dev" if i < tr + dv else "test") for i, k in enumerate(keys)}
    split_rows = [key_split[c] for c in clusters]
    check("id_order_match", e_seqs == z["id"].tolist())
    check("label_match", np.array_equal(np.asarray(e_labels), z["label"]))
    check("split_match", np.array_equal(np.asarray(split_rows), z["split"]))
    exp = protocol["surface"]["split"]["expected"]
    got = {"clusters_total": len(keys),
           "train_clusters": len({c for c, sp in zip(clusters, split_rows) if sp == "train"}),
           "dev_clusters": len({c for c, sp in zip(clusters, split_rows) if sp == "dev"}),
           "test_clusters": len({c for c, sp in zip(clusters, split_rows) if sp == "test"}),
           "train_rows": split_rows.count("train"), "dev_rows": split_rows.count("dev"),
           "test_rows": split_rows.count("test")}
    check("split_anchors", got == exp, (got, exp))

    # 2. ridge refit via scipy OpenBLAS dgemm + cho_factor (avoid Accelerate)
    feats = np.stack([kmer_features(s) for s in e_seqs])
    y = np.asarray(e_labels)
    train_m = np.asarray([sp == "train" for sp in split_rows])
    tr_clusters = sorted({c for c, sp in zip(clusters, split_rows) if sp == "train"},
                         key=lambda t: hashlib.sha256((ALPHA_SALT + t).encode()).hexdigest())
    cut = int(0.8 * len(tr_clusters))
    fit_set = set(tr_clusters[:cut])
    fit_m = train_m & np.asarray([c in fit_set for c in clusters])
    val_m = train_m & ~fit_m

    def gram_of(X):
        return blas.dgemm(1.0, X, X, trans_a=True)

    def solve_gram(X, yy, alpha):
        g = gram_of(X) + alpha * np.eye(X.shape[1])
        return cho_solve(cho_factor(g), blas.dgemv(1.0, X, yy, trans=True))

    best_alpha, best_mse = None, float("inf")
    for alpha in [0.1, 1.0, 10.0, 100.0, 1000.0]:
        w = solve_gram(feats[fit_m], y[fit_m], alpha)
        pred = blas.dgemv(1.0, feats[val_m], w)
        mse = float(np.mean((pred - y[val_m]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    ridge_audit = json.loads((RES / "ridge_audit.json").read_text())
    check("ridge_alpha", best_alpha == ridge_audit["selected_alpha"], (best_alpha, ridge_audit["selected_alpha"]))
    w = solve_gram(feats[train_m], y[train_m], best_alpha)
    ridge_local = blas.dgemv(1.0, feats, w)
    rdiff = float(np.abs(ridge_local - z["s_ridge_raw"]).max())
    check("ridge_refit_maxdiff_lt_1e-8", rdiff < 1e-8, rdiff)
    wz = np.load(HERE / "derived/ridge_weights.npz")
    check("ridge_weights_match", float(np.abs(w - wz["w"]).max()) < 1e-8)

    # 3. dev gate third path: log-recurrence hypergeom + groupby spearman
    dev_m = np.asarray([sp == "dev" for sp in split_rows])
    dl = y[dev_m]
    dids = [s for s, m in zip(e_seqs, dev_m) if m]
    n_dev = int(dev_m.sum())
    k = max(3, math.ceil(0.1 * n_dev))
    deg_py = {}
    for arm, key in [("cnn", "s_cnn_raw"), ("ridge", "s_ridge_raw")]:
        r9 = np.round(z[key][dev_m], 9)
        _, counts = np.unique(r9, return_counts=True)
        deg_py[arm] = bool(counts.max() / len(r9) >= 0.5)
        check(f"deg_{arm}", deg_py[arm] == gate["degeneracy"][arm]["degenerate"])
    n_tested = sum(1 for a in deg_py if not deg_py[a])
    alpha_arm = 0.05 / n_tested if n_tested else 0.05
    check("alpha_arm", abs(alpha_arm - gate["alpha_arm"]) < 1e-12)
    any_signal = False
    for arm, key in [("cnn", "s_cnn_raw"), ("ridge", "s_ridge_raw")]:
        st = gate["arm_dev_stats"][arm]
        if deg_py[arm]:
            check(f"{arm}_no_signal", st.get("signal") is False)
            continue
        raw = z[key][dev_m]
        s9 = np.round(raw, 9)
        # canonical: stable argsort on raw (pandas mergesort third path)
        order_c = pd.Series(-raw).sort_values(kind="mergesort").index.to_numpy()
        order_t = pd.Series(-dl).sort_values(kind="mergesort").index.to_numpy()
        hc = len(set(order_c[:k].tolist()) & set(order_t[:k].tolist()))
        order_g = sorted(range(n_dev), key=lambda i: (-s9[i], dids[i], i))
        order_gt = sorted(range(n_dev), key=lambda i: (-dl[i], dids[i], i))
        hg = len(set(order_g[:k]) & set(order_gt[:k]))
        check(f"hits_canonical_{arm}", hc == st["hits"], (hc, st["hits"]))
        check(f"hits_guard_{arm}", hg == st["hits_guard"], (hg, st["hits_guard"]))
        p = hg_sf_recurrence(hc, n_dev, k, k)
        pg = hg_sf_recurrence(hg, n_dev, k, k)
        check(f"p_canonical_{arm}", abs(p - st["p_canonical"]) < 1e-9 * max(1e-30, p) + 1e-15, (p, st["p_canonical"]))
        check(f"p_guard_{arm}", abs(pg - st["p_guard"]) < 1e-9 * max(1e-30, pg) + 1e-15, (pg, st["p_guard"]))
        r2 = 1.0 - math.fsum((a - b) ** 2 for a, b in zip(dl, raw)) / math.fsum((a - math.fsum(dl) / n_dev) ** 2 for a in dl)
        rho = spearman_groupby(dl, raw)
        check(f"r2_{arm}", abs(r2 - st["r2_raw"]) < 1e-8, (r2, st["r2_raw"]))
        check(f"rho_{arm}", abs(rho - st["rho"]) < 1e-8, (rho, st["rho"]))
        sig_recall = bool(math.comb(n_dev, k) >= 1.0 / alpha_arm and p < alpha_arm and pg < alpha_arm)
        sig_fit = bool(r2 >= 0.05 or rho * rho >= 0.05)
        check(f"signal_{arm}", bool(sig_recall or sig_fit) == st["signal"])
        any_signal = any_signal or sig_recall or sig_fit
    decision = "deploy" if any_signal else "abstain"
    check("decision", decision == gate["decision"], (decision, gate["decision"]))
    # v3.1 selection third path (pandas BON regrets on dev)
    dcnn9 = np.round(z["s_cnn_raw"][dev_m], 9)
    dridge9 = np.round(z["s_ridge_raw"][dev_m], 9)
    rec_c = len(set(sorted(range(n_dev), key=lambda i: (-dcnn9[i], dids[i], i))[:k])
                & set(sorted(range(n_dev), key=lambda i: (-dl[i], dids[i], i))[:k])) / k
    rec_r = len(set(sorted(range(n_dev), key=lambda i: (-dridge9[i], dids[i], i))[:k])
                & set(sorted(range(n_dev), key=lambda i: (-dl[i], dids[i], i))[:k])) / k
    reg_c = pandas_bon_regrets(dl, dcnn9, dids, SEEDS).mean()
    reg_r = pandas_bon_regrets(dl, dridge9, dids, SEEDS).mean()
    check("dev_recall_cnn", abs(rec_c - gate["dev_tail_recall_guard_caliber"]["cnn"]) < 1e-12)
    check("dev_recall_ridge", abs(rec_r - gate["dev_tail_recall_guard_caliber"]["ridge"]) < 1e-12)
    check("dev_regret_cnn", abs(reg_c - gate["dev_bon16_regret"]["cnn"]) < 1e-9, (reg_c, gate["dev_bon16_regret"]["cnn"]))
    check("dev_regret_ridge", abs(reg_r - gate["dev_bon16_regret"]["ridge"]) < 1e-9)
    dp, df_ = deg_py["cnn"], deg_py["ridge"]
    if dp and df_:
        trusts = False
    elif dp:
        trusts = False
    elif df_:
        trusts = True
    else:
        trusts = bool(rec_c > rec_r and reg_c < reg_r)
    check("v31_trusts", trusts == gate["v31_trusts_primary"])
    selected = ("cnn" if trusts else "ridge") if decision == "deploy" else "ridge"
    check("selected", selected == gate["selected_arm"] == summary["selected_arm"])

    # 4. CTC Fraction third path
    m = min(k, n_dev)
    q = math.ceil(Fraction(19 * (m + 1), 20))
    check("ctc_q", q == ctc["cnn"]["q"] == ctc["ridge"]["q"])
    elite = sorted(range(n_dev), key=lambda i: (-dl[i], dids[i], i))[:m]
    for arm, s9 in [("cnn", dcnn9), ("ridge", dridge9)]:
        order = sorted(range(n_dev), key=lambda i: (-s9[i], dids[i], i))
        rank = {i: r + 1 for r, i in enumerate(order)}
        er = sorted(rank[i] for i in elite)
        t = er[q - 1] if q <= m else None
        check(f"ctc_t_{arm}", t == ctc[arm]["t"], (t, ctc[arm]["t"]))
    tp, tf = ctc["cnn"]["t"], ctc["ridge"]["t"]
    check("ctc_trust", ((tp is not None) and (tf is None or tp <= tf)) == ctc["trusts_primary"])
    t_sel = ctc[selected]["t"]
    if t_sel is not None:
        check("ctc_prefix", math.ceil(Fraction(t_sel, n_dev) * summary["n_test"]) == summary["ctc_deployment_prefix_rescaled"])

    # 5. test points via pandas stable-sort BoN (third selection path)
    test_m = np.asarray([sp == "test" for sp in split_rows])
    tl = y[test_m]
    tids = [s for s, mm in zip(e_seqs, test_m) if mm]
    tcnn9 = np.round(z["s_cnn_raw"][test_m], 9)
    tridge9 = np.round(z["s_ridge_raw"][test_m], 9)
    regs = {"cnn": pandas_bon_regrets(tl, tcnn9, tids, SEEDS),
            "ridge": pandas_bon_regrets(tl, tridge9, tids, SEEDS),
            "random_n": pandas_bon_regrets(tl, None, tids, SEEDS)}
    regs["gated"] = regs["cnn"] if selected == "cnn" else regs["ridge"]
    reg_map = {"cnn": "reg_cnn", "ridge": "reg_ridge", "random_n": "reg_random", "gated": "reg_gated"}
    boot_map = {"cnn": "boot_cnn", "ridge": "boot_ridge", "random_n": "boot_random", "gated": "boot_gated"}
    for arm in regs:
        check(f"perseed_{arm}", np.array_equal(regs[arm], boot[reg_map[arm]]))
        check(f"mean_{arm}", abs(regs[arm].mean() - summary["arms"][arm]["mean_regret"]) < 1e-9)
    random_mean = regs["random_n"].mean()
    for arm in regs:
        rel = 100.0 * (random_mean - regs[arm].mean()) / random_mean
        check(f"rel_{arm}", abs(rel - summary["arms"][arm]["relative_regret_reduction_pct"]) < 1e-9)
        sb = np.sort(boot[boot_map[arm]])
        ci = [percentile_searchsorted(sb, 0.025), percentile_searchsorted(sb, 0.975)]
        fci = summary["arms"][arm]["regret_ci95"]
        check(f"ci_{arm}", abs(ci[0] - fci[0]) < 1e-9 and abs(ci[1] - fci[1]) < 1e-9, (ci, fci))

    # 6. contrasts + round_trip TSV third numeric path
    tmp = HERE / "_r3_tmp"
    tmp.mkdir(exist_ok=True)
    contrast_pairs = {"cnn_minus_random": ("cnn", "random_n"),
                      "ridge_minus_random": ("ridge", "random_n"),
                      "gated_minus_random": ("gated", "random_n"),
                      "gated_minus_cnn": ("gated", "cnn"),
                      "cnn_minus_ridge": ("cnn", "ridge")}
    for cname, (a, b) in contrast_pairs.items():
        dist = boot[boot_map[a]] - boot[boot_map[b]]
        sb = np.sort(dist)
        ci = [percentile_searchsorted(sb, 0.025), percentile_searchsorted(sb, 0.975)]
        p = min(1.0, 2 * min((int((dist >= 0).sum()) + 1) / (len(dist) + 1),
                             (int((dist <= 0).sum()) + 1) / (len(dist) + 1)))
        fz = summary["contrasts"][cname]
        check(f"delta_{cname}", abs((regs[a].mean() - regs[b].mean()) - fz["delta"]) < 1e-9)
        check(f"ci_{cname}", abs(ci[0] - fz["ci95"][0]) < 1e-9 and abs(ci[1] - fz["ci95"][1]) < 1e-9)
        check(f"p_{cname}", p == fz["p_two_sided_sign"], (p, fz["p_two_sided_sign"]))
        # round_trip serialization path
        tsv = tmp / f"{cname}.tsv"
        pd.DataFrame({"a": boot[boot_map[a]], "b": boot[boot_map[b]]}).to_csv(tsv, sep="\t", index=False)
        rt = pd.read_csv(tsv, sep="\t", float_precision="round_trip")
        d2 = rt["a"].to_numpy() - rt["b"].to_numpy()
        s2 = np.sort(d2)
        ci2 = [percentile_searchsorted(s2, 0.025), percentile_searchsorted(s2, 0.975)]
        p2 = min(1.0, 2 * min((int((d2 >= 0).sum()) + 1) / (len(d2) + 1),
                              (int((d2 <= 0).sum()) + 1) / (len(d2) + 1)))
        check(f"roundtrip_ci_{cname}", abs(ci2[0] - fz["ci95"][0]) < 1e-9 and abs(ci2[1] - fz["ci95"][1]) < 1e-9)
        check(f"roundtrip_p_{cname}", p2 == fz["p_two_sided_sign"])

    # 7. jitter third path
    for arm, key in [("cnn", "s_cnn_raw"), ("ridge", "s_ridge_raw")]:
        raw = z[key][test_m]
        for eps in [1e-10, 1e-12]:
            u = np.array([int(hashlib.sha256((JITTER_SALT + i).encode()).hexdigest()[:16], 16) / 2**64 for i in tids])
            pert = raw + u * eps
            mj = pandas_bon_regrets(tl, pert, tids, SEEDS).mean()
            relj = 100.0 * (random_mean - mj) / random_mean
            fz = summary["jitter_point_sensitivity"][arm][f"rel_pct_jitter_{eps:g}"]
            check(f"jitter_{arm}_{eps:g}", abs(relj - fz) < 1e-8, (relj, fz))

    # 8. CHO secondary ridge path + shared counts (CNN re-inference covered by R2 GPU)
    sec = json.loads((RES / "secondary_cho.json").read_text())
    crows = []
    with gzip.open(RAW_DIR / CHO_FILE, "rt") as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            crows.append(rec)
    celig = [r for r in crows if r["Sequence"][-35:-32] == "ATG" and len(r["Sequence"]) - 35 >= 50
             and r["mean GFP intensity"] not in ("", "NA", "NaN", "nan")]
    check("cho_n", len(celig) == sec["n_eligible"] == 2997)
    cfeats = np.stack([kmer_features(r["Sequence"]) for r in celig])
    cridge = blas.dgemv(1.0, cfeats, wz["w"])
    clabels = np.asarray([float(r["mean GFP intensity"]) for r in celig])
    check("cho_ridge_spearman", abs(spearman_groupby(clabels, cridge) - sec["ridge_hek_trainonly"]["spearman_all"]) < 1e-8)
    shared = {r["Sequence"] for r in celig} & set(e_seqs)
    check("cho_shared", len(shared) == sec["n_shared_with_hek_eligible"], (len(shared), sec["n_shared_with_hek_eligible"]))
    check("P4", bool(np.sign(sec["cnn"]["spearman_all"]) == np.sign(summary["arms"]["cnn"]["global_spearman"]))
          == sec["P4_same_sign_as_hek_test_cnn"])

    # 9. boundary diagnosis third path
    bd = json.loads((RES / "boundary_diagnosis.json").read_text())
    uplen = np.asarray([len(s) - 35 for s in tids])
    bins = {}
    for i, L in enumerate(uplen):
        bins.setdefault(f"{(L // 10) * 10}-{(L // 10) * 10 + 9}", []).append(i)
    grand = tl.mean()
    ssb = math.fsum(len(v) * (tl[np.asarray(v)].mean() - grand) ** 2 for v in bins.values())
    sst = math.fsum((a - grand) ** 2 for a in tl)
    check("eta2_length", abs(ssb / sst - bd["eta2_upstream_length_bin"]) < 1e-8)
    suff = {}
    for i, s in enumerate(tids):
        suff.setdefault(s[-50:], []).append(i)
    ssb2 = math.fsum(len(v) * (tl[np.asarray(v)].mean() - grand) ** 2 for v in suff.values())
    check("eta2_suffix50", abs(ssb2 / sst - bd["eta2_suffix50"]) < 1e-8)
    bands = np.floor(tl / 10.0) * 10
    vals, cnts = np.unique(bands, return_counts=True)
    modal = float(vals[cnts.argmax()])
    check("modal_band", modal == bd["modal_10unit_band"])
    check("modal_frac", abs(float(((tl >= modal) & (tl < modal + 10)).mean()) - bd["modal_band_fraction"]) < 1e-12)
    check("cnn_spearman_test", abs(spearman_groupby(tl, z["s_cnn_raw"][test_m]) - bd["cnn_spearman_test"]) < 1e-8)
    check("ridge_spearman_test", abs(spearman_groupby(tl, z["s_ridge_raw"][test_m]) - bd["ridge_spearman_test"]) < 1e-8)

    # 10. disclosure / semantics guards
    pd_ = summary["prospective_disclosure"]
    check("analysis_prospective", "analysis-prospective" in pd_["analysis_prospective_definition"])
    check("not_publication_prospective", "NOT publication-prospective" in pd_["not_publication_prospective"])
    check("prior_download", "DOWNLOADED on 2026-12-01" in pd_["not_publication_prospective"])
    check("family", "same translation-initiation endpoint family" in pd_["family_disclosure"].lower())
    check("TIE_not_MRL", "TIE" in summary["endpoint_semantics"] and "NOT MRL" in summary["endpoint_semantics"])
    check("cho_non_indep", "NOT independent" in pd_["cho_secondary_non_independence"])
    check("anchor_internal", "internal" in pd_["material_threshold_anchor"])
    check("gate_before_test", gate["recorded_before_test_evaluation"] is True)
    check("negative_retained", summary["negative_results_retained"] is True)
    check("n_test_822", summary["n_test"] == 822)
    check("selftest_pass", summary["selection_selftest"].startswith("PASS"))
    check("input_manifest_after", json.loads((RES / "input_manifest_after.json").read_text())["input_manifest_invariance"] == "PASS")

    n_fail = sum(1 for c in CHECKS if not c["ok"])
    result = {"round": 3, "n_checks": len(CHECKS), "n_fail": n_fail,
              "status": "PASS" if n_fail == 0 else "FAIL", "checks": CHECKS}
    (RES / "round3_results.json").write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps({"round": 3, "n_checks": len(CHECKS), "n_fail": n_fail, "status": result["status"]}, indent=1), flush=True)
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())