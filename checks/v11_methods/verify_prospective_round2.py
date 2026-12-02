#!/usr/bin/env python3
"""Round-2 independent verification of the analysis-prospective first evaluation (remote).

Independent implementations: pandas eligibility/split rebuild (duplicate-exclusion cascade);
GPU re-inference with a different batch size; scipy cho_factor ridge refit; pure-Python
sorted-key selection for dev gate / CTC / test points; integer-comb exact hypergeom sf +
lgamma logsumexp double path; fractions.Fraction exact conformal quantile; manual
linear-interpolation quantile for bootstrap CIs. No import of the runner.
"""
import hashlib
import json
import math
import os
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.linalg import cho_factor, cho_solve

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_prospective_firsteval_v1"
DATA = TEAMS / "paper1_etis_quasiprospective_v1/data"
WEIGHTS = TEAMS / "fresh_proxy_cnn_v2/training/formal_run1_retry1"
SEEDS = list(range(20261202, 20261402))
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
SPLIT_SALT = "prospective-firsteval-20261202:"
ALPHA_SALT = "prospective-alpha-20261202:"
JITTER_SALT = "prospective-jitter-20261202:"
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


def py_oracle(labels, ids):
    return max(range(len(labels)), key=lambda i: (labels[i], [-ord(c) for c in ids[i]], -i))


def py_choose(cands, scores, ids):
    if scores is None:
        return int(cands[0])
    return min(cands, key=lambda i: (-scores[i], ids[i], int(i)))


def py_regrets(labels, scores, ids, seeds):
    ov = labels[py_oracle(labels, ids)]
    out = []
    for s in seeds:
        order = np.random.default_rng(s).permutation(len(labels))
        idx = py_choose(order[:16].tolist(), scores, ids)
        out.append(ov - labels[idx])
    return np.asarray(out)


def py_recall_guard(labels, scores9, ids):
    n = len(labels)
    k = max(3, math.ceil(0.1 * n))
    pt = set(sorted(range(n), key=lambda i: (-scores9[i], ids[i], i))[:k])
    tt = set(sorted(range(n), key=lambda i: (-labels[i], ids[i], i))[:k])
    return len(pt & tt), k


def py_recall_canonical(labels, raw):
    n = len(labels)
    k = max(3, math.ceil(0.1 * n))
    pt = set(sorted(range(n), key=lambda i: (-raw[i], i))[:k])
    tt = set(sorted(range(n), key=lambda i: (-labels[i], i))[:k])
    return len(pt & tt), k


def hg_sf_comb(hits_minus_1, N, K, n):
    """P(X >= hits) = sum_{x=hits}^{min(K,n)} C(K,x)C(N-K,n-x)/C(N,n), integer comb."""
    hits = hits_minus_1 + 1
    total = math.comb(N, n)
    num = sum(math.comb(K, x) * math.comb(N - K, n - x) for x in range(hits, min(K, n) + 1))
    return num / total


def hg_sf_lgamma(hits_minus_1, N, K, n):
    """Same sf via lgamma logsumexp (independent numeric path)."""
    hits = hits_minus_1 + 1
    lg = math.lgamma
    def lcomb(a, b):
        return lg(a + 1) - lg(b + 1) - lg(a - b + 1)
    logtotal = lcomb(N, n)
    terms = [lcomb(K, x) + lcomb(N - K, n - x) - logtotal for x in range(hits, min(K, n) + 1)]
    mx = max(terms)
    return math.exp(mx) * math.fsum(math.exp(t - mx) for t in terms)


def avg_ranks(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        r = (i + j) / 2.0 + 1.0
        for t in range(i, j + 1):
            ranks[order[t]] = r
        i = j + 1
    return ranks


def pearson(a, b):
    ma, mb = math.fsum(a) / len(a), math.fsum(b) / len(b)
    cov = math.fsum((x - ma) * (y - mb) for x, y in zip(a, b))
    va = math.fsum((x - ma) ** 2 for x in a)
    vb = math.fsum((y - mb) ** 2 for y in b)
    return cov / math.sqrt(va * vb)


def manual_quantile(sorted_arr, q):
    n = len(sorted_arr)
    pos = (n - 1) * q
    lo = int(math.floor(pos))
    hi = min(lo + 1, n - 1)
    frac = pos - lo
    return sorted_arr[lo] * (1 - frac) + sorted_arr[hi] * frac


def main():
    protocol = json.loads((ROOT / "protocol/prospective_firsteval_frozen_protocol.json").read_text())
    check("protocol_digest", sha256(ROOT / "protocol/prospective_firsteval_frozen_protocol.json")
          == (ROOT / "protocol/protocol_sha256.txt").read_text().strip())
    check("protocol_sha_pinned", sha256(ROOT / "protocol/prospective_firsteval_frozen_protocol.json")
          == "cec621f94941426aaa30dd577e89e0add4e3392bd97895da1aea8dcdbfb183c0")
    for p, h in protocol["inputs_sha256"].items():
        check("input_hash_" + Path(p).name, sha256(p) == h)
    summary = json.loads((ROOT / "results/summary.json").read_text())
    gate = json.loads((ROOT / "results/gate_audit.json").read_text())
    ctc = json.loads((ROOT / "results/ctc_audit.json").read_text())
    z = np.load(ROOT / "results/scores_all.npz")

    # 1. rebuild eligibility + split from raw (independent cascade)
    raw = pd.read_csv(DATA / protocol["surface"]["file"], sep="\t", float_precision="round_trip")
    s = raw.Sequence
    vc = s.value_counts()
    dup = set(vc[vc > 1].index)
    elig = (s.str[-35:-32] == "ATG") & ((s.str.len() - 35) >= 50) & (~s.isin(dup)) & raw["mean GFP intensity"].notna()
    e = raw[elig].copy().reset_index(drop=True)
    check("eligible_n", len(e) == 4226, len(e))
    cluster = e.Sequence.str[-50:].to_numpy()
    keys = sorted(set(cluster), key=lambda t: hashlib.sha256((SPLIT_SALT + t).encode()).hexdigest())
    tr, dv = int(0.6 * len(keys)), int(0.2 * len(keys))
    split = np.array(["train" if i < tr else ("dev" if i < tr + dv else "test") for i in range(len(keys))])
    key_index = {k: i for i, k in enumerate(keys)}
    split_rows = split[[key_index[c] for c in cluster]]
    check("split_match", np.array_equal(split_rows, z["split"]))
    check("label_match", np.array_equal(e["mean GFP intensity"].to_numpy(dtype=float), z["label"]))
    check("id_match", np.array_equal(e.Sequence.to_numpy(dtype=str), z["id"]))
    check("cluster_match", np.array_equal(cluster, z["cluster"]))
    exp = protocol["surface"]["split"]["expected"]
    got = {"clusters_total": len(keys),
           "train_clusters": int(len(set(cluster[split_rows == "train"]))),
           "dev_clusters": int(len(set(cluster[split_rows == "dev"]))),
           "test_clusters": int(len(set(cluster[split_rows == "test"]))),
           "train_rows": int((split_rows == "train").sum()),
           "dev_rows": int((split_rows == "dev").sum()),
           "test_rows": int((split_rows == "test").sum())}
    check("split_anchors", got == exp, (got, exp))
    for half in ["train", "dev", "test"]:
        fr = pd.read_csv(ROOT / "derived" / f"{half}_frame.tsv.gz", sep="\t", float_precision="round_trip")
        m = split_rows == half
        check(f"frame_{half}_n", len(fr) == int(m.sum()))
        check(f"frame_{half}_labels", np.array_equal(fr.label.to_numpy(dtype=float), z["label"][m]))

    # 2. independent GPU re-inference (batch 512)
    os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
    import torch
    from proxy_function_gap.trainer.model import FreshSampleCNN
    check("cuda_available", torch.cuda.is_available())
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    device = torch.device("cuda:0")
    win50 = [seq[-85:-35] for seq in e.Sequence]
    enc = np.zeros((len(win50), 4, 50), dtype=np.float32)
    for r, seq in enumerate(win50):
        for c, b in enumerate(seq):
            enc[r, BASES[b], c] = 1.0
    members = []
    for seed in [11, 23, 37]:
        ck = torch.load(WEIGHTS / f"seed_{seed}/best.pt", map_location="cpu", weights_only=False)
        model = FreshSampleCNN().to(device).eval()
        model.load_state_dict(ck["model_state"])
        chunks = []
        with torch.inference_mode():
            for start in range(0, len(enc), 512):
                x = torch.from_numpy(enc[start:start + 512]).to(device)
                out = model(x)
                chunks.append((out * ck["scaler"]["scale"] + ck["scaler"]["mean"]).cpu().numpy())
        members.append(np.concatenate(chunks).astype(np.float64))
        torch.cuda.synchronize(device)
    cnn2 = np.stack(members).mean(axis=0)
    maxdiff = float(np.abs(cnn2 - z["s_cnn_raw"]).max())
    check("cnn_reinference_maxdiff0", maxdiff == 0.0, maxdiff)

    # 3. ridge refit via scipy cho_factor (independent solve path)
    feats = np.stack([kmer_features(x) for x in e.Sequence])
    train_m = split_rows == "train"
    tr_clusters = sorted(set(cluster[train_m]), key=lambda t: hashlib.sha256((ALPHA_SALT + t).encode()).hexdigest())
    cut = int(0.8 * len(tr_clusters))
    fit_m = train_m & np.isin(cluster, tr_clusters[:cut])
    val_m = train_m & ~fit_m
    y = z["label"]
    best_alpha, best_mse = None, float("inf")
    for alpha in [0.1, 1.0, 10.0, 100.0, 1000.0]:
        gram = feats[fit_m].T @ feats[fit_m] + alpha * np.eye(259)
        w = cho_solve(cho_factor(gram), feats[fit_m].T @ y[fit_m])
        mse = float(np.mean((feats[val_m] @ w - y[val_m]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    gram = feats[train_m].T @ feats[train_m] + best_alpha * np.eye(259)
    w = cho_solve(cho_factor(gram), feats[train_m].T @ y[train_m])
    ridge2 = feats @ w
    ridge_audit = json.loads((ROOT / "results/ridge_audit.json").read_text())
    check("ridge_alpha_match", best_alpha == ridge_audit["selected_alpha"], (best_alpha, ridge_audit["selected_alpha"]))
    rdiff = float(np.abs(ridge2 - z["s_ridge_raw"]).max())
    check("ridge_refit_maxdiff_lt_1e-8", rdiff < 1e-8, rdiff)

    # 4. pure-Python dev gate: v3.2 signal stats + v3.1 selection
    dev_m = split_rows == "dev"
    dl = y[dev_m].tolist()
    dids = z["id"][dev_m].tolist()
    n_dev = len(dl)
    dcnn_raw = z["s_cnn_raw"][dev_m].tolist()
    dridge_raw = z["s_ridge_raw"][dev_m].tolist()
    dcnn = np.round(z["s_cnn_raw"][dev_m], 9).tolist()
    dridge = np.round(z["s_ridge_raw"][dev_m], 9).tolist()
    deg_py = {}
    for arm, raw_scores in [("cnn", dcnn_raw), ("ridge", dridge_raw)]:
        r9 = [round(v, 9) for v in raw_scores]
        cnt = {}
        for v in r9:
            cnt[v] = cnt.get(v, 0) + 1
        mx = max(cnt.values())
        deg_py[arm] = mx / len(r9) >= 0.5
        check(f"degeneracy_{arm}", deg_py[arm] == gate["degeneracy"][arm]["degenerate"])
        check(f"max_tie_frac_{arm}", abs(mx / len(r9) - gate["degeneracy"][arm]["max_tie_frac9"]) < 1e-12)
    n_tested = sum(1 for a in deg_py if not deg_py[a])
    alpha_arm = 0.05 / n_tested if n_tested else 0.05
    check("alpha_arm", abs(alpha_arm - gate["alpha_arm"]) < 1e-12, (alpha_arm, gate["alpha_arm"]))
    k = max(3, math.ceil(0.1 * n_dev))
    any_signal = False
    for arm, raw_scores, s9 in [("cnn", dcnn_raw, dcnn), ("ridge", dridge_raw, dridge)]:
        st = gate["arm_dev_stats"][arm]
        if deg_py[arm]:
            check(f"arm_{arm}_degenerate_no_signal", st.get("signal") is False)
            continue
        hc, kc = py_recall_canonical(dl, raw_scores)
        hg, kg = py_recall_guard(dl, s9, dids)
        check(f"recall_hits_canonical_{arm}", hc == st["hits"], (hc, st["hits"]))
        check(f"recall_hits_guard_{arm}", hg == st["hits_guard"], (hg, st["hits_guard"]))
        p_comb = hg_sf_comb(hc - 1, n_dev, k, k)
        p_lg = hg_sf_lgamma(hc - 1, n_dev, k, k)
        pg_comb = hg_sf_comb(hg - 1, n_dev, k, k)
        pg_lg = hg_sf_lgamma(hg - 1, n_dev, k, k)
        check(f"hg_sf_double_path_{arm}", abs(p_comb - p_lg) < 1e-9 * max(1e-30, p_comb) + 1e-15)
        check(f"p_canonical_{arm}", abs(p_comb - st["p_canonical"]) < 1e-9 * max(1e-30, p_comb) + 1e-15, (p_comb, st["p_canonical"]))
        check(f"p_guard_{arm}", abs(pg_comb - st["p_guard"]) < 1e-9 * max(1e-30, pg_comb) + 1e-15, (pg_comb, st["p_guard"]))
        r2 = 1.0 - math.fsum((a - b) ** 2 for a, b in zip(dl, raw_scores)) / math.fsum((a - math.fsum(dl) / n_dev) ** 2 for a in dl)
        rho = pearson(avg_ranks(dl), avg_ranks(raw_scores))
        check(f"r2_{arm}", abs(r2 - st["r2_raw"]) < 1e-8, (r2, st["r2_raw"]))
        check(f"rho_{arm}", abs(rho - st["rho"]) < 1e-8, (rho, st["rho"]))
        feasible = math.comb(n_dev, k) >= 1.0 / alpha_arm
        check(f"feasible_{arm}", feasible == st["feasible"])
        sig_recall = bool(feasible and p_comb < alpha_arm and pg_comb < alpha_arm)
        sig_fit = bool(r2 >= 0.05 or rho * rho >= 0.05)
        check(f"signal_recall_{arm}", sig_recall == st["signal_recall"])
        check(f"signal_fit_{arm}", sig_fit == st["signal_fit"])
        check(f"signal_{arm}", bool(sig_recall or sig_fit) == st["signal"])
        any_signal = any_signal or sig_recall or sig_fit
    decision = "deploy" if any_signal else "abstain"
    check("v32_decision", decision == gate["decision"], (decision, gate["decision"]))
    rec_c, _ = py_recall_guard(dl, dcnn, dids)
    rec_r, _ = py_recall_guard(dl, dridge, dids)
    reg_c = py_regrets(dl, dcnn, dids, SEEDS).mean()
    reg_r = py_regrets(dl, dridge, dids, SEEDS).mean()
    check("dev_recall_cnn", abs(rec_c / k - gate["dev_tail_recall_guard_caliber"]["cnn"]) < 1e-12)
    check("dev_recall_ridge", abs(rec_r / k - gate["dev_tail_recall_guard_caliber"]["ridge"]) < 1e-12)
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
    check("selected_arm", selected == gate["selected_arm"], (selected, gate["selected_arm"]))

    # 5. CTC via Fraction exact quantile + counting ranks
    m = min(k, n_dev)
    q = math.ceil(Fraction(m + 1) * Fraction(19, 20))
    check("ctc_q", q == ctc["cnn"]["q"] == ctc["ridge"]["q"], (q, ctc["cnn"]["q"]))
    elite = sorted(range(n_dev), key=lambda i: (-dl[i], dids[i], i))[:m]
    for arm, s9 in [("cnn", dcnn), ("ridge", dridge)]:
        ranks = {}
        for i in range(n_dev):
            ranks[i] = 1 + sum(1 for j in range(n_dev)
                               if (s9[j] > s9[i]) or (s9[j] == s9[i] and (dids[j], j) < (dids[i], i)))
        er = sorted(ranks[i] for i in elite)
        t = er[q - 1] if q <= m else None
        check(f"ctc_t_{arm}", t == ctc[arm]["t"], (t, ctc[arm]["t"]))
        if t is not None:
            check(f"ctc_V_{arm}", str(Fraction(t, n_dev)) == ctc[arm]["V_fraction_rank"])
    tp, tf = ctc["cnn"]["t"], ctc["ridge"]["t"]
    ctc_trust = (tp is not None) and (tf is None or tp <= tf)
    check("ctc_decision", ctc_trust == ctc["trusts_primary"])

    # 6. pure-Python test point estimates
    test_m = split_rows == "test"
    tl = y[test_m].tolist()
    tids = z["id"][test_m].tolist()
    tcnn = np.round(z["s_cnn_raw"][test_m], 9).tolist()
    tridge = np.round(z["s_ridge_raw"][test_m], 9).tolist()
    regs_py = {"cnn": py_regrets(tl, tcnn, tids, SEEDS),
               "ridge": py_regrets(tl, tridge, tids, SEEDS),
               "random_n": py_regrets(tl, None, tids, SEEDS)}
    regs_py["gated"] = regs_py["cnn"] if selected == "cnn" else regs_py["ridge"]
    boot = np.load(ROOT / "results/boot/prospective.npz")
    boot_map = {"cnn": "boot_cnn", "ridge": "boot_ridge", "random_n": "boot_random", "gated": "boot_gated"}
    reg_map = {"cnn": "reg_cnn", "ridge": "reg_ridge", "random_n": "reg_random", "gated": "reg_gated"}
    for arm in regs_py:
        check(f"test_perseed_{arm}", np.array_equal(regs_py[arm], boot[reg_map[arm]]))
        check(f"test_mean_{arm}", abs(regs_py[arm].mean() - summary["arms"][arm]["mean_regret"]) < 1e-9)
    random_mean = regs_py["random_n"].mean()
    for arm in regs_py:
        rel = 100.0 * (random_mean - regs_py[arm].mean()) / random_mean
        check(f"rel_pct_{arm}", abs(rel - summary["arms"][arm]["relative_regret_reduction_pct"]) < 1e-9)
        sb = np.sort(boot[boot_map[arm]])
        ci = [manual_quantile(sb, 0.025), manual_quantile(sb, 0.975)]
        frozen_ci = summary["arms"][arm]["regret_ci95"]
        check(f"ci95_{arm}", abs(ci[0] - frozen_ci[0]) < 1e-9 and abs(ci[1] - frozen_ci[1]) < 1e-9, (ci, frozen_ci))
    for cname, (a, b) in {"cnn_minus_random": ("cnn", "random_n"),
                          "ridge_minus_random": ("ridge", "random_n"),
                          "gated_minus_random": ("gated", "random_n"),
                          "gated_minus_cnn": ("gated", "cnn"),
                          "cnn_minus_ridge": ("cnn", "ridge")}.items():
        dist = boot[boot_map[a]] - boot[boot_map[b]]
        sb = np.sort(dist)
        ci = [manual_quantile(sb, 0.025), manual_quantile(sb, 0.975)]
        p = min(1.0, 2 * min(((dist >= 0).sum() + 1) / (len(dist) + 1),
                             ((dist <= 0).sum() + 1) / (len(dist) + 1)))
        fz = summary["contrasts"][cname]
        check(f"contrast_delta_{cname}", abs((regs_py[a].mean() - regs_py[b].mean()) - fz["delta"]) < 1e-9)
        check(f"contrast_ci_{cname}", abs(ci[0] - fz["ci95"][0]) < 1e-9 and abs(ci[1] - fz["ci95"][1]) < 1e-9)
        check(f"contrast_p_{cname}", p == fz["p_two_sided_sign"], (p, fz["p_two_sided_sign"]))
        check(f"contrast_sigflag_{cname}", bool((ci[1] < 0 or ci[0] > 0) and p < 0.05) == fz["significant"])

    # 7. jitter point sensitivity + guard
    sel_raw = z["s_cnn_raw"][test_m] if selected == "cnn" else z["s_ridge_raw"][test_m]
    uniq = sorted(set(sel_raw.tolist()))
    gaps = [b - a for a, b in zip(uniq, uniq[1:]) if b > a]
    min_gap = min(gaps) if gaps else 0.0
    check("min_gap", abs(min_gap - summary["perturbation_guard"]["min_nonzero_raw_gap"]) < 1e-12)
    check("invariance_certificate", (min_gap > 2e-10) == summary["perturbation_guard"]["selection_invariance_certificate"])
    for arm, raw_arr in [("cnn", z["s_cnn_raw"][test_m]), ("ridge", z["s_ridge_raw"][test_m])]:
        for eps in [1e-10, 1e-12]:
            u = [int(hashlib.sha256((JITTER_SALT + i).encode()).hexdigest()[:16], 16) / 2**64 for i in tids]
            pert = (raw_arr + np.asarray(u) * eps).tolist()
            m_j = py_regrets(tl, pert, tids, SEEDS).mean()
            rel_j = 100.0 * (random_mean - m_j) / random_mean
            fz = summary["jitter_point_sensitivity"][arm][f"rel_pct_jitter_{eps:g}"]
            check(f"jitter_{arm}_{eps:g}", abs(rel_j - fz) < 1e-8, (rel_j, fz))

    # 8. CTC deployment prefix + counts + predictions
    t_sel = ctc[selected]["t"]
    if t_sel is not None:
        prefix = math.ceil(Fraction(t_sel, n_dev) * len(tl))
        check("ctc_prefix_rescaled", prefix == summary["ctc_deployment_prefix_rescaled"], (prefix, summary["ctc_deployment_prefix_rescaled"]))
        check("ctc_t_over_n_test", abs(t_sel / len(tl) - summary["ctc_t_over_n_test"]) < 1e-12)
    check("n_test", int(test_m.sum()) == summary["n_test"] == 822)
    check("mechanical_better", summary["mechanical_better_arm"] == ("cnn" if regs_py["cnn"].mean() < regs_py["ridge"].mean() else "ridge"))
    cnn_rho = float(stats.spearmanr(z["s_cnn_raw"][test_m], y[test_m]).statistic)
    check("cnn_spearman", abs(cnn_rho - summary["arms"]["cnn"]["global_spearman"]) < 1e-9)
    check("P1", bool(cnn_rho <= 0) == summary["predictions"]["P1_cnn_rho_le_0"])
    check("P2", bool(selected != "cnn") == summary["predictions"]["P2_gate_not_cnn"])
    gmr = summary["contrasts"]["gated_minus_random"]
    gated_sig = bool(gmr["ci95"][1] < 0 and gmr["p_two_sided_sign"] < 0.05)
    check("gated_significant_flag", gated_sig == summary["gated_significant"])
    gated_rel = summary["arms"]["gated"]["relative_regret_reduction_pct"]
    check("gated_material_S1", bool(gated_sig and gated_rel >= 10.0) == summary["gated_material_S1"])
    cmr = summary["contrasts"]["cnn_minus_random"]
    cnn_sig = bool(cmr["ci95"][1] < 0 and cmr["p_two_sided_sign"] < 0.05)
    cnn_rel = summary["arms"]["cnn"]["relative_regret_reduction_pct"]
    check("transfer_S1_cnn", bool(cnn_sig and cnn_rel >= 10.0) == summary["transfer_positive_S1_cnn"])
    if decision == "abstain":
        want = "correct_abstain" if not cnn_sig else "conservative_cost"
        check("P6", summary["predictions"]["P6_abstain_correctness"] == want, (want, summary["predictions"]["P6_abstain_correctness"]))

    # 9. CHO secondary recompute (GPU CNN + HEK ridge weights)
    sec = json.loads((ROOT / "results/secondary_cho.json").read_text())
    craw = pd.read_csv(DATA / protocol["secondary_descriptive_caliber"]["file"], sep="\t", float_precision="round_trip")
    cok = (craw.Sequence.str[-35:-32] == "ATG") & ((craw.Sequence.str.len() - 35) >= 50) & craw["mean GFP intensity"].notna()
    c = craw[cok].reset_index(drop=True)
    check("cho_n", len(c) == sec["n_eligible"] == 2997, len(c))
    cwin = [seq[-85:-35] for seq in c.Sequence]
    cenc = np.zeros((len(cwin), 4, 50), dtype=np.float32)
    for r, seq in enumerate(cwin):
        for col, b in enumerate(seq):
            cenc[r, BASES[b], col] = 1.0
    cmembers = []
    for seed in [11, 23, 37]:
        ck = torch.load(WEIGHTS / f"seed_{seed}/best.pt", map_location="cpu", weights_only=False)
        model = FreshSampleCNN().to(device).eval()
        model.load_state_dict(ck["model_state"])
        chunks = []
        with torch.inference_mode():
            for start in range(0, len(cenc), 512):
                x = torch.from_numpy(cenc[start:start + 512]).to(device)
                out = model(x)
                chunks.append((out * ck["scaler"]["scale"] + ck["scaler"]["mean"]).cpu().numpy())
        cmembers.append(np.concatenate(chunks).astype(np.float64))
        torch.cuda.synchronize(device)
    cscores = np.stack(cmembers).mean(axis=0)
    clabels = c["mean GFP intensity"].to_numpy(dtype=float)
    check("cho_cnn_spearman", abs(float(stats.spearmanr(cscores, clabels).statistic) - sec["cnn"]["spearman_all"]) < 1e-9)
    wz = np.load(ROOT / "derived/ridge_weights.npz")
    cfeats = np.stack([kmer_features(x) for x in c.Sequence])
    cridge = cfeats @ wz["w"]
    check("cho_ridge_spearman", abs(float(stats.spearmanr(cridge, clabels).statistic) - sec["ridge_hek_trainonly"]["spearman_all"]) < 1e-8)
    hek_ids = set(z["id"].tolist())
    shared_n = sum(1 for x in c.Sequence if x in hek_ids)
    check("cho_shared_n", shared_n == sec["n_shared_with_hek_eligible"], (shared_n, sec["n_shared_with_hek_eligible"]))
    check("P4", bool(np.sign(sec["cnn"]["spearman_all"]) == np.sign(cnn_rho)) == sec["P4_same_sign_as_hek_test_cnn"])

    # 10. disclosure semantic guards
    pd_ = summary["prospective_disclosure"]
    check("analysis_prospective_disclosure", "analysis-prospective" in pd_["analysis_prospective_definition"])
    check("not_publication_prospective", "NOT publication-prospective" in pd_["not_publication_prospective"])
    check("prior_download_disclosure", "DOWNLOADED on 2026-12-01" in pd_["not_publication_prospective"])
    check("family_disclosure", "same translation-initiation endpoint family" in pd_["family_disclosure"].lower())
    check("endpoint_semantics_TIE", "TIE" in summary["endpoint_semantics"] and "NOT MRL" in summary["endpoint_semantics"])
    check("cho_non_independence", "NOT independent" in pd_["cho_secondary_non_independence"])
    check("material_anchor", "internal" in pd_["material_threshold_anchor"])
    check("gate_before_test", gate["recorded_before_test_evaluation"] is True)
    check("one_shot_selftest", summary["selection_selftest"].startswith("PASS"))

    n_fail = sum(1 for c_ in CHECKS if not c_["ok"])
    result = {"round": 2, "n_checks": len(CHECKS), "n_fail": n_fail,
              "status": "PASS" if n_fail == 0 else "FAIL", "checks": CHECKS}
    (ROOT / "verification").mkdir(parents=True, exist_ok=True)
    (ROOT / "verification/round2_results.json").write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps({"round": 2, "n_checks": len(CHECKS), "n_fail": n_fail, "status": result["status"]}, indent=1), flush=True)
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())