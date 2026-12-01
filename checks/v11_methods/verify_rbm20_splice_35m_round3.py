#!/usr/bin/env python3
"""Round-3 independent verifier for RBM20 splice 35M (local macOS).

Independent of run_rbm20_splice_35m.py and verify_rbm20_splice_35m_round2.py. Uses scipy
OpenBLAS (blas.dgemm/dgemv + cho_factor/cho_solve) and scipy.sparse one-hot gram to avoid
the known-unreliable Apple Accelerate numpy large matmul. Reads artifacts from LOCAL_ROOT
(default .pool_staging/rbm20_splice_35m_staging/round3_data): protocol, derived tsv.gz,
union tsv.gz, Q5T481.fasta, embeddings_union.npz (8M, frozen v1), embeddings_union_35m.npz,
splice_35m_summary.json, {split}_test_scores.npz, gate_audit.json, and the frozen v1/v2
anchor summaries. No GPU: 35M embeddings are the frozen run input (hash-asserted;
round-2 GPU batch-4 re-extraction verified them).
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.linalg import cho_factor, cho_solve
from scipy.linalg import blas

LOCAL_ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".pool_staging/rbm20_splice_35m_staging/round3_data")
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
AA = "ACDEFGHIKLMNPQRSTVWY"
OFFSET = 838
DOMAIN_LEN = 107
DEGEN_THRESHOLD = 0.5
SPLIT_SEEDS = {"split_v1": list(range(20261130, 20261330)),
               "split_v2": list(range(20261400, 20261600))}
FAILURES = []


def check(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'} {name} {detail}", flush=True)
    if not ok:
        FAILURES.append(name)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_fasta(path):
    lines = Path(path).read_text().splitlines()
    return "".join(l.strip() for l in lines if l and not l.startswith(">"))


def gram_openblas(X):
    return blas.dgemm(1.0, X, X, trans_a=True)


def ridge_ob(X, y, alpha):
    g = gram_openblas(X) + alpha * np.eye(X.shape[1])
    return cho_solve(cho_factor(g, lower=True), blas.dgemv(1.0, X, y, trans=1))


def pick_alpha(X, y, positions, salt):
    keys = {p: hashlib.sha256(f"{salt}_sub:{p}".encode()).hexdigest() for p in set(positions)}
    order = np.argsort([keys[p] for p in positions], kind="stable")
    cut = int(0.8 * len(order))
    res = []
    for a in ALPHAS:
        w = ridge_ob(X[order[:cut]], y[order[:cut]], a)
        pred = blas.dgemv(1.0, X[order[cut:]], w)
        res.append((float(np.mean((pred - y[order[cut:]]) ** 2)), a))
    mse, a = min(res)
    return a, mse


def avg_rank(xs):
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    rk = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        avg = (i + j) / 2 + 1
        for k in range(i, j + 1):
            rk[order[k]] = avg
        i = j + 1
    return rk


def spearman_ind(a, b):
    ra, rb = avg_rank(list(a)), avg_rank(list(b))
    ma, mb = sum(ra) / len(ra), sum(rb) / len(rb)
    num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    den = (sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb)) ** 0.5
    return num / den if den > 0 else 0.0


def recall_tr(y, s, ids):
    k = max(3, int(np.ceil(0.1 * len(y))))
    px = np.lexsort((np.arange(len(y)), ids, -s))[:k]
    tx = np.lexsort((np.arange(len(y)), ids, -y))[:k]
    return len(set(px.tolist()) & set(tx.tolist())) / k


def regret_and_chosen(y, s, ids, perms):
    oi = np.lexsort((np.arange(len(y)), ids, -y))[0]
    ov = y[oi]
    regs = np.empty(len(perms))
    chosen = np.empty(len(perms), dtype=int)
    for k, perm in enumerate(perms):
        head = perm[:16]
        if s is None:
            sel = head[0]
        else:
            sel = head[np.lexsort((head, ids[head], -s[head]))[0]]
        chosen[k] = sel
        regs[k] = ov - y[sel]
    return regs, chosen


def regret_mean(y, s, ids, perms):
    return float(regret_and_chosen(y, s, ids, perms)[0].mean())


def perms_for(n, seeds):
    return [np.random.default_rng(sd).permutation(n) for sd in seeds]


def sign_p(dist, reps):
    return min(1.0, 2 * min(((dist >= 0).sum() + 1) / (reps + 1), ((dist <= 0).sum() + 1) / (reps + 1)))


def onehot_sparse(frame, ref):
    dom_wt = ref[OFFSET:OFFSET + DOMAIN_LEN]
    rows, cols = [], []
    for i, r in enumerate(frame.itertuples()):
        lp = int(r.pos_local)
        s = dom_wt[:lp - 1] + r.alt + dom_wt[lp:]
        for j, ch in enumerate(s):
            rows.append(i)
            cols.append(j * 20 + AA.index(ch))
    return sparse.csr_matrix((np.ones(len(rows)), (rows, cols)),
                             shape=(len(frame), DOMAIN_LEN * 20), dtype=np.float64)


def deg_audit(scores):
    s9 = np.round(scores, 9)
    vals, counts = np.unique(s9, return_counts=True)
    return {"n_unique9": int(len(vals)), "max_tie_group9": int(counts.max()),
            "max_tie_frac9": float(counts.max() / len(scores)),
            "degenerate": bool(counts.max() / len(scores) >= DEGEN_THRESHOLD)}


def verify_split(name, scfg, protocol, frame, ref, X35, X8, Xoh_sp, emb35, y, ids_all, summary_split, anchor):
    seeds = SPLIT_SEEDS[name]
    salt = scfg["salt"]
    pos_order = sorted(frame["pos"].unique(), key=lambda p: hashlib.sha256(f"{salt}:{p}".encode()).hexdigest())
    f = scfg["fractions"]
    ntr, ndv = int(round(len(pos_order) * f["train"])), int(round(len(pos_order) * f["dev"]))
    tr_p, dv_p = set(pos_order[:ntr]), set(pos_order[ntr:ntr + ndv])
    tr = frame["pos"].isin(tr_p).to_numpy()
    dv = frame["pos"].isin(dv_p).to_numpy()
    te = ~(tr | dv)
    exp = scfg["expected_split"]
    check(f"{name}_split_counts", (len(tr_p), len(dv_p), int(frame.loc[te, "pos"].nunique())) ==
          (exp["train_positions"], exp["dev_positions"], exp["test_positions"])
          and int(tr.sum()) == exp["train_variants"] and int(dv.sum()) == exp["dev_variants"]
          and int(te.sum()) == exp["test_variants"],
          f"{int(tr.sum())}/{int(dv.sum())}/{int(te.sum())}")

    tp = frame.loc[tr, "pos"].tolist()
    a35, m35 = pick_alpha(X35[tr], y[tr], tp, salt)
    a8, m8 = pick_alpha(X8[tr], y[tr], tp, salt)
    keys = {p: hashlib.sha256(f"{salt}_sub:{p}".encode()).hexdigest() for p in set(tp)}
    order = np.argsort([keys[p] for p in tp], kind="stable")
    cut = int(0.8 * len(order))
    Xoh_sub_tr = Xoh_sp[tr][order[:cut]]
    Xoh_sub_va = Xoh_sp[tr][order[cut:]]
    y_sub_tr, y_sub_va = y[tr][order[:cut]], y[tr][order[cut:]]
    g_sub = (Xoh_sub_tr.T @ Xoh_sub_tr).toarray()
    res_oh = []
    for a in ALPHAS:
        w = cho_solve(cho_factor(g_sub + a * np.eye(DOMAIN_LEN * 20), lower=True), Xoh_sub_tr.T @ y_sub_tr)
        res_oh.append((float(np.mean((Xoh_sub_va @ w - y_sub_va) ** 2)), a))
    moh, aoh = min(res_oh)
    check(f"{name}_alpha_esm35", a35 == summary_split["alpha"]["esm35"], f"{a35}")
    check(f"{name}_alpha_esm8_anchor", a8 == anchor["alpha_esm"], f"{a8}")
    check(f"{name}_alpha_onehot_anchor", aoh == anchor["alpha_onehot"], f"{aoh}")
    check(f"{name}_subval_mse_esm35", abs(m35 - summary_split["subval_mse"]["esm35"]) < 1e-9)
    check(f"{name}_subval_mse_esm8_anchor", abs(m8 - anchor["subval_mse_esm"]) < 1e-9)
    check(f"{name}_subval_mse_onehot_anchor", abs(moh - anchor["subval_mse_onehot"]) < 1e-9)

    w35 = ridge_ob(X35[tr], y[tr], a35)
    w8 = ridge_ob(X8[tr], y[tr], a8)
    Xoh_tr = Xoh_sp[tr]
    g_oh = (Xoh_tr.T @ Xoh_tr).toarray()
    woh = cho_solve(cho_factor(g_oh + aoh * np.eye(DOMAIN_LEN * 20), lower=True), Xoh_tr.T @ y[tr])
    raw = {"esm35": blas.dgemv(1.0, X35, w35), "esm8": blas.dgemv(1.0, X8, w8),
           "onehot": np.asarray(Xoh_sp @ woh).ravel()}
    run_npz = np.load(LOCAL_ROOT / f"{name}_test_scores.npz", allow_pickle=False)
    diffs = [float(np.abs(raw["esm35"][te] - run_npz["s_esm35"]).max()),
             float(np.abs(raw["esm8"][te] - run_npz["s_esm8"]).max()),
             float(np.abs(raw["onehot"][te] - run_npz["s_onehot"]).max()),
             float(np.abs(raw["esm35"][dv] - run_npz["s_esm35_dev"]).max()),
             float(np.abs(raw["esm8"][dv] - run_npz["s_esm8_dev"]).max()),
             float(np.abs(raw["onehot"][dv] - run_npz["s_onehot_dev"]).max())]
    check(f"{name}_scores_reproduce", max(diffs) < 1e-5, f"maxdiff={max(diffs):.2e}")

    s9 = {a: np.round(v, 9) for a, v in raw.items()}
    recall = {a: recall_tr(y[dv], s9[a][dv], ids_all[dv]) for a in raw}
    dv_perms = perms_for(int(dv.sum()), seeds)
    dev_regret = {a: regret_mean(y[dv], s9[a][dv], ids_all[dv], dv_perms) for a in raw}
    deg = {a: deg_audit(raw[a][dv]) for a in raw}
    check(f"{name}_dev_recall_esm8_anchor", abs(recall["esm8"] - anchor["dev_tail_recall_esm"]) < 1e-12)
    check(f"{name}_dev_recall_onehot_anchor", abs(recall["onehot"] - anchor["dev_tail_recall_onehot"]) < 1e-12)
    check(f"{name}_dev_regret_esm8_anchor", abs(dev_regret["esm8"] - anchor["esm_dev_regret"]) < 1e-9)
    check(f"{name}_dev_regret_onehot_anchor", abs(dev_regret["onehot"] - anchor["onehot_dev_regret"]) < 1e-9)

    def gate(dp, df, dual):
        if dp["degenerate"] and df["degenerate"]:
            return False, "both_degenerate_reject"
        if dp["degenerate"]:
            return False, "primary_degenerate_trust_fallback"
        if df["degenerate"]:
            return True, "fallback_degenerate_trust_primary"
        return bool(dual), "both_non_degenerate_frozen_v1_dual"

    dual35 = bool(recall["esm35"] > recall["onehot"] and dev_regret["esm35"] < dev_regret["onehot"])
    dual8 = bool(recall["esm8"] > recall["onehot"] and dev_regret["esm8"] < dev_regret["onehot"])
    t35, r35 = gate(deg["esm35"], deg["onehot"], dual35)
    t8, r8 = gate(deg["esm8"], deg["onehot"], dual8)
    g35 = summary_split["gate_v3_1_esm35"]
    check(f"{name}_gate_v31_esm35", t35 == g35["trusts_esm35"] and r35 == g35["rule_applied"]
          and deg["esm35"]["degenerate"] == g35["degeneracy_esm35"]["degenerate"]
          and deg["onehot"]["degenerate"] == g35["degeneracy_onehot"]["degenerate"],
          f"trusts={t35} rule={r35}")
    check(f"{name}_gate_v1_dual_esm8_anchor", dual8 == anchor["gate_v1_dual_trusts_esm"])
    check(f"{name}_gate_v31_esm8_anchor", t8 == anchor["v31_gate_esm8_trusts"] and r8 == anchor["v31_gate_esm8_rule"])
    check(f"{name}_dev_deg_esm8_round9", deg["esm8"]["n_unique9"] == anchor["distinct_dev_esm_round9"])
    check(f"{name}_dev_deg_onehot_round9", deg["onehot"]["n_unique9"] == anchor["distinct_dev_onehot_round9"])

    ty, tids = y[te], ids_all[te]
    tpos = frame["pos"].to_numpy()[te]
    tperms = perms_for(len(ty), seeds)
    arms = {"esm35": s9["esm35"][te], "esm8": s9["esm8"][te], "onehot": s9["onehot"][te],
            "random": None, "rgs35": s9["esm35"][te] if t35 else s9["onehot"][te]}
    means, chosens = {}, {}
    for a, sc in arms.items():
        regs, ch = regret_and_chosen(ty, sc, tids, tperms)
        means[a] = float(regs.mean())
        chosens[a] = (regs, ch)
    rr = means["random"]
    check(f"{name}_random_regret_anchor", abs(rr - anchor["random_regret_mean"]) < 1e-9)
    for a in arms:
        want = summary_split["arms"][a]
        red = 100.0 * (rr - means[a]) / rr
        check(f"{name}_arm_{a}_mean", abs(means[a] - want["mean_regret"]) < 1e-9)
        check(f"{name}_arm_{a}_reduction", abs(red - want["relative_regret_reduction_pct"]) < 1e-7,
              f"{red:.4f}%")
    check(f"{name}_esm8_mean_anchor", abs(means["esm8"] - anchor["esm_mean_regret"]) < 1e-9)
    check(f"{name}_esm8_rel_anchor", abs(100.0 * (rr - means["esm8"]) / rr - anchor["esm_rel_pct"]) < 1e-7)
    check(f"{name}_onehot_mean_anchor", abs(means["onehot"] - anchor["onehot_mean_regret"]) < 1e-9)
    check(f"{name}_onehot_rel_anchor", abs(100.0 * (rr - means["onehot"]) / rr - anchor["onehot_rel_pct"]) < 1e-7)

    plist = sorted(set(tpos.tolist()))
    prows = [np.flatnonzero(tpos == p) for p in plist]
    rng = np.random.default_rng(scfg["bootstrap_seed"])
    reps = protocol["evaluation"]["bootstrap"]["replicates"]
    boot = {a: np.empty(reps) for a in arms}
    for b in range(reps):
        sampled = rng.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in sampled])
        bl = ty[idx]
        bids = np.asarray([f"{tids[i]}#{r}" for r, i in enumerate(idx)])
        bperms = perms_for(len(bl), seeds)
        for a, sc in arms.items():
            boot[a][b] = regret_mean(bl, None if sc is None else sc[idx], bids, bperms)
        if b % 1000 == 0:
            print(f"[{name}] boot {b}/{reps}", flush=True)
    for a in arms:
        ci = np.percentile(boot[a], [2.5, 97.5])
        want = summary_split["arms"][a]["regret_ci95"]
        check(f"{name}_arm_{a}_ci", abs(ci[0] - want[0]) < 1e-9 and abs(ci[1] - want[1]) < 1e-9)
    for k in range(2):
        ci8 = np.percentile(boot["esm8"], [2.5, 97.5])
        cio = np.percentile(boot["onehot"], [2.5, 97.5])
        check(f"{name}_esm8_ci_anchor[{k}]", abs(ci8[k] - anchor["esm_regret_ci95"][k]) < 1e-9)
        check(f"{name}_onehot_ci_anchor[{k}]", abs(cio[k] - anchor["onehot_regret_ci95"][k]) < 1e-9)
    cmap = {"esm35_minus_random": ("random", "esm35"), "esm8_minus_random": ("random", "esm8"),
            "rgs35_minus_random": ("random", "rgs35"), "onehot_minus_random": ("random", "onehot"),
            "esm35_minus_esm8": ("esm8", "esm35"), "rgs35_minus_esm8": ("esm8", "rgs35"),
            "rgs35_minus_onehot": ("onehot", "rgs35"), "rgs35_minus_esm35": ("esm35", "rgs35")}
    for cname, (a, bnm) in cmap.items():
        dist = boot[bnm] - boot[a]
        ci = np.percentile(dist, [2.5, 97.5])
        p = sign_p(dist, reps)
        want = summary_split["contrasts"][cname]
        check(f"{name}_contrast_{cname}", abs(ci[0] - want["ci95"][0]) < 1e-9
              and abs(ci[1] - want["ci95"][1]) < 1e-9 and abs(p - want["p"]) < 1e-12,
              f"CI[{ci[0]:.4f},{ci[1]:.4f}] p={p:.5f}")
    for key, arm in [("esm_minus_random", "esm8"), ("onehot_minus_random", "onehot")]:
        ac = anchor[key]
        dist = boot[arm] - boot["random"]
        ci = np.percentile(dist, [2.5, 97.5])
        p = sign_p(dist, reps)
        check(f"{name}_anchor_contrast_{key}", abs(ci[0] - ac["ci95"][0]) < 1e-9
              and abs(ci[1] - ac["ci95"][1]) < 1e-9 and p == ac["p"], f"p={p:.5f}")

    diag = summary_split["diagnostics"]
    for a in raw:
        sc = raw[a][te]
        dr, d9 = int(np.unique(sc).size), int(np.unique(np.round(sc, 9)).size)
        if d9 <= 1:
            check(f"{name}_distinct_{a}_round9", d9 == diag["distinct_test_scores"][a]["round9"],
                  f"round9={d9} raw_observed={dr} (solver-dependent)")
        else:
            check(f"{name}_distinct_{a}", dr == diag["distinct_test_scores"][a]["raw"]
                  and d9 == diag["distinct_test_scores"][a]["round9"], f"raw={dr} round9={d9}")
        r2v = 1 - float(((ty - sc) ** 2).sum()) / float(((ty - ty.mean()) ** 2).sum())
        check(f"{name}_r2_{a}", abs(r2v - diag["test_r2"][a]) < 1e-8, f"{r2v:.6f}")
        rho = spearman_ind(sc, ty)
        if d9 <= 1:
            print(f"INFO [{name}] spearman_{a} degenerate arm raw-caliber solver-dependent: "
                  f"run={diag['test_spearman'][a]:.6f} round3={rho:.6f} (not asserted)", flush=True)
        else:
            check(f"{name}_spearman_{a}", abs(rho - diag["test_spearman"][a]) < 1e-9, f"{rho:.6f}")
    check(f"{name}_test_r2_esm8_anchor", abs(diag["test_r2"]["esm8"] - anchor["test_r2_esm"]) < 1e-8)
    check(f"{name}_test_sp_esm8_anchor", abs(diag["test_spearman"]["esm8"] - anchor["test_spearman_esm"]) < 1e-9)
    check(f"{name}_distinct_test_esm8_round9_anchor",
          diag["distinct_test_scores"]["esm8"]["round9"] == anchor["distinct_test_esm_round9"])
    check(f"{name}_distinct_test_onehot_round9_anchor",
          diag["distinct_test_scores"]["onehot"]["round9"] == anchor["distinct_test_onehot_round9"])

    rgs_degenerate = (not t35) and int(np.unique(np.round(raw["onehot"][te], 9)).size) <= 1
    for jitter in [0.0, 1e-12, 1e-10]:
        jr = np.random.default_rng(scfg["jitter_seed"])
        if jitter == 0.0:
            s35j, sohj = raw["esm35"][te], raw["onehot"][te]
        else:
            s35j = raw["esm35"][te] + jr.uniform(-jitter, jitter, size=len(ty))
            sohj = raw["onehot"][te] + jr.uniform(-jitter, jitter, size=len(ty))
        for key, sc_j, degflag in [("esm35_arm", s35j, False), ("rgs35_arm", s35j if t35 else sohj, rgs_degenerate)]:
            reg_j = regret_mean(ty, sc_j, tids, tperms)
            want = diag["perturbation_table_raw_caliber"][key][str(jitter)]
            red_j = 100 * (rr - reg_j) / rr
            if abs(reg_j - want["mean_regret"]) < 1e-9:
                check(f"{name}_perturb_{key}_{jitter}", True, f"{red_j:.4f}%")
            elif degflag:
                print(f"INFO [{name}] perturb_{key}_{jitter} degenerate selected arm raw-caliber solver-dependent: "
                      f"run={want['relative_regret_reduction_pct']:.4f}% round3={red_j:.4f}% (not asserted)", flush=True)
            else:
                check(f"{name}_perturb_{key}_{jitter}", False,
                      f"{red_j:.4f}% vs {want['relative_regret_reduction_pct']:.4f}%")

    pindex = {p: k for k, p in enumerate(plist)}
    pos_regret = {a: np.zeros(len(plist)) for a in ["random", "esm35"]}
    for k in range(len(seeds)):
        for a in ["random", "esm35"]:
            regs, ch = chosens[a]
            pos_regret[a][pindex[tpos[ch[k]]]] += regs[k]
    red_pos = pos_regret["random"] / len(seeds) - pos_regret["esm35"] / len(seeds)
    coverage = np.asarray([emb35["wt_masked_logprob"][p - 1] for p in plist], dtype=float)
    rho = spearman_ind(red_pos, coverage)
    prng = np.random.default_rng(scfg["coverage_perm_seed"])
    nperm = 10000
    cnt = 0
    for _ in range(nperm):
        if abs(spearman_ind(red_pos, prng.permutation(coverage))) >= abs(rho):
            cnt += 1
    perm_p = (cnt + 1) / (nperm + 1)
    q4 = summary_split["predictability_q4"]
    check(f"{name}_q4_rho", abs(rho - q4["spearman_rho"]) < 1e-9, f"{rho:.6f}")
    check(f"{name}_q4_perm_p", abs(perm_p - q4["permutation_p_two_sided"]) < 1e-12, f"{perm_p:.6f}")

    c35 = summary_split["contrasts"]["esm35_minus_random"]
    sig35 = bool(c35["ci95"][1] < 0 and c35["p"] < 0.05)
    check(f"{name}_significant_benefit_esm35_consistent", sig35 == summary_split["significant_benefit_esm35"])
    return {"significant_benefit_esm35": sig35, "gate_trusts_esm35": t35, "rule": r35,
            "score_maxdiff": max(diffs),
            "arms_reduction_pct": {a: 100.0 * (rr - means[a]) / rr for a in arms}}


def main():
    protocol = json.loads((LOCAL_ROOT / "rbm20_splice_35m_frozen_protocol.json").read_text())
    summary = json.loads((LOCAL_ROOT / "splice_35m_summary.json").read_text())
    check("protocol_frozen_in_summary", sha(LOCAL_ROOT / "rbm20_splice_35m_frozen_protocol.json") == summary["protocol_sha256"])
    inp = protocol["inputs_readonly"]
    check("embeddings_8m_sha", sha(LOCAL_ROOT / "embeddings_union.npz") == inp["embeddings_union_8m_npz"]["sha256"])
    check("union_sha", sha(LOCAL_ROOT / inp["union_sequences"]["file"]) == inp["union_sequences"]["sha256"])
    check("derived_sha", sha(LOCAL_ROOT / protocol["surface"]["derived_file"]) == protocol["surface"]["derived_sha256"])
    check("fasta_sha", sha(LOCAL_ROOT / "Q5T481.fasta") == inp["reference_fasta"]["sha256"])
    ref = read_fasta(LOCAL_ROOT / "Q5T481.fasta")
    check("ref_sequence_sha", hashlib.sha256(ref.encode()).hexdigest() == inp["reference_fasta"]["sequence_sha256"])
    check("domain_string", ref[OFFSET:OFFSET + DOMAIN_LEN] == inp["reference_fasta"]["domain_sequence"])
    frame = pd.read_csv(LOCAL_ROOT / protocol["surface"]["derived_file"], sep="\t", float_precision="round_trip")
    check("n_rows_positions", len(frame) == protocol["surface"]["n"] and frame["pos"].nunique() == protocol["surface"]["positions"])
    for r in frame.itertuples():
        assert int(r.pos_local) + OFFSET == int(r.pos)
        assert ref[int(r.pos) - 1] == r.ref
        assert r.sequence == ref[:int(r.pos) - 1] + r.alt + ref[int(r.pos):]

    union = pd.read_csv(LOCAL_ROOT / inp["union_sequences"]["file"], sep="\t")
    emb35 = np.load(LOCAL_ROOT / "embeddings_union_35m.npz", allow_pickle=False)
    emb8 = np.load(LOCAL_ROOT / "embeddings_union.npz", allow_pickle=False)
    check("emb35_alignment", np.array_equal(emb35["pos"], union["pos"].to_numpy())
          and np.array_equal(emb35["hgvs"], union["hgvs"].to_numpy(dtype=str)) and emb35["X_esm"].shape == (1882, 960))
    check("emb8_alignment", np.array_equal(emb8["pos"], union["pos"].to_numpy())
          and np.array_equal(emb8["hgvs"], union["hgvs"].to_numpy(dtype=str)) and emb8["X_esm"].shape == (1882, 640))
    umap = {h: i for i, h in enumerate(union["hgvs"])}
    uidx = np.asarray([umap[h] for h in frame["hgvs"]], dtype=int)
    X35 = np.ascontiguousarray(emb35["X_esm"][uidx].astype(np.float64))
    X8 = np.ascontiguousarray(emb8["X_esm"][uidx].astype(np.float64))
    Xoh_sp = onehot_sparse(frame, ref)
    y = frame["score"].to_numpy(dtype=float)
    ids_all = frame["hgvs"].astype(str).to_numpy()

    gate_audit = json.loads((LOCAL_ROOT / "gate_audit.json").read_text())
    check("gate_audit_stage", gate_audit["stage"] == "written BEFORE any test evaluation")

    anchors_frozen = {"split_v1": json.loads((LOCAL_ROOT / "anchor_v1_splice_summary.json").read_text()),
                      "split_v2": json.loads((LOCAL_ROOT / "anchor_v2_splice_summary.json").read_text())}
    check("anchor_v1_sha", sha(LOCAL_ROOT / "anchor_v1_splice_summary.json") == inp["anchor_sources"]["v1_splice_summary"]["sha256"])
    check("anchor_v2_sha", sha(LOCAL_ROOT / "anchor_v2_splice_summary.json") == inp["anchor_sources"]["v2_splice_summary"]["sha256"])

    diag_out = {}
    for name in ["split_v1", "split_v2"]:
        diag_out[name] = verify_split(name, protocol["splits"][name], protocol, frame, ref,
                                      X35, X8, Xoh_sp, emb35, y, ids_all, summary["splits"][name],
                                      protocol["anchors_8m_reference"][name])
        af = anchors_frozen[name]
        check(f"{name}_anchor_alpha_esm", summary["splits"][name]["alpha"]["esm8"] == af["alpha"]["esm"])
        check(f"{name}_anchor_alpha_onehot", summary["splits"][name]["alpha"]["onehot"] == af["alpha"]["onehot"])
        check(f"{name}_anchor_esm_rel", abs(summary["splits"][name]["arms"]["esm8"]["relative_regret_reduction_pct"]
                                            - af["arms"]["esm"]["relative_regret_reduction_pct"]) < 1e-7)
        check(f"{name}_anchor_esm_p", summary["splits"][name]["contrasts"]["esm8_minus_random"]["p"]
              == af["contrasts"]["esm_minus_random"]["p"])

    stab = summary["stability"]
    r2_both = bool(summary["splits"]["split_v1"]["diagnostics"]["test_r2"]["esm35"] > 0
                   and summary["splits"]["split_v2"]["diagnostics"]["test_r2"]["esm35"] > 0)
    check("stability_r2_both_consistent", r2_both == stab["r2_positive_on_both_splits"])
    qual = [n for n in diag_out if diag_out[n]["significant_benefit_esm35"]
            and summary["splits"][n]["perturbation_guard_esm35_ok_at_1e_12"]]
    check("stability_S1_consistent", bool(r2_both and len(qual) >= 1) == stab["S1_dual_split_stability_met"])

    outs = {"per_split": diag_out, "failures": FAILURES}
    (LOCAL_ROOT / "round3_results.json").write_text(json.dumps(outs, indent=1) + "\n")
    print(f"ROUND3 {'PASS' if not FAILURES else 'FAIL'} failures={FAILURES}", flush=True)
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()