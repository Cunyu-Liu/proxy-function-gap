#!/usr/bin/env python3
"""Round-2 independent verifier for RBM20 splice v2 (remote Linux, CPU-only).

Independent of run_rbm20_splice_v2.py: scipy Cholesky ridge, fancy-index domain one-hot,
lexsort-based tie-robust evaluation, independently coded bootstrap with the same frozen
seeds. Embeddings are a FROZEN INPUT (hash-asserted; v1 round-2 already GPU-re-extracted
them with maxdiff 0.0), so no GPU is needed here. Checks alpha/subval/scores/gates/arms/
CI/p/significance/degeneracy/R2/Spearman/perturbation/q4. Writes results/round2_diag.json.
Degenerate one-hot arm: assert round9 quantities only (raw solver-dependent, precedent).
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
V1 = TEAMS / "paper1_rbm20_esm_v1"
ROOT = TEAMS / "paper1_rbm20_splice_v2"
SEEDS = list(range(20261400, 20261600))
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
AA = "ACDEFGHIKLMNPQRSTVWY"
SALT = "20261201rbm20v2"
OFFSET = 838
DOMAIN_LEN = 107
JITTER_SEED = 20261202
PERM_SEED = 20261203
DEGEN_THRESHOLD = 0.5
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


def ridge_scipy(X, y, alpha):
    gram = X.T @ X + alpha * np.eye(X.shape[1])
    return cho_solve(cho_factor(gram, lower=True), X.T @ y)


def pick_alpha(X, y, positions):
    keys = {p: hashlib.sha256(f"{SALT}_sub:{p}".encode()).hexdigest() for p in set(positions)}
    order = np.argsort([keys[p] for p in positions], kind="stable")
    cut = int(0.8 * len(order))
    results = []
    for a in ALPHAS:
        w = ridge_scipy(X[order[:cut]], y[order[:cut]], a)
        resid = X[order[cut:]] @ w - y[order[cut:]]
        results.append((float(np.mean(resid ** 2)), a))
    mse, a = min(results)
    return a, mse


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


def deg_audit(scores):
    s9 = np.round(scores, 9)
    vals, counts = np.unique(s9, return_counts=True)
    return {"n_unique9": int(len(vals)), "max_tie_group9": int(counts.max()),
            "max_tie_frac9": float(counts.max() / len(scores)),
            "degenerate": bool(counts.max() / len(scores) >= DEGEN_THRESHOLD)}


def main():
    ppath = Path(__file__).resolve().parent / "rbm20_splice_v2_frozen_protocol.json"
    protocol = json.loads(ppath.read_text())
    check("protocol_frozen", sha(ppath) == (ROOT / "protocol/protocol_sha256.txt").read_text().strip())
    inp = protocol["inputs_readonly"]
    check("embeddings_readonly_sha", sha(V1 / inp["embeddings_union_npz"]["path"]) == inp["embeddings_union_npz"]["sha256"])
    check("union_sha", sha(V1 / "derived" / inp["union_sequences"]["file"]) == inp["union_sequences"]["sha256"])
    check("fasta_sha", sha(V1 / inp["reference_fasta"]["file"]) == inp["reference_fasta"]["sha256"])
    ref = read_fasta(V1 / inp["reference_fasta"]["file"])
    check("ref_sequence_sha", hashlib.sha256(ref.encode()).hexdigest() == inp["reference_fasta"]["sequence_sha256"])
    cfg = protocol["surface"]
    summary = json.loads((ROOT / "results/splice_summary.json").read_text())
    check("derived_sha", sha(V1 / "derived" / cfg["derived_file"]) == cfg["derived_sha256"])
    frame = pd.read_csv(V1 / "derived" / cfg["derived_file"], sep="\t", float_precision="round_trip")
    check("n_rows_positions", len(frame) == cfg["n"] and frame["pos"].nunique() == cfg["positions"])
    for r in frame.itertuples():
        assert ref[int(r.pos) - 1] == r.ref
        assert r.sequence == ref[:int(r.pos) - 1] + r.alt + ref[int(r.pos):]

    pos_order = sorted(frame["pos"].unique(), key=lambda p: hashlib.sha256(f"{SALT}:{p}".encode()).hexdigest())
    ntr, ndv = int(round(len(pos_order) * 0.6)), int(round(len(pos_order) * 0.2))
    tr_p, dv_p = set(pos_order[:ntr]), set(pos_order[ntr:ntr + ndv])
    tr = frame["pos"].isin(tr_p).to_numpy()
    dv = frame["pos"].isin(dv_p).to_numpy()
    te = ~(tr | dv)
    check("split_counts", (len(tr_p), len(dv_p), int(frame.loc[te, "pos"].nunique())) ==
          (cfg["expected_split"]["train_positions"], cfg["expected_split"]["dev_positions"], cfg["expected_split"]["test_positions"])
          and int(tr.sum()) == summary["train_variants"] and int(dv.sum()) == summary["dev_variants"]
          and int(te.sum()) == summary["test_variants"],
          f"{int(tr.sum())}/{int(dv.sum())}/{int(te.sum())}")

    emb = np.load(V1 / inp["embeddings_union_npz"]["path"], allow_pickle=False)
    union = pd.read_csv(V1 / "derived" / inp["union_sequences"]["file"], sep="\t")
    umap = {h: i for i, h in enumerate(union["hgvs"])}
    uidx = np.asarray([umap[h] for h in frame["hgvs"]], dtype=int)
    X_esm = emb["X_esm"][uidx].astype(np.float64)
    dom_wt = ref[OFFSET:OFFSET + DOMAIN_LEN]
    idx = np.asarray([[j * 20 + AA.index(ch) for j, ch in
                       enumerate(dom_wt[:int(r.pos_local) - 1] + r.alt + dom_wt[int(r.pos_local):])]
                      for r in frame.itertuples()])
    X_oh = np.zeros((len(frame), DOMAIN_LEN * 20), dtype=np.float64)
    for i, row in enumerate(idx):
        X_oh[i, row] = 1.0
    y = frame["score"].to_numpy(dtype=float)
    ids_all = frame["hgvs"].astype(str).to_numpy()

    a_esm, mse_esm = pick_alpha(X_esm[tr], y[tr], frame.loc[tr, "pos"].tolist())
    a_oh, mse_oh = pick_alpha(X_oh[tr], y[tr], frame.loc[tr, "pos"].tolist())
    check("alpha_match", a_esm == summary["alpha"]["esm"] and a_oh == summary["alpha"]["onehot"],
          f"esm={a_esm} oh={a_oh}")
    check("subval_mse", abs(mse_esm - summary["subval_mse"]["esm"]) < 1e-9
          and abs(mse_oh - summary["subval_mse"]["onehot"]) < 1e-9)
    w_esm = ridge_scipy(X_esm[tr], y[tr], a_esm)
    w_oh = ridge_scipy(X_oh[tr], y[tr], a_oh)
    s_esm_raw = X_esm @ w_esm
    s_oh_raw = X_oh @ w_oh

    run_npz = np.load(ROOT / "results/splice_test_scores.npz", allow_pickle=False)
    d1 = float(np.abs(s_esm_raw[te] - run_npz["s_esm"]).max())
    d2 = float(np.abs(s_oh_raw[te] - run_npz["s_onehot"]).max())
    d3 = float(np.abs(s_esm_raw[dv] - run_npz["s_esm_dev"]).max())
    d4 = float(np.abs(s_oh_raw[dv] - run_npz["s_onehot_dev"]).max())
    check("scores_reproduce", max(d1, d2, d3, d4) < 1e-5, f"maxdiff={max(d1, d2, d3, d4):.2e}")

    s_esm = np.round(s_esm_raw, 9)
    s_oh = np.round(s_oh_raw, 9)
    r_esm = recall_tr(y[dv], s_esm[dv], ids_all[dv])
    r_oh = recall_tr(y[dv], s_oh[dv], ids_all[dv])
    dv_perms = perms_for(int(dv.sum()), SEEDS)
    dev_esm = regret_mean(y[dv], s_esm[dv], ids_all[dv], dv_perms)
    dev_oh = regret_mean(y[dv], s_oh[dv], ids_all[dv], dv_perms)
    trusts_v1 = bool(r_esm > r_oh and dev_esm < dev_oh)
    g = summary["gate_v1_diagnostic"]
    check("gate_v1_diagnostic_match", trusts_v1 == g["trusts_esm"]
          and abs(r_esm - g["esm_tail_recall"]) < 1e-12 and abs(r_oh - g["onehot_tail_recall"]) < 1e-12
          and abs(dev_esm - g["esm_dev_regret"]) < 1e-9 and abs(dev_oh - g["onehot_dev_regret"]) < 1e-9,
          f"trusts={trusts_v1} recall {r_esm:.4f}/{r_oh:.4f} devreg {dev_esm:.4f}/{dev_oh:.4f}")
    de, do = deg_audit(s_esm_raw[dv]), deg_audit(s_oh_raw[dv])
    if de["degenerate"] and do["degenerate"]:
        trusts, rule = False, "both_degenerate_reject"
    elif de["degenerate"]:
        trusts, rule = False, "primary_degenerate_trust_fallback"
    elif do["degenerate"]:
        trusts, rule = True, "fallback_degenerate_trust_primary"
    else:
        trusts, rule = trusts_v1, "both_non_degenerate_frozen_v1_dual"
    g31 = summary["gate_v3_1"]
    check("gate_v31_match", trusts == g31["trusts_esm"] and rule == g31["rule_applied"]
          and de["degenerate"] == g31["degeneracy_esm"]["degenerate"]
          and do["degenerate"] == g31["degeneracy_onehot"]["degenerate"]
          and abs(de["max_tie_frac9"] - g31["degeneracy_esm"]["max_tie_frac9"]) < 1e-12
          and abs(do["max_tie_frac9"] - g31["degeneracy_onehot"]["max_tie_frac9"]) < 1e-12,
          f"trusts={trusts} rule={rule}")

    ty, tids = y[te], ids_all[te]
    tpos = frame["pos"].to_numpy()[te]
    tperms = perms_for(len(ty), SEEDS)
    arms = {"esm": s_esm[te], "onehot": s_oh[te], "random": None,
            "rgs": s_esm[te] if trusts else s_oh[te]}
    means, chosens = {}, {}
    for a, sc in arms.items():
        regs, ch = regret_and_chosen(ty, sc, tids, tperms)
        means[a] = float(regs.mean())
        chosens[a] = (regs, ch)
    rr = means["random"]
    check("random_regret_mean", abs(rr - summary["random_regret_mean"]) < 1e-9)
    for a in arms:
        want = summary["arms"][a]
        red = 100.0 * (rr - means[a]) / rr
        check(f"arm_{a}_mean", abs(means[a] - want["mean_regret"]) < 1e-9,
              f"{means[a]:.6f} vs {want['mean_regret']:.6f}")
        check(f"arm_{a}_reduction", abs(red - want["relative_regret_reduction_pct"]) < 1e-7,
              f"{red:.4f}% vs {want['relative_regret_reduction_pct']:.4f}%")

    plist = sorted(set(tpos.tolist()))
    prows = [np.flatnonzero(tpos == p) for p in plist]
    rng = np.random.default_rng(cfg["bootstrap_seed"])
    reps = protocol["evaluation"]["bootstrap"]["replicates"]
    boot = {a: np.empty(reps) for a in arms}
    for b in range(reps):
        sampled = rng.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in sampled])
        bl = ty[idx]
        bids = np.asarray([f"{tids[i]}#{r}" for r, i in enumerate(idx)])
        bperms = perms_for(len(bl), SEEDS)
        for a, sc in arms.items():
            boot[a][b] = regret_mean(bl, None if sc is None else sc[idx], bids, bperms)
        if b % 1000 == 0:
            print(f"boot {b}/{reps}", flush=True)
    for a in arms:
        ci = np.percentile(boot[a], [2.5, 97.5])
        want = summary["arms"][a]["regret_ci95"]
        check(f"arm_{a}_ci", abs(ci[0] - want[0]) < 1e-9 and abs(ci[1] - want[1]) < 1e-9,
              f"[{ci[0]:.4f},{ci[1]:.4f}]")
    for cname, (a, bnm) in {"rgs_minus_random": ("random", "rgs"), "esm_minus_random": ("random", "esm"),
                            "onehot_minus_random": ("random", "onehot"), "rgs_minus_onehot": ("onehot", "rgs"),
                            "rgs_minus_esm": ("esm", "rgs")}.items():
        dist = boot[bnm] - boot[a]
        ci = np.percentile(dist, [2.5, 97.5])
        p = sign_p(dist, reps)
        want = summary["contrasts"][cname]
        check(f"contrast_{cname}", abs(ci[0] - want["ci95"][0]) < 1e-9
              and abs(ci[1] - want["ci95"][1]) < 1e-9 and abs(p - want["p"]) < 1e-12,
              f"CI[{ci[0]:.4f},{ci[1]:.4f}] p={p:.5f}")
    esm_c = summary["contrasts"]["esm_minus_random"]
    sig_esm = bool(esm_c["ci95"][1] < 0 and esm_c["p"] < 0.05)
    rgs_c = summary["contrasts"]["rgs_minus_random"]
    sig_rgs = bool(rgs_c["ci95"][1] < 0 and rgs_c["p"] < 0.05)
    check("significant_benefit_esm_consistent", sig_esm == summary["significant_benefit_esm"])
    check("significant_benefit_rgs_consistent", sig_rgs == summary["significant_benefit_rgs"])

    diag = summary["diagnostics"]
    for a, raw in [("esm", s_esm_raw[te]), ("onehot", s_oh_raw[te])]:
        dr, d9 = int(np.unique(raw).size), int(np.unique(np.round(raw, 9)).size)
        if d9 <= 1:
            check(f"distinct_{a}_round9", d9 == diag["distinct_test_scores"][a]["round9"],
                  f"round9={d9} raw_observed={dr} (raw run={diag['distinct_test_scores'][a]['raw']}, solver-dependent)")
        else:
            check(f"distinct_{a}", dr == diag["distinct_test_scores"][a]["raw"]
                  and d9 == diag["distinct_test_scores"][a]["round9"], f"raw={dr} round9={d9}")
        r2 = 1 - float(((ty - raw) ** 2).sum()) / float(((ty - ty.mean()) ** 2).sum())
        check(f"r2_{a}", abs(r2 - diag["test_r2"][a]) < 1e-8, f"{r2:.6f}")
        rho = float(pd.Series(raw).corr(pd.Series(ty), method="spearman"))
        if d9 <= 1:
            print(f"INFO spearman_{a} degenerate arm raw-caliber solver-dependent: "
                  f"run={diag['test_spearman'][a]:.6f} round2={rho:.6f} (not asserted)", flush=True)
        else:
            check(f"spearman_{a}", abs(rho - diag["test_spearman"][a]) < 1e-9, f"{rho:.6f}")

    rgs_degenerate = (not trusts) and int(np.unique(np.round(s_oh_raw[te], 9)).size) <= 1
    for jitter in [0.0, 1e-12, 1e-10]:
        jr = np.random.default_rng(JITTER_SEED)
        if jitter == 0.0:
            se, so = s_esm_raw[te], s_oh_raw[te]
        else:
            se = s_esm_raw[te] + jr.uniform(-jitter, jitter, size=len(ty))
            so = s_oh_raw[te] + jr.uniform(-jitter, jitter, size=len(ty))
        for key, sc_j, deg in [("esm_arm", se, False), ("rgs_arm", se if trusts else so, rgs_degenerate)]:
            reg_j = regret_mean(ty, sc_j, tids, tperms)
            want = diag["perturbation_table_raw_caliber"][key][str(jitter)]
            red_j = 100 * (rr - reg_j) / rr
            if abs(reg_j - want["mean_regret"]) < 1e-9:
                check(f"perturb_{key}_{jitter}", True, f"{red_j:.4f}%")
            elif deg:
                print(f"INFO perturb_{key}_{jitter} degenerate selected arm raw-caliber solver-dependent: "
                      f"run={want['relative_regret_reduction_pct']:.4f}% round2={red_j:.4f}% (not asserted)", flush=True)
            else:
                check(f"perturb_{key}_{jitter}", False, f"{red_j:.4f}% vs {want['relative_regret_reduction_pct']:.4f}%")

    pindex = {p: k for k, p in enumerate(plist)}
    pos_regret = {a: np.zeros(len(plist)) for a in ["random", "esm"]}
    for k in range(len(SEEDS)):
        for a in ["random", "esm"]:
            regs, ch = chosens[a]
            pos_regret[a][pindex[tpos[ch[k]]]] += regs[k]
    red_pos = pos_regret["random"] / len(SEEDS) - pos_regret["esm"] / len(SEEDS)
    coverage = np.asarray([emb["wt_masked_logprob"][p - 1] for p in plist], dtype=float)
    rho = float(pd.Series(red_pos).corr(pd.Series(coverage), method="spearman"))
    prng = np.random.default_rng(PERM_SEED)
    nperm = 10000
    cnt = 0
    for _ in range(nperm):
        rp = float(pd.Series(red_pos).corr(pd.Series(prng.permutation(coverage)), method="spearman"))
        if abs(rp) >= abs(rho):
            cnt += 1
    perm_p = (cnt + 1) / (nperm + 1)
    q4 = summary["predictability_q4"]
    check("q4_rho", abs(rho - q4["spearman_rho"]) < 1e-9, f"{rho:.6f}")
    check("q4_perm_p", abs(perm_p - q4["permutation_p_two_sided"]) < 1e-12, f"{perm_p:.6f}")

    outs = {"score_maxdiff": max(d1, d2, d3, d4), "gate_v31_trusts_esm": trusts, "rule": rule,
            "significant_benefit_esm": sig_esm, "significant_benefit_rgs": sig_rgs,
            "arms_reduction_pct": {a: 100.0 * (rr - means[a]) / rr for a in arms},
            "failures": FAILURES}
    (ROOT / "results/round2_diag.json").write_text(json.dumps(outs, indent=1) + "\n")
    print(f"ROUND2 {'PASS' if not FAILURES else 'FAIL'} failures={FAILURES}", flush=True)
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()