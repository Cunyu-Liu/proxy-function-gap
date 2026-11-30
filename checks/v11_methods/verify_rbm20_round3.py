#!/usr/bin/env python3
"""Round-3 independent verifier for the RBM20 ESM2 surfaces (local macOS).

Independent of run_rbm20_esm.py and verify_rbm20_round2.py. Uses scipy OpenBLAS
(blas.dgemm/dgemv + cho_factor/cho_solve) and scipy.sparse one-hot gram to avoid the
known-unreliable Apple Accelerate numpy large matmul. Reads downloaded artifacts from
LOCAL_ROOT (default /tmp/rbm20_round3): derived tsv.gz, embeddings_union.npz,
{surface}_test_scores.npz, {surface}_summary.json, protocol, raw fasta.
No GPU: embeddings taken as cached (round 2 already re-extracted them on GPU).
Checks alpha/gates/arms/CI/p/significance/degeneracy/R2/Spearman/q4/perturbation.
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

LOCAL_ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else "/tmp/rbm20_round3")
SEEDS = list(range(20261130, 20261330))
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
AA = "ACDEFGHIKLMNPQRSTVWY"
SALT = "20261130rbm20"
OFFSET = 838
DOMAIN_LEN = 107
JITTER_SEED = 20261137
PERM_SEED = 20261138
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


def pick_alpha(X, y, positions):
    keys = {p: hashlib.sha256(f"{SALT}_sub:{p}".encode()).hexdigest() for p in set(positions)}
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


def verify_surface(protocol, nm, emb, ref):
    cfg = protocol["surfaces"][nm]
    summary = json.loads((LOCAL_ROOT / f"{nm}_summary.json").read_text())
    dpath = LOCAL_ROOT / cfg["derived_file"]
    check(f"{nm}:derived_sha", sha(dpath) == cfg["derived_sha256"])
    frame = pd.read_csv(dpath, sep="\t", float_precision="round_trip")
    check(f"{nm}:n", len(frame) == cfg["n"] and frame["pos"].nunique() == cfg["positions"])
    for r in frame.itertuples():
        assert ref[int(r.pos) - 1] == r.ref
        assert r.sequence == ref[:int(r.pos) - 1] + r.alt + ref[int(r.pos):]

    pos_order = sorted(frame["pos"].unique(), key=lambda p: hashlib.sha256(f"{SALT}:{p}".encode()).hexdigest())
    ntr, ndv = int(round(len(pos_order) * 0.7)), int(round(len(pos_order) * 0.15))
    tr_p, dv_p = set(pos_order[:ntr]), set(pos_order[ntr:ntr + ndv])
    tr = frame["pos"].isin(tr_p).to_numpy()
    dv = frame["pos"].isin(dv_p).to_numpy()
    te = ~(tr | dv)
    check(f"{nm}:split_counts", int(tr.sum()) == summary["train_variants"]
          and int(dv.sum()) == summary["dev_variants"] and int(te.sum()) == summary["test_variants"])

    union = pd.read_csv(LOCAL_ROOT / protocol["source"]["union_sequences"]["file"], sep="\t")
    umap = {h: i for i, h in enumerate(union["hgvs"])}
    uidx = np.asarray([umap[h] for h in frame["hgvs"]], dtype=int)
    X_esm = np.ascontiguousarray(emb["X_esm"][uidx].astype(np.float64))
    Xoh_sp = onehot_sparse(frame, ref)
    y = frame["score"].to_numpy(dtype=float)
    ids_all = frame["hgvs"].astype(str).to_numpy()

    a_esm, mse_esm = pick_alpha(X_esm[tr], y[tr], frame.loc[tr, "pos"].tolist())
    Xoh_tr = Xoh_sp[tr]
    g_oh = (Xoh_tr.T @ Xoh_tr).toarray()
    res_oh = []
    keys = {p: hashlib.sha256(f"{SALT}_sub:{p}".encode()).hexdigest() for p in set(frame.loc[tr, "pos"])}
    order = np.argsort([keys[p] for p in frame.loc[tr, "pos"].tolist()], kind="stable")
    cut = int(0.8 * len(order))
    Xoh_sub_tr = Xoh_sp[tr][order[:cut]]
    Xoh_sub_va = Xoh_sp[tr][order[cut:]]
    y_sub_tr, y_sub_va = y[tr][order[:cut]], y[tr][order[cut:]]
    g_sub = (Xoh_sub_tr.T @ Xoh_sub_tr).toarray()
    for a in ALPHAS:
        w = cho_solve(cho_factor(g_sub + a * np.eye(DOMAIN_LEN * 20), lower=True),
                      Xoh_sub_tr.T @ y_sub_tr)
        res_oh.append((float(np.mean((Xoh_sub_va @ w - y_sub_va) ** 2)), a))
    mse_oh, a_oh = min(res_oh)
    check(f"{nm}:alpha_match", a_esm == summary["alpha"]["esm"] and a_oh == summary["alpha"]["onehot"],
          f"esm={a_esm} oh={a_oh}")
    check(f"{nm}:subval_mse", abs(mse_esm - summary["subval_mse"]["esm"]) < 1e-9
          and abs(mse_oh - summary["subval_mse"]["onehot"]) < 1e-9)

    w_esm = ridge_ob(X_esm[tr], y[tr], a_esm)
    w_oh = cho_solve(cho_factor(g_oh + a_oh * np.eye(DOMAIN_LEN * 20), lower=True), Xoh_tr.T @ y[tr])
    s_esm_raw = blas.dgemv(1.0, X_esm, w_esm)
    s_oh_raw = np.asarray(Xoh_sp @ w_oh).ravel()

    run_npz = np.load(LOCAL_ROOT / f"{nm}_test_scores.npz", allow_pickle=False)
    d1 = float(np.abs(s_esm_raw[te] - run_npz["s_esm"]).max())
    d2 = float(np.abs(s_oh_raw[te] - run_npz["s_onehot"]).max())
    d3 = float(np.abs(s_esm_raw[dv] - run_npz["s_esm_dev"]).max())
    d4 = float(np.abs(s_oh_raw[dv] - run_npz["s_onehot_dev"]).max())
    check(f"{nm}:scores_reproduce", max(d1, d2, d3, d4) < 1e-5, f"maxdiff={max(d1, d2, d3, d4):.2e}")

    s_esm = np.round(s_esm_raw, 9)
    s_oh = np.round(s_oh_raw, 9)
    r_esm = recall_tr(y[dv], s_esm[dv], ids_all[dv])
    r_oh = recall_tr(y[dv], s_oh[dv], ids_all[dv])
    dv_perms = perms_for(int(dv.sum()), SEEDS)
    dev_esm = regret_mean(y[dv], s_esm[dv], ids_all[dv], dv_perms)
    dev_oh = regret_mean(y[dv], s_oh[dv], ids_all[dv], dv_perms)
    trusts = bool(r_esm > r_oh and dev_esm < dev_oh)
    g = summary["gate_v1"]
    check(f"{nm}:gate_v1_match", trusts == g["trusts_esm"]
          and abs(r_esm - g["esm_tail_recall"]) < 1e-12 and abs(r_oh - g["onehot_tail_recall"]) < 1e-12
          and abs(dev_esm - g["esm_dev_regret"]) < 1e-9 and abs(dev_oh - g["onehot_dev_regret"]) < 1e-9,
          f"trusts={trusts} recall {r_esm:.4f}/{r_oh:.4f}")
    oh_dev_d9 = int(np.unique(np.round(s_oh_raw[dv], 9)).size)
    trusts_da = bool(dev_esm < dev_oh) if oh_dev_d9 <= 1 else trusts
    check(f"{nm}:gate_da_match", trusts_da == summary["gate_degeneracy_aware_secondary"]["trusts_esm"]
          and oh_dev_d9 == summary["gate_degeneracy_aware_secondary"]["onehot_dev_distinct_round9"])

    ty, tids = y[te], ids_all[te]
    tpos = frame["pos"].to_numpy()[te]
    tperms = perms_for(len(ty), SEEDS)
    arms = {"esm": s_esm[te], "onehot": s_oh[te], "random": None,
            "rgs": s_esm[te] if trusts else s_oh[te],
            "rgs_da": s_esm[te] if trusts_da else s_oh[te]}
    means, chosens = {}, {}
    for a, sc in arms.items():
        regs, ch = regret_and_chosen(ty, sc, tids, tperms)
        means[a] = float(regs.mean())
        chosens[a] = (regs, ch)
    rr = means["random"]
    for a in arms:
        want = summary["arms"][a]
        red = 100.0 * (rr - means[a]) / rr
        check(f"{nm}:arm_{a}_mean", abs(means[a] - want["mean_regret"]) < 1e-9)
        check(f"{nm}:arm_{a}_reduction", abs(red - want["relative_regret_reduction_pct"]) < 1e-7,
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
            print(f"{nm} boot {b}/{reps}", flush=True)
    for a in arms:
        ci = np.percentile(boot[a], [2.5, 97.5])
        want = summary["arms"][a]["regret_ci95"]
        check(f"{nm}:arm_{a}_ci", abs(ci[0] - want[0]) < 1e-9 and abs(ci[1] - want[1]) < 1e-9)
    for cname, (a, bnm) in {"rgs_minus_random": ("random", "rgs"), "esm_minus_random": ("random", "esm"),
                            "onehot_minus_random": ("random", "onehot"), "rgs_minus_onehot": ("onehot", "rgs"),
                            "rgs_minus_esm": ("esm", "rgs"), "rgs_da_minus_random": ("random", "rgs_da")}.items():
        dist = boot[bnm] - boot[a]
        ci = np.percentile(dist, [2.5, 97.5])
        p = sign_p(dist, reps)
        want = summary["contrasts"][cname]
        check(f"{nm}:contrast_{cname}", abs(ci[0] - want["ci95"][0]) < 1e-9
              and abs(ci[1] - want["ci95"][1]) < 1e-9 and abs(p - want["p"]) < 1e-12,
              f"CI[{ci[0]:.4f},{ci[1]:.4f}] p={p:.4f}")
    sig = bool(summary["contrasts"]["rgs_minus_random"]["ci95"][1] < 0 and summary["contrasts"]["rgs_minus_random"]["p"] < 0.05)
    check(f"{nm}:significant_benefit_consistent", sig == summary["significant_benefit"])

    diag = summary["diagnostics"]
    for a, raw in [("esm", s_esm_raw[te]), ("onehot", s_oh_raw[te])]:
        dr, d9 = int(np.unique(raw).size), int(np.unique(np.round(raw, 9)).size)
        if d9 <= 1:
            check(f"{nm}:distinct_{a}_round9", d9 == diag["distinct_test_scores"][a]["round9"],
                  f"round9={d9} raw_observed={dr} (solver-dependent)")
        else:
            check(f"{nm}:distinct_{a}", dr == diag["distinct_test_scores"][a]["raw"]
                  and d9 == diag["distinct_test_scores"][a]["round9"], f"raw={dr} round9={d9}")
        r2 = 1 - float(((ty - raw) ** 2).sum()) / float(((ty - ty.mean()) ** 2).sum())
        check(f"{nm}:r2_{a}", abs(r2 - diag["test_r2"][a]) < 1e-8, f"{r2:.6f}")
        rho = spearman_ind(raw, ty)
        if d9 <= 1:
            print(f"INFO {nm}:spearman_{a} degenerate arm raw-caliber solver-dependent: "
                  f"run={diag['test_spearman'][a]:.6f} round3={rho:.6f} (not asserted; GBA1 §6.1 precedent)", flush=True)
        else:
            check(f"{nm}:spearman_{a}", abs(rho - diag["test_spearman"][a]) < 1e-9, f"{rho:.6f}")

    # perturbation table (raw caliber, v1 gate); degenerate RGS arm -> solver-dependent informational
    rgs_degenerate = (not trusts) and int(np.unique(np.round(s_oh_raw[te], 9)).size) <= 1
    for jitter in [0.0, 1e-12, 1e-10]:
        jr = np.random.default_rng(JITTER_SEED)
        if jitter == 0.0:
            se, so = s_esm_raw[te], s_oh_raw[te]
        else:
            se = s_esm_raw[te] + jr.uniform(-jitter, jitter, size=len(ty))
            so = s_oh_raw[te] + jr.uniform(-jitter, jitter, size=len(ty))
        rgs_j = se if trusts else so
        reg_j = regret_mean(ty, rgs_j, tids, tperms)
        want = diag["perturbation_table_raw_caliber"][str(jitter)]
        red_j = 100 * (rr - reg_j) / rr
        if abs(reg_j - want["rgs_mean_regret"]) < 1e-9:
            check(f"{nm}:perturb_{jitter}", True, f"{red_j:.4f}%")
        elif rgs_degenerate:
            print(f"INFO {nm}:perturb_{jitter} degenerate RGS arm raw-caliber solver-dependent: "
                  f"run={want['relative_regret_reduction_pct']:.4f}% round3={red_j:.4f}% (not asserted)", flush=True)
        else:
            check(f"{nm}:perturb_{jitter}", False, f"{red_j:.4f}% vs {want['relative_regret_reduction_pct']:.4f}%")

    # q4 predictability
    pindex = {p: k for k, p in enumerate(plist)}
    pos_regret = {a: np.zeros(len(plist)) for a in ["random", "rgs"]}
    pos_count = np.zeros(len(plist))
    for k in range(len(SEEDS)):
        for a in ["random", "rgs"]:
            regs, ch = chosens[a]
            pos_regret[a][pindex[tpos[ch[k]]]] += regs[k]
    for p in tpos:
        pos_count[pindex[p]] += 1
    red_pos = pos_regret["random"] / len(SEEDS) - pos_regret["rgs"] / len(SEEDS)
    coverage = np.asarray([emb["wt_masked_logprob"][p - 1] for p in plist], dtype=float)
    rho = spearman_ind(red_pos, coverage)
    prng = np.random.default_rng(PERM_SEED)
    nperm = 10000
    cnt = 0
    for _ in range(nperm):
        if abs(spearman_ind(red_pos, prng.permutation(coverage))) >= abs(rho):
            cnt += 1
    perm_p = (cnt + 1) / (nperm + 1)
    q4 = summary["predictability_q4"]
    check(f"{nm}:q4_rho", abs(rho - q4["spearman_rho"]) < 1e-9, f"{rho:.6f}")
    check(f"{nm}:q4_perm_p", abs(perm_p - q4["permutation_p_two_sided"]) < 1e-12, f"{perm_p:.6f}")

    return {"surface": nm, "failures": [f for f in FAILURES if f.startswith(nm)],
            "score_maxdiff": max(d1, d2, d3, d4), "gate_v1": trusts, "gate_da": trusts_da,
            "significant_benefit": sig,
            "arms_reduction_pct": {a: 100.0 * (rr - means[a]) / rr for a in arms}}


def main():
    protocol = json.loads((LOCAL_ROOT / "rbm20_esm_frozen_protocol.json").read_text())
    ref = read_fasta(LOCAL_ROOT / "Q5T481.fasta")
    check("ref_sha", hashlib.sha256(ref.encode()).hexdigest() == protocol["source"]["reference"]["sequence_sha256"])
    emb = np.load(LOCAL_ROOT / "embeddings_union.npz", allow_pickle=False)
    outs = {"surfaces": {}}
    for nm in ["splice", "loc"]:
        outs["surfaces"][nm] = verify_surface(protocol, nm, emb, ref)
    # decoupling recompute
    sp = pd.read_csv(LOCAL_ROOT / protocol["surfaces"]["splice"]["derived_file"], sep="\t", float_precision="round_trip")
    lc = pd.read_csv(LOCAL_ROOT / protocol["surfaces"]["loc"]["derived_file"], sep="\t", float_precision="round_trip")
    spd = {r.hgvs: r.score for r in sp.itertuples()}
    lcd = {r.hgvs: r.score for r in lc.itertuples()}
    shared = sorted(set(spd) & set(lcd))
    rho = spearman_ind([spd[h] for h in shared], [lcd[h] for h in shared])
    dec = json.loads((LOCAL_ROOT / "decoupling.json").read_text())
    check("decoupling_rho", abs(rho - dec["cross_endpoint_spearman_all"]) < 1e-9, f"{rho:.6f}")
    outs["failures"] = FAILURES
    (LOCAL_ROOT / "round3_diag.json").write_text(json.dumps(outs, indent=1) + "\n")
    print(f"ROUND3 {'PASS' if not FAILURES else 'FAIL'} failures={FAILURES}", flush=True)
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()