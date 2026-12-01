#!/usr/bin/env python3
"""Round-2 independent verifier for RBM20 splice 35M (remote Linux).

Independent of run_rbm20_splice_35m.py:
  (a) fresh GPU 35M union re-extraction at batch 4 (different batch path), max abs diff
      < 1e-4 vs the frozen batch-8 cache (X_esm / h_wt / wt_masked_logprob);
  (b) scipy Cholesky ridge (independent solver), fancy-index domain one-hot, lexsort
      tie-robust evaluation, independently coded bootstrap with the same frozen seeds;
  (c) BOTH splits checked against the run summary AND against the frozen v1/v2 anchor
      summaries (esm8 / onehot / random arms).
Statistics are recomputed from the cached batch-8 embeddings (hash-asserted); the
batch-4 re-extraction is a separate representation-level check. Degenerate one-hot
raw-caliber quantities are solver-dependent: informational only.
Outputs: verification/round2_results.json, verification/round2_diag.json.
"""
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
V1 = TEAMS / "paper1_rbm20_esm_v1"
V2 = TEAMS / "paper1_rbm20_splice_v2"
ROOT = TEAMS / "paper1_rbm20_splice_35m"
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


def ridge_chol(X, y, alpha):
    g = X.T @ X + alpha * np.eye(X.shape[1])
    return cho_solve(cho_factor(g, lower=True), X.T @ y)


def pick_alpha(X, y, positions, salt):
    keys = {p: hashlib.sha256(f"{salt}_sub:{p}".encode()).hexdigest() for p in set(positions)}
    order = np.argsort([keys[p] for p in positions], kind="stable")
    cut = int(0.8 * len(order))
    res = []
    for a in ALPHAS:
        w = ridge_chol(X[order[:cut]], y[order[:cut]], a)
        res.append((float(np.mean((X[order[cut:]] @ w - y[order[cut:]]) ** 2)), a))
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


def onehot_fancy(frame, ref):
    dom_wt = ref[OFFSET:OFFSET + DOMAIN_LEN]
    x = np.zeros((len(frame), DOMAIN_LEN * 20), dtype=np.float64)
    lp = frame["pos_local"].to_numpy(dtype=int)
    alts = frame["alt"].tolist()
    rows = np.arange(len(frame))
    for j in range(DOMAIN_LEN):
        ch = np.asarray([dom_wt[j] if j != l - 1 else alts[i] for i, l in enumerate(lp)])
        cols = j * 20 + np.asarray([AA.index(c) for c in ch])
        x[rows, cols] = 1.0
    return x


def deg_audit(scores):
    s9 = np.round(scores, 9)
    vals, counts = np.unique(s9, return_counts=True)
    return {"n_unique9": int(len(vals)), "max_tie_group9": int(counts.max()),
            "max_tie_frac9": float(counts.max() / len(scores)),
            "degenerate": bool(counts.max() / len(scores) >= DEGEN_THRESHOLD)}


def reextract_batch4(protocol, ref, union, out_npz):
    import torch
    from transformers import EsmTokenizer, EsmModel, EsmForMaskedLM
    assert torch.cuda.is_available(), "CUDA required"
    torch.manual_seed(0)
    model_id = protocol["model_35m"]["hf_id"]
    tok = EsmTokenizer.from_pretrained(model_id)
    model = EsmModel.from_pretrained(model_id, torch_dtype=torch.float32).to("cuda").eval()
    lm_model = EsmForMaskedLM.from_pretrained(model_id, torch_dtype=torch.float32).to("cuda").eval()
    dim = model.config.hidden_size
    batch = 4
    seqs = union["sequence"].tolist()
    poss = union["pos"].to_numpy(dtype=int)
    n = len(seqs)
    h_mut = np.zeros((n, dim), dtype=np.float32)
    with torch.no_grad():
        for start in range(0, n, batch):
            chunk = seqs[start:start + batch]
            enc = tok(chunk, return_tensors="pt", padding=True).to("cuda")
            hidden = model(**enc).last_hidden_state
            for j in range(len(chunk)):
                p = int(poss[start + j])
                assert int(enc["input_ids"][j, p]) == tok.convert_tokens_to_ids(union.iloc[start + j]["alt"])
                h_mut[start + j] = hidden[j, p].float().cpu().numpy()
            if (start // batch) % 100 == 0:
                print(f"reextract35(b4) {start + len(chunk)}/{n}", flush=True)
        enc = tok([ref], return_tensors="pt").to("cuda")
        h_wt = model(**enc).last_hidden_state[0, 1:len(ref) + 1].float().cpu().numpy()
        masked_seqs = [ref[:p] + tok.mask_token + ref[p + 1:] for p in range(len(ref))]
        wt_logprob = np.zeros(len(ref), dtype=np.float32)
        for start in range(0, len(ref), batch):
            chunk = masked_seqs[start:start + batch]
            enc = tok(chunk, return_tensors="pt", padding=True).to("cuda")
            logits = lm_model(**enc).logits
            lp = torch.log_softmax(logits.float(), dim=-1)
            for j in range(len(chunk)):
                p = start + j
                aa_id = tok.convert_tokens_to_ids(ref[p])
                wt_logprob[p] = lp[j, p + 1, aa_id].cpu().item()
    X = np.concatenate([h_mut, h_mut - h_wt[poss - 1]], axis=1).astype(np.float32)
    np.savez(out_npz, X_esm=X, h_wt=h_wt, wt_masked_logprob=wt_logprob,
             pos=poss, hgvs=union["hgvs"].to_numpy(dtype=str))
    del model, lm_model
    torch.cuda.empty_cache()


def reextract_with_retry(protocol, ref, union, out_npz):
    import torch
    for attempt in range(120):
        try:
            reextract_batch4(protocol, ref, union, out_npz)
            return
        except torch.cuda.OutOfMemoryError:
            print(f"OOM on reextract attempt {attempt}; waiting 60s", flush=True)
            torch.cuda.empty_cache()
            time.sleep(60)
    raise RuntimeError("GPU OOM persisted after 120 retries")


def verify_split(name, scfg, protocol, frame, ref, X35, X8, emb35, y, ids_all, summary_split, anchor):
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

    Xoh = onehot_fancy(frame, ref)
    tp = frame.loc[tr, "pos"].tolist()
    a35, m35 = pick_alpha(X35[tr], y[tr], tp, salt)
    a8, m8 = pick_alpha(X8[tr], y[tr], tp, salt)
    aoh, moh = pick_alpha(Xoh[tr], y[tr], tp, salt)
    check(f"{name}_alpha_esm35", a35 == summary_split["alpha"]["esm35"], f"{a35}")
    check(f"{name}_alpha_esm8_anchor", a8 == anchor["alpha_esm"], f"{a8}")
    check(f"{name}_alpha_onehot_anchor", aoh == anchor["alpha_onehot"], f"{aoh}")
    check(f"{name}_subval_mse_esm35", abs(m35 - summary_split["subval_mse"]["esm35"]) < 1e-9)
    check(f"{name}_subval_mse_esm8_anchor", abs(m8 - anchor["subval_mse_esm"]) < 1e-9)
    check(f"{name}_subval_mse_onehot_anchor", abs(moh - anchor["subval_mse_onehot"]) < 1e-9)

    w35 = ridge_chol(X35[tr], y[tr], a35)
    w8 = ridge_chol(X8[tr], y[tr], a8)
    woh = ridge_chol(Xoh[tr], y[tr], aoh)
    raw = {"esm35": X35 @ w35, "esm8": X8 @ w8, "onehot": Xoh @ woh}
    run_npz = np.load(ROOT / f"results/{name}_test_scores.npz", allow_pickle=False)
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
                  f"run={diag['test_spearman'][a]:.6f} round2={rho:.6f} (not asserted)", flush=True)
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
                      f"run={want['relative_regret_reduction_pct']:.4f}% round2={red_j:.4f}% (not asserted)", flush=True)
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
    protocol_path = Path(__file__).resolve().parent / "rbm20_splice_35m_frozen_protocol.json"
    protocol = json.loads(protocol_path.read_text())
    recorded = (ROOT / "protocol/protocol_sha256.txt").read_text().strip()
    check("protocol_frozen", sha(protocol_path) == recorded)
    summary = json.loads((ROOT / "results/splice_35m_summary.json").read_text())
    check("protocol_frozen_in_summary", summary["protocol_sha256"] == recorded)
    inp = protocol["inputs_readonly"]
    check("embeddings_8m_sha", sha(V1 / inp["embeddings_union_8m_npz"]["path"]) == inp["embeddings_union_8m_npz"]["sha256"])
    check("union_sha", sha(V1 / "derived" / inp["union_sequences"]["file"]) == inp["union_sequences"]["sha256"])
    check("derived_sha", sha(V1 / "derived" / protocol["surface"]["derived_file"]) == protocol["surface"]["derived_sha256"])
    check("fasta_sha", sha(V1 / inp["reference_fasta"]["file"]) == inp["reference_fasta"]["sha256"])
    ref = read_fasta(V1 / inp["reference_fasta"]["file"])
    check("ref_sequence_sha", hashlib.sha256(ref.encode()).hexdigest() == inp["reference_fasta"]["sequence_sha256"])
    frame = pd.read_csv(V1 / "derived" / protocol["surface"]["derived_file"], sep="\t", float_precision="round_trip")
    union = pd.read_csv(V1 / "derived" / inp["union_sequences"]["file"], sep="\t")
    check("n_rows_positions", len(frame) == protocol["surface"]["n"] and frame["pos"].nunique() == protocol["surface"]["positions"])

    emb35 = np.load(ROOT / "results/embeddings_union_35m.npz", allow_pickle=False)
    emb8 = np.load(V1 / inp["embeddings_union_8m_npz"]["path"], allow_pickle=False)
    check("emb35_alignment", np.array_equal(emb35["pos"], union["pos"].to_numpy())
          and np.array_equal(emb35["hgvs"], union["hgvs"].to_numpy(dtype=str)) and emb35["X_esm"].shape == (1882, 960))
    check("emb8_alignment", np.array_equal(emb8["pos"], union["pos"].to_numpy())
          and np.array_equal(emb8["hgvs"], union["hgvs"].to_numpy(dtype=str)) and emb8["X_esm"].shape == (1882, 640))

    vdir = ROOT / "verification"
    vdir.mkdir(parents=True, exist_ok=True)
    b4_npz = vdir / "embeddings_union_35m_batch4.npz"
    if not b4_npz.exists():
        reextract_with_retry(protocol, ref, union, b4_npz)
    b4 = np.load(b4_npz, allow_pickle=False)
    dx = float(np.abs(b4["X_esm"] - emb35["X_esm"]).max())
    dw = float(np.abs(b4["h_wt"] - emb35["h_wt"]).max())
    dl = float(np.abs(b4["wt_masked_logprob"] - emb35["wt_masked_logprob"]).max())
    check("gpu_reextract_batch4_X", dx < 1e-4, f"maxdiff={dx:.2e}")
    check("gpu_reextract_batch4_hwt", dw < 1e-4, f"maxdiff={dw:.2e}")
    check("gpu_reextract_batch4_logprob", dl < 1e-4, f"maxdiff={dl:.2e}")

    umap = {h: i for i, h in enumerate(union["hgvs"])}
    uidx = np.asarray([umap[h] for h in frame["hgvs"]], dtype=int)
    X35 = np.ascontiguousarray(emb35["X_esm"][uidx].astype(np.float64))
    X8 = np.ascontiguousarray(emb8["X_esm"][uidx].astype(np.float64))
    y = frame["score"].to_numpy(dtype=float)
    ids_all = frame["hgvs"].astype(str).to_numpy()

    gate_audit = json.loads((ROOT / "audit/gate_audit.json").read_text())
    check("gate_audit_stage", gate_audit["stage"] == "written BEFORE any test evaluation")

    anchors_frozen = {"split_v1": json.loads((V1 / "results/splice_summary.json").read_text()),
                      "split_v2": json.loads((V2 / "results/splice_summary.json").read_text())}
    check("anchor_v1_sha", sha(V1 / "results/splice_summary.json") == inp["anchor_sources"]["v1_splice_summary"]["sha256"])
    check("anchor_v2_sha", sha(V2 / "results/splice_summary.json") == inp["anchor_sources"]["v2_splice_summary"]["sha256"])

    diag_out = {}
    for name in ["split_v1", "split_v2"]:
        diag_out[name] = verify_split(name, protocol["splits"][name], protocol, frame, ref,
                                      X35, X8, emb35, y, ids_all, summary["splits"][name],
                                      protocol["anchors_8m_reference"][name])
        af = anchors_frozen[name]
        check(f"{name}_anchor_alpha_esm", summary["splits"][name]["alpha"]["esm8"] == af["alpha"]["esm"])
        check(f"{name}_anchor_alpha_onehot", summary["splits"][name]["alpha"]["onehot"] == af["alpha"]["onehot"])
        check(f"{name}_anchor_esm_rel", abs(summary["splits"][name]["arms"]["esm8"]["relative_regret_reduction_pct"]
                                            - af["arms"]["esm"]["relative_regret_reduction_pct"]) < 1e-7)
        check(f"{name}_anchor_esm_p", summary["splits"][name]["contrasts"]["esm8_minus_random"]["p"]
              == af["contrasts"]["esm_minus_random"]["p"])

    stab = summary["stability"]
    r2_both = bool(diag_out["split_v1"]["arms_reduction_pct"] is not None
                   and summary["splits"]["split_v1"]["diagnostics"]["test_r2"]["esm35"] > 0
                   and summary["splits"]["split_v2"]["diagnostics"]["test_r2"]["esm35"] > 0)
    check("stability_r2_both_consistent", r2_both == stab["r2_positive_on_both_splits"])
    qual = [n for n in diag_out if diag_out[n]["significant_benefit_esm35"]
            and summary["splits"][n]["perturbation_guard_esm35_ok_at_1e_12"]]
    check("stability_S1_consistent", bool(r2_both and len(qual) >= 1) == stab["S1_dual_split_stability_met"])

    outs = {"gpu_reextract_maxdiff": {"X_esm": dx, "h_wt": dw, "wt_masked_logprob": dl},
            "per_split": diag_out, "failures": FAILURES}
    (vdir / "round2_results.json").write_text(json.dumps(outs, indent=1) + "\n")
    (vdir / "round2_diag.json").write_text(json.dumps({"n_checks_approx": "see log", "failures": FAILURES}, indent=1) + "\n")
    print(f"ROUND2 {'PASS' if not FAILURES else 'FAIL'} failures={FAILURES}", flush=True)
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()