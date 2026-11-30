#!/usr/bin/env python3
"""Round-2 independent verifier for the ESM2 external-benefit surfaces (remote Linux).

Independent of esm_common.py: fresh GPU embedding re-extraction (batch 32 vs run's 16),
scipy Cholesky ridge, np.eye-based one-hot construction, lexsort-based tie-robust
evaluation, independently coded bootstrap with the same frozen seeds. Checks:
  (a) embeddings reproduce cached npz (max abs diff < 1e-4)
  (b) raw scores reproduce run npz (< 1e-5)
  (c) tie-robust summary numbers (reduction/CI/p/gate/diagnostics) match exactly
Writes results/round2_diag.json per surface.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
SEEDS = list(range(20261130, 20261330))
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
AA = "ACDEFGHIKLMNPQRSTVWY"

SURFACES = {
    "gba1": {"analysis_id": "paper1_gba1_esm_v1",
             "derived": "paper1_gba1_external_v1/derived/gba1_derived.tsv.gz",
             "derived_sha": "e9fc9e8e757fb5cf09775323e76197e7072e4e4f7035e21b19a9d12b10adbb4b",
             "salt": "20261130gba1", "boot_seed": 20261131, "n": 9886, "npos": 536},
    "rad51d": {"analysis_id": "paper1_rad51d_esm_v1",
               "derived": "paper1_rad51d_external_v1/derived/rad51d_derived.tsv.gz",
               "derived_sha": "b6baeb8e0d6587df5b1e2e9d3f747d83ea9fe80cff055653b61e893905e49c3a",
               "salt": "20261130rad51d", "boot_seed": 20261132, "n": 6205, "npos": 328},
}
FAILURES = []


def check(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'} {name} {detail}", flush=True)
    if not ok:
        FAILURES.append(name)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def ridge_scipy(X, y, alpha):
    gram = X.T @ X + alpha * np.eye(X.shape[1])
    return cho_solve(cho_factor(gram, lower=True), X.T @ y)


def pick_alpha(X, y, positions, salt):
    keys = {p: hashlib.sha256(f"{salt}_sub:{p}".encode()).hexdigest() for p in set(positions)}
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


def regret_mean(y, s, ids, perms):
    # oracle: max label, ties by (id, row)
    oi = np.lexsort((np.arange(len(y)), ids, -y))[0]
    ov = y[oi]
    total = 0.0
    for perm in perms:
        head = perm[:16]
        if s is None:
            sel = head[0]
        else:
            sel = head[np.lexsort((head, ids[head], -s[head]))[0]]
        total += ov - y[sel]
    return total / len(perms)


def perms_for(n, seeds):
    return [np.random.default_rng(sd).permutation(n) for sd in seeds]


def sign_p(dist, reps):
    return min(1.0, 2 * min(((dist >= 0).sum() + 1) / (reps + 1), ((dist <= 0).sum() + 1) / (reps + 1)))


def reextract_embeddings(frame, ref, model_id, batch=32):
    import torch
    from transformers import EsmTokenizer, EsmModel, EsmForMaskedLM
    assert torch.cuda.is_available()
    torch.manual_seed(0)
    tok = EsmTokenizer.from_pretrained(model_id)
    model = EsmModel.from_pretrained(model_id, torch_dtype=torch.float32).to("cuda").eval()
    lm_model = EsmForMaskedLM.from_pretrained(model_id, torch_dtype=torch.float32).to("cuda").eval()
    dim = model.config.hidden_size
    seqs = frame["sequence"].tolist()
    poss = frame["pos"].to_numpy(dtype=int)
    h_mut = np.zeros((len(seqs), dim), dtype=np.float32)
    with torch.no_grad():
        for st in range(0, len(seqs), batch):
            enc = tok(seqs[st:st + batch], return_tensors="pt", padding=True).to("cuda")
            hid = model(**enc).last_hidden_state
            for j in range(enc["input_ids"].shape[0]):
                h_mut[st + j] = hid[j, poss[st + j]].float().cpu().numpy()
        enc = tok([ref], return_tensors="pt").to("cuda")
        h_wt = model(**enc).last_hidden_state[0, 1:len(ref) + 1].float().cpu().numpy()
        masked = [ref[:p] + tok.mask_token + ref[p + 1:] for p in range(len(ref))]
        lp_out = np.zeros(len(ref), dtype=np.float32)
        for st in range(0, len(ref), batch):
            enc = tok(masked[st:st + batch], return_tensors="pt", padding=True).to("cuda")
            lp = torch.log_softmax(lm_model(**enc).logits.float(), dim=-1)
            for j in range(enc["input_ids"].shape[0]):
                p = st + j
                lp_out[p] = lp[j, p + 1, tok.convert_tokens_to_ids(ref[p])].cpu().item()
    X = np.concatenate([h_mut, h_mut - h_wt[poss - 1]], axis=1).astype(np.float32)
    return X, lp_out


def verify(surface):
    cfg = SURFACES[surface]
    root = TEAMS / cfg["analysis_id"]
    summary = json.loads((root / "results/summary.json").read_text())
    protocol = json.loads((Path(__file__).resolve().parent / f"{surface}_esm_frozen_protocol.json").read_text())
    check(f"{surface}:protocol_frozen", sha(Path(__file__).resolve().parent / f"{surface}_esm_frozen_protocol.json")
          == (root / "protocol/protocol_sha256.txt").read_text().strip())
    dpath = TEAMS / cfg["derived"]
    check(f"{surface}:derived_readonly", sha(dpath) == cfg["derived_sha"])
    frame = pd.read_csv(dpath, sep="\t")
    check(f"{surface}:n", len(frame) == cfg["n"] and frame["pos"].nunique() == cfg["npos"])

    wt = frame.groupby("pos")["ref"].first()
    ref = "".join(wt[p] for p in range(1, cfg["npos"] + 1))
    check(f"{surface}:wt_sha", hashlib.sha256(ref.encode()).hexdigest() == protocol["source"]["reference"]["sequence_sha256"])

    salt = cfg["salt"]
    pos_order = sorted(frame["pos"].unique(), key=lambda p: hashlib.sha256(f"{salt}:{p}".encode()).hexdigest())
    ntr = int(round(len(pos_order) * 0.7))
    ndv = int(round(len(pos_order) * 0.15))
    tr_p, dv_p = set(pos_order[:ntr]), set(pos_order[ntr:ntr + ndv])
    tr = frame["pos"].isin(tr_p).to_numpy()
    dv = frame["pos"].isin(dv_p).to_numpy()
    te = ~(tr | dv)
    check(f"{surface}:split_counts", int(tr.sum()) == summary["train_variants"]
          and int(dv.sum()) == summary["dev_variants"] and int(te.sum()) == summary["test_variants"])

    cached = np.load(root / "results/embeddings.npz", allow_pickle=False)
    X2, lp2 = reextract_embeddings(frame, ref, protocol["model"]["hf_id"], batch=32)
    dX = float(np.abs(X2 - cached["X_esm"]).max())
    dlp = float(np.abs(lp2 - cached["wt_masked_logprob"]).max())
    check(f"{surface}:embeddings_reproduce", dX < 1e-4 and dlp < 1e-4, f"maxdiff X={dX:.2e} lp={dlp:.2e}")

    X_esm = cached["X_esm"].astype(np.float64)
    L = len(ref)
    idx = np.asarray([[j * 20 + AA.index(ch) for j, ch in enumerate(s)] for s in frame["sequence"]])
    X_oh = np.zeros((len(frame), L * 20), dtype=np.float64)
    for i, row in enumerate(idx):
        X_oh[i, row] = 1.0
    y = frame["score"].to_numpy(dtype=float)
    ids_all = frame["hgvs"].astype(str).to_numpy()

    a_esm, mse_esm = pick_alpha(X_esm[tr], y[tr], frame.loc[tr, "pos"].tolist(), salt)
    a_oh, mse_oh = pick_alpha(X_oh[tr], y[tr], frame.loc[tr, "pos"].tolist(), salt)
    check(f"{surface}:alpha_match", a_esm == summary["alpha"]["esm"] and a_oh == summary["alpha"]["onehot"],
          f"esm={a_esm} oh={a_oh}")
    w_esm = ridge_scipy(X_esm[tr], y[tr], a_esm)
    w_oh = ridge_scipy(X_oh[tr], y[tr], a_oh)
    s_esm_raw = X_esm @ w_esm
    s_oh_raw = X_oh @ w_oh

    run_npz = np.load(root / "results/test_scores.npz", allow_pickle=False)
    d1 = float(np.abs(s_esm_raw[te] - run_npz["s_esm"]).max())
    d2 = float(np.abs(s_oh_raw[te] - run_npz["s_onehot"]).max())
    d3 = float(np.abs(s_esm_raw[dv] - run_npz["s_esm_dev"]).max())
    d4 = float(np.abs(s_oh_raw[dv] - run_npz["s_onehot_dev"]).max())
    check(f"{surface}:scores_reproduce", max(d1, d2, d3, d4) < 1e-5, f"maxdiff={max(d1, d2, d3, d4):.2e}")

    s_esm = np.round(s_esm_raw, 9)
    s_oh = np.round(s_oh_raw, 9)
    ids_arr = ids_all

    def rec(s, mask):
        return recall_tr(y[mask], s[mask], ids_arr[mask])

    r_esm, r_oh = rec(s_esm, dv), rec(s_oh, dv)
    dv_perms = perms_for(int(dv.sum()), SEEDS)
    dev_esm = regret_mean(y[dv], s_esm[dv], ids_arr[dv], dv_perms)
    dev_oh = regret_mean(y[dv], s_oh[dv], ids_arr[dv], dv_perms)
    trusts = bool(r_esm > r_oh and dev_esm < dev_oh)
    check(f"{surface}:gate_match", trusts == summary["gate"]["trusts_esm"]
          and abs(r_esm - summary["gate"]["esm_tail_recall"]) < 1e-12
          and abs(r_oh - summary["gate"]["onehot_tail_recall"]) < 1e-12
          and abs(dev_esm - summary["gate"]["esm_dev_regret"]) < 1e-9
          and abs(dev_oh - summary["gate"]["onehot_dev_regret"]) < 1e-9,
          f"trusts={trusts} recall {r_esm:.4f}/{r_oh:.4f} devreg {dev_esm:.4f}/{dev_oh:.4f}")

    te_idx = np.flatnonzero(te)
    ty = y[te]
    tids = ids_arr[te]
    tpos = frame["pos"].to_numpy()[te]
    tperms = perms_for(len(ty), SEEDS)
    arms = {"esm": s_esm[te], "onehot": s_oh[te], "random": None,
            "rgs": s_esm[te] if trusts else s_oh[te]}
    means = {nm: regret_mean(ty, sc, tids, tperms) for nm, sc in arms.items()}
    rr = means["random"]
    for nm in arms:
        want = summary["arms"][nm]
        red = 100.0 * (rr - means[nm]) / rr
        check(f"{surface}:arm_{nm}_mean", abs(means[nm] - want["mean_regret"]) < 1e-9,
              f"{means[nm]:.6f} vs {want['mean_regret']:.6f}")
        check(f"{surface}:arm_{nm}_reduction", abs(red - want["relative_regret_reduction_pct"]) < 1e-7,
              f"{red:.4f}% vs {want['relative_regret_reduction_pct']:.4f}%")

    plist = sorted(set(tpos.tolist()))
    prows = [np.flatnonzero(tpos == p) for p in plist]
    rng = np.random.default_rng(cfg["boot_seed"])
    reps = protocol["evaluation"]["bootstrap"]["replicates"]
    boot = {nm: np.empty(reps) for nm in arms}
    for b in range(reps):
        sampled = rng.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in sampled])
        bl = ty[idx]
        bids = np.asarray([f"{tids[i]}#{r}" for r, i in enumerate(idx)])
        bperms = perms_for(len(bl), SEEDS)
        for nm, sc in arms.items():
            boot[nm][b] = regret_mean(bl, None if sc is None else sc[idx], bids, bperms)
        if b % 1000 == 0:
            print(f"{surface} boot {b}/{reps}", flush=True)
    for nm in arms:
        ci = np.percentile(boot[nm], [2.5, 97.5])
        want = summary["arms"][nm]["regret_ci95"]
        check(f"{surface}:arm_{nm}_ci", abs(ci[0] - want[0]) < 1e-9 and abs(ci[1] - want[1]) < 1e-9,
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
    sig = bool(summary["contrasts"]["rgs_minus_random"]["ci95"][1] < 0 and summary["contrasts"]["rgs_minus_random"]["p"] < 0.05)
    check(f"{surface}:significant_benefit_consistent", sig == summary["significant_benefit"])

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
        ss_res = float(((ty - raw) ** 2).sum())
        ss_tot = float(((ty - ty.mean()) ** 2).sum())
        r2 = 1 - ss_res / ss_tot
        check(f"{surface}:r2_{nm}", abs(r2 - diag["test_r2"][nm]) < 1e-8, f"{r2:.6f}")

    out = {"surface": surface, "failures": [f for f in FAILURES if f.startswith(surface)],
           "embedding_maxdiff": dX, "logprob_maxdiff": dlp,
           "score_maxdiff": max(d1, d2, d3, d4),
           "gate_trusts_esm": trusts, "significant_benefit": sig,
           "raw_distinct_observed": raw_distinct_observed,
           "arms_reduction_pct": {nm: 100.0 * (rr - means[nm]) / rr for nm in arms}}
    (root / "results/round2_diag.json").write_text(json.dumps(out, indent=1) + "\n")
    return out


if __name__ == "__main__":
    surfaces = sys.argv[1:] or ["gba1", "rad51d"]
    for s in surfaces:
        verify(s)
    print(f"ROUND2 {'PASS' if not FAILURES else 'FAIL'} failures={FAILURES}", flush=True)
    sys.exit(1 if FAILURES else 0)