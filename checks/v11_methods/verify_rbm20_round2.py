#!/usr/bin/env python3
"""Round-2 independent verifier for the RBM20 ESM2 surfaces (remote Linux).

Independent of run_rbm20_esm.py: fresh GPU union-embedding re-extraction (batch 4 vs
run's 8), scipy Cholesky ridge, fancy-index domain one-hot, lexsort-based tie-robust
evaluation, independently coded bootstrap with the same frozen seeds. Checks:
  (a) union embeddings reproduce cached npz (max abs diff < 1e-4)
  (b) raw scores reproduce run npz (< 1e-5)
  (c) tie-robust summary numbers (reduction/CI/p/gates/diagnostics) match exactly
Writes results/round2_diag.json. Degenerate one-hot arm: assert round9 distinct only
(raw count solver-dependent, GBA1 precedent); non-degenerate ESM arm: raw+round9.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_rbm20_esm_v1"
SEEDS = list(range(20261130, 20261330))
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
AA = "ACDEFGHIKLMNPQRSTVWY"
SALT = "20261130rbm20"
OFFSET = 838
DOMAIN_LEN = 107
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


def regret_mean(y, s, ids, perms):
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


def reextract_union(protocol, ref, batch=4):
    import torch
    from transformers import EsmTokenizer, EsmModel, EsmForMaskedLM
    assert torch.cuda.is_available()
    torch.manual_seed(0)
    tok = EsmTokenizer.from_pretrained(protocol["model"]["hf_id"])
    model = EsmModel.from_pretrained(protocol["model"]["hf_id"], torch_dtype=torch.float32).to("cuda").eval()
    lm_model = EsmForMaskedLM.from_pretrained(protocol["model"]["hf_id"], torch_dtype=torch.float32).to("cuda").eval()
    dim = model.config.hidden_size
    union = pd.read_csv(ROOT / "derived" / protocol["source"]["union_sequences"]["file"], sep="\t")
    seqs = union["sequence"].tolist()
    poss = union["pos"].to_numpy(dtype=int)
    h_mut = np.zeros((len(seqs), dim), dtype=np.float32)
    with torch.no_grad():
        for st in range(0, len(seqs), batch):
            enc = tok(seqs[st:st + batch], return_tensors="pt", padding=True).to("cuda")
            hid = model(**enc).last_hidden_state
            for j in range(enc["input_ids"].shape[0]):
                h_mut[st + j] = hid[j, poss[st + j]].float().cpu().numpy()
            if (st // batch) % 100 == 0:
                print(f"r2 embed {st}/{len(seqs)}", flush=True)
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


def verify_surface(protocol, nm, emb_X, emb_lp, ref):
    cfg = protocol["surfaces"][nm]
    summary = json.loads((ROOT / f"results/{nm}_summary.json").read_text())
    dpath = ROOT / "derived" / cfg["derived_file"]
    check(f"{nm}:derived_readonly", sha(dpath) == cfg["derived_sha256"])
    frame = pd.read_csv(dpath, sep="\t", float_precision="round_trip")
    check(f"{nm}:n", len(frame) == cfg["n"] and frame["pos"].nunique() == cfg["positions"])

    pos_order = sorted(frame["pos"].unique(), key=lambda p: hashlib.sha256(f"{SALT}:{p}".encode()).hexdigest())
    ntr = int(round(len(pos_order) * 0.7))
    ndv = int(round(len(pos_order) * 0.15))
    tr_p, dv_p = set(pos_order[:ntr]), set(pos_order[ntr:ntr + ndv])
    tr = frame["pos"].isin(tr_p).to_numpy()
    dv = frame["pos"].isin(dv_p).to_numpy()
    te = ~(tr | dv)
    check(f"{nm}:split_counts", int(tr.sum()) == summary["train_variants"]
          and int(dv.sum()) == summary["dev_variants"] and int(te.sum()) == summary["test_variants"])

    union = pd.read_csv(ROOT / "derived" / protocol["source"]["union_sequences"]["file"], sep="\t")
    umap = {h: i for i, h in enumerate(union["hgvs"])}
    uidx = np.asarray([umap[h] for h in frame["hgvs"]], dtype=int)
    X_esm = emb_X[uidx].astype(np.float64)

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
    check(f"{nm}:alpha_match", a_esm == summary["alpha"]["esm"] and a_oh == summary["alpha"]["onehot"],
          f"esm={a_esm} oh={a_oh}")
    w_esm = ridge_scipy(X_esm[tr], y[tr], a_esm)
    w_oh = ridge_scipy(X_oh[tr], y[tr], a_oh)
    s_esm_raw = X_esm @ w_esm
    s_oh_raw = X_oh @ w_oh

    run_npz = np.load(ROOT / f"results/{nm}_test_scores.npz", allow_pickle=False)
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
          f"trusts={trusts} recall {r_esm:.4f}/{r_oh:.4f} devreg {dev_esm:.4f}/{dev_oh:.4f}")
    oh_dev_d9 = int(np.unique(np.round(s_oh_raw[dv], 9)).size)
    trusts_da = bool(dev_esm < dev_oh) if oh_dev_d9 <= 1 else trusts
    check(f"{nm}:gate_da_match", trusts_da == summary["gate_degeneracy_aware_secondary"]["trusts_esm"]
          and oh_dev_d9 == summary["gate_degeneracy_aware_secondary"]["onehot_dev_distinct_round9"],
          f"da={trusts_da} oh_dev_d9={oh_dev_d9}")

    te_idx = np.flatnonzero(te)
    ty = y[te]
    tids = ids_all[te]
    tpos = frame["pos"].to_numpy()[te]
    tperms = perms_for(len(ty), SEEDS)
    arms = {"esm": s_esm[te], "onehot": s_oh[te], "random": None,
            "rgs": s_esm[te] if trusts else s_oh[te],
            "rgs_da": s_esm[te] if trusts_da else s_oh[te]}
    means = {a: regret_mean(ty, sc, tids, tperms) for a, sc in arms.items()}
    rr = means["random"]
    for a in arms:
        want = summary["arms"][a]
        red = 100.0 * (rr - means[a]) / rr
        check(f"{nm}:arm_{a}_mean", abs(means[a] - want["mean_regret"]) < 1e-9,
              f"{means[a]:.6f} vs {want['mean_regret']:.6f}")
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
        check(f"{nm}:arm_{a}_ci", abs(ci[0] - want[0]) < 1e-9 and abs(ci[1] - want[1]) < 1e-9,
              f"[{ci[0]:.4f},{ci[1]:.4f}]")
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
    raw_distinct_observed = {}
    for a, raw in [("esm", s_esm_raw[te]), ("onehot", s_oh_raw[te])]:
        dr = int(np.unique(raw).size)
        d9 = int(np.unique(np.round(raw, 9)).size)
        raw_distinct_observed[a] = dr
        if d9 <= 1:
            check(f"{nm}:distinct_{a}_round9", d9 == diag["distinct_test_scores"][a]["round9"],
                  f"round9={d9} raw_observed={dr} (raw run={diag['distinct_test_scores'][a]['raw']}, solver-dependent)")
        else:
            check(f"{nm}:distinct_{a}", dr == diag["distinct_test_scores"][a]["raw"]
                  and d9 == diag["distinct_test_scores"][a]["round9"], f"raw={dr} round9={d9}")
        ss_res = float(((ty - raw) ** 2).sum())
        ss_tot = float(((ty - ty.mean()) ** 2).sum())
        r2 = 1 - ss_res / ss_tot
        check(f"{nm}:r2_{a}", abs(r2 - diag["test_r2"][a]) < 1e-8, f"{r2:.6f}")

    return {"surface": nm, "failures": [f for f in FAILURES if f.startswith(nm)],
            "score_maxdiff": max(d1, d2, d3, d4),
            "gate_v1_trusts_esm": trusts, "gate_da_trusts_esm": trusts_da,
            "significant_benefit": sig, "raw_distinct_observed": raw_distinct_observed,
            "arms_reduction_pct": {a: 100.0 * (rr - means[a]) / rr for a in arms}}


def main():
    protocol = json.loads((Path(__file__).resolve().parent / "rbm20_esm_frozen_protocol.json").read_text())
    check("protocol_frozen", sha(Path(__file__).resolve().parent / "rbm20_esm_frozen_protocol.json")
          == (ROOT / "protocol/protocol_sha256.txt").read_text().strip())
    ref = read_fasta(ROOT / "derived/raw/Q5T481.fasta")
    check("ref_sha", hashlib.sha256(ref.encode()).hexdigest() == protocol["source"]["reference"]["sequence_sha256"])
    cached = np.load(ROOT / "results/embeddings_union.npz", allow_pickle=False)
    X2, lp2 = reextract_union(protocol, ref, batch=4)
    dX = float(np.abs(X2 - cached["X_esm"]).max())
    dlp = float(np.abs(lp2 - cached["wt_masked_logprob"]).max())
    check("union_embeddings_reproduce", dX < 1e-4 and dlp < 1e-4, f"maxdiff X={dX:.2e} lp={dlp:.2e}")
    outs = {"embedding_maxdiff": dX, "logprob_maxdiff": dlp, "surfaces": {}}
    for nm in ["splice", "loc"]:
        outs["surfaces"][nm] = verify_surface(protocol, nm, cached["X_esm"], cached["wt_masked_logprob"], ref)
    outs["failures"] = FAILURES
    (ROOT / "results/round2_diag.json").write_text(json.dumps(outs, indent=1) + "\n")
    print(f"ROUND2 {'PASS' if not FAILURES else 'FAIL'} failures={FAILURES}", flush=True)
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()