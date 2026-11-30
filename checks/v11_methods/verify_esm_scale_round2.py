#!/usr/bin/env python3
"""Round-2 independent verifier for the ESM2 scale ablation (remote, GPU + scipy).

Independence: does NOT import run_esm_scale_ablation or esm_common.
(1) Fresh GPU re-extraction of 35M embeddings at batch 4 (vs frozen batch-8 cache),
    max abs diff < 1e-4 on X_esm / h_wt / wt_masked_logprob.
(2) Independent pipeline from the cached batch-8 embeddings: sha256 position-cluster
    split, one-hot features, scipy Cholesky ridge (cho_factor/cho_solve) for alpha
    selection and fit, per-half stabilization (GCK), round9 tie-robust evaluation,
    vectorized lexsort BoN-16 selection, 5000-replicate position-cluster bootstrap
    with the frozen seeds; 8M anchors and all 35M statistics must match the runner.
"""
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_esm_scale_ablation_v1"
PROTO_PATH = Path("/home/proxy-function-gap/checks/v11_methods/esm_scale_ablation_frozen_protocol.json")
SEEDS = list(range(20261130, 20261330))
REPS = 5000
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
AA = "ACDEFGHIKLMNPQRSTVWY"
AAI = {a: i for i, a in enumerate(AA)}
SURFACES = ["gba1", "rad51d", "gck_missense"]
CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "ok": bool(ok), "detail": detail})
    print(f"{'PASS' if ok else 'FAIL'} {name} {detail}", flush=True)
    return bool(ok)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def id_ranks(ids):
    order = np.argsort(np.asarray(ids, dtype=object), kind="stable")
    r = np.empty(len(ids), dtype=np.int64)
    r[order] = np.arange(len(ids))
    return r


def oracle_value(labels, irank):
    order = np.lexsort((np.arange(len(labels)), irank, -labels))
    return labels[order[0]]


def select_batch(scores9, irank, perms, cap=16):
    n = scores9.shape[0] if scores9 is not None else perms.shape[1]
    if scores9 is None:
        return perms[:, 0]
    prefix = perms[:, :cap]
    sp = scores9[prefix]
    best = sp.max(axis=1, keepdims=True)
    tied = sp == best
    key = irank[prefix] * n + prefix
    masked = np.where(tied, key, np.iinfo(np.int64).max)
    loc = masked.argmin(axis=1)
    return prefix[np.arange(perms.shape[0]), loc]


def perms_matrix(n, seeds):
    return np.stack([np.random.default_rng(s).permutation(n) for s in seeds])


def regrets_vec(labels, scores9, ids, perms):
    irank = id_ranks(ids)
    ov = oracle_value(labels, irank)
    ch = select_batch(scores9, irank, perms)
    return ov - labels[ch], ch


def cluster_boot(labels, scores9, ids, pos, seed, perms_seeds):
    plist = sorted(set(pos))
    prows = [np.asarray([i for i, p in enumerate(pos) if p == pl], dtype=int) for pl in plist]
    rng = np.random.default_rng(seed)
    out = np.empty(REPS)
    for b in range(REPS):
        sampled = rng.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in sampled])
        bl = labels[idx]
        bids = [f"{ids[i]}#{r}" for r, i in enumerate(idx)]
        bperms = perms_matrix(len(bl), perms_seeds)
        reg, _ = regrets_vec(bl, None if scores9 is None else scores9[idx], bids, bperms)
        out[b] = float(reg.mean())
    return out


def ridge_scipy(X, y, alpha):
    gram = X.T @ X + alpha * np.eye(X.shape[1])
    c = cho_factor(gram, lower=True, check_finite=False)
    return cho_solve(c, X.T @ y, check_finite=False)


def select_alpha_scipy(X, y, train_positions, salt):
    rank = np.asarray([hashlib.sha256(f"{salt}_sub:{p}".encode()).hexdigest() for p in train_positions])
    order = np.argsort(rank, kind="stable")
    cut = int(0.8 * len(order))
    best_alpha, best_mse = None, float("inf")
    for alpha in ALPHAS:
        w = ridge_scipy(X[order[:cut]], y[order[:cut]], alpha)
        mse = float(np.mean((X[order[cut:]] @ w - y[order[cut:]]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    return best_alpha, best_mse


def spearman(a, b):
    ra = pd.Series(a).rank().to_numpy()
    rb = pd.Series(b).rank().to_numpy()
    ra -= ra.mean()
    rb -= rb.mean()
    den = float(np.sqrt((ra ** 2).sum() * (rb ** 2).sum()))
    return float((ra * rb).sum() / den) if den > 0 else 0.0


def r2(s, y):
    return 1.0 - float(((y - s) ** 2).sum()) / float(((y - y.mean()) ** 2).sum())


def tail_recall(labels, scores, ids):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    pt = set(sorted(range(n), key=lambda i: (-scores[i], ids[i], i))[:k])
    tt = set(sorted(range(n), key=lambda i: (-labels[i], ids[i], i))[:k])
    return len(pt & tt) / k


def load_frame(name, proto):
    cfg = proto["surfaces"][name]
    frame = pd.read_csv(TEAMS / cfg["derived_rel"], sep="\t")
    assert sha(TEAMS / cfg["derived_rel"]) == cfg["derived_sha256"]
    if name == "gck_missense":
        syn = frame["hgvs"].str.endswith("=")
        ref = frame.loc[syn, "sequence"].unique()[0]
        frame = frame.loc[~syn].reset_index(drop=True)
    else:
        wt = {}
        for r in frame.itertuples():
            wt.setdefault(int(r.pos), r.ref)
        ref = "".join(wt[p] for p in range(1, cfg["expected_positions"] + 1))
    assert hashlib.sha256(ref.encode()).hexdigest() == cfg["ref_sha256"]
    assert len(frame) == cfg["expected_n"]
    positions = sorted(frame["pos"].unique(), key=lambda p: hashlib.sha256(f"{cfg['salt']}:{p}".encode()).hexdigest())
    n = len(positions)
    n_train = int(round(n * 0.7))
    n_dev = int(round(n * 0.15))
    train_p = set(positions[:n_train])
    dev_p = set(positions[n_train:n_train + n_dev])
    tr = frame["pos"].isin(train_p).to_numpy()
    dv = frame["pos"].isin(dev_p).to_numpy()
    te = ~(tr | dv)
    got = {"train_positions": len(train_p), "dev_positions": len(dev_p),
           "test_positions": int(frame.loc[te, "pos"].nunique()),
           "train_variants": int(tr.sum()), "dev_variants": int(dv.sum()), "test_variants": int(te.sum())}
    assert got == cfg["expected_split"], got
    return frame, ref, tr, dv, te


def reextract(name, proto, frame, ref):
    import torch
    from transformers import EsmTokenizer, EsmModel, EsmForMaskedLM
    assert torch.cuda.is_available()
    torch.manual_seed(0)
    m = proto["model_35m"]
    tok = EsmTokenizer.from_pretrained(m["hf_id"])
    model = EsmModel.from_pretrained(m["hf_id"], torch_dtype=torch.float32).to("cuda").eval()
    lm = EsmForMaskedLM.from_pretrained(m["hf_id"], torch_dtype=torch.float32).to("cuda").eval()
    dim = m["embedding_dim"]
    batch = 4
    seqs = frame["sequence"].tolist()
    poss = frame["pos"].to_numpy(dtype=int)
    n = len(seqs)
    h_mut = np.zeros((n, dim), dtype=np.float32)
    with torch.no_grad():
        for start in range(0, n, batch):
            chunk = seqs[start:start + batch]
            enc = tok(chunk, return_tensors="pt", padding=True).to("cuda")
            hidden = model(**enc).last_hidden_state
            for j in range(len(chunk)):
                p = int(poss[start + j])
                assert int(enc["input_ids"][j, p]) == tok.convert_tokens_to_ids(frame.iloc[start + j]["alt"])
                h_mut[start + j] = hidden[j, p].float().cpu().numpy()
            if (start // batch) % 200 == 0:
                print(f"[{name}] reembed {start + len(chunk)}/{n}", flush=True)
        enc = tok([ref], return_tensors="pt").to("cuda")
        h_wt = model(**enc).last_hidden_state[0, 1:len(ref) + 1].float().cpu().numpy()
        masked = [ref[:p] + tok.mask_token + ref[p + 1:] for p in range(len(ref))]
        lp = np.zeros(len(ref), dtype=np.float32)
        for start in range(0, len(ref), batch):
            chunk = masked[start:start + batch]
            enc = tok(chunk, return_tensors="pt", padding=True).to("cuda")
            logits = lm(**enc).logits
            lsm = torch.log_softmax(logits.float(), dim=-1)
            for j in range(len(chunk)):
                p = start + j
                lp[p] = lsm[j, p + 1, tok.convert_tokens_to_ids(ref[p])].cpu().item()
    X = np.concatenate([h_mut, h_mut - h_wt[poss - 1]], axis=1).astype(np.float32)
    out = ROOT / f"verification/reembed35_{name}_batch4.npz"
    np.savez(out, X_esm=X, h_wt=h_wt, wt_masked_logprob=lp, pos=poss,
             hgvs=frame["hgvs"].to_numpy(dtype=str))
    del model, lm
    torch.cuda.empty_cache()
    return out


def main():
    assert os.environ.get("CUBLAS_WORKSPACE_CONFIG") == ":4096:8"
    proto = json.loads(PROTO_PATH.read_text())
    digest = sha(PROTO_PATH)
    recorded = (ROOT / "protocol/protocol_sha256.txt").read_text().strip()
    check("protocol_frozen_hash", digest == recorded, digest)
    (ROOT / "verification").mkdir(exist_ok=True)
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    for name in SURFACES:
        cfg = proto["surfaces"][name]
        anchor = cfg["anchor_8m"]
        frame, ref, tr, dv, te = load_frame(name, proto)
        check(f"{name}_split_counts", True, str(cfg["expected_split"]))
        cached = np.load(ROOT / f"results/embeddings_35m_{name}.npz", allow_pickle=False)
        if mode in ("all", "reembed"):
            out = reextract(name, proto, frame, ref)
            re = np.load(out, allow_pickle=False)
            for key in ["X_esm", "h_wt", "wt_masked_logprob"]:
                md = float(np.abs(cached[key].astype(np.float64) - re[key].astype(np.float64)).max())
                check(f"{name}_reembed_batch4_{key}_maxdiff_lt_1e-4", md < 1e-4, f"{md:.3e}")
        if mode == "reembed":
            continue
        z8 = np.load(TEAMS / cfg["esm8_embeddings_rel"], allow_pickle=False)
        assert sha(TEAMS / cfg["esm8_embeddings_rel"]) == cfg["esm8_embeddings_sha256"]
        X = {"esm35": cached["X_esm"].astype(np.float64), "esm8": z8["X_esm"].astype(np.float64)}
        seqs = frame["sequence"].tolist()
        if name == "gck_missense":
            xoh = np.zeros((len(seqs), len(ref) * 20), dtype=np.float64)
            for i, s in enumerate(seqs):
                for j, ch in enumerate(s[:len(ref)]):
                    if ch in AAI:
                        xoh[i, j * 20 + AAI[ch]] = 1.0
        else:
            xoh = np.zeros((len(seqs), len(ref) * 20), dtype=np.float64)
            for i, s in enumerate(seqs):
                for j, ch in enumerate(s):
                    xoh[i, j * 20 + AAI[ch]] = 1.0
        X["onehot"] = xoh
        y = frame["score"].to_numpy(dtype=float)
        ids_all = frame["hgvs"].astype(str).tolist()
        pos_all = frame["pos"].tolist()
        tpos = frame.loc[tr, "pos"].tolist()
        runner = json.loads((ROOT / f"results/{name}.json").read_text())
        gate_audit = json.loads((ROOT / "audit/gate_audit.json").read_text())["surfaces"][name]
        alpha, w, raw, s9 = {}, {}, {}, {}
        for nm in ["esm35", "esm8", "onehot"]:
            a, mse = select_alpha_scipy(X[nm][tr], y[tr], tpos, cfg["salt"])
            alpha[nm] = a
            check(f"{name}_alpha_{nm}_matches_runner", a == gate_audit["alpha"][nm], f"{a}")
            w[nm] = ridge_scipy(X[nm][tr], y[tr], a)
            v = X[nm] @ w[nm]
            if name == "gck_missense":
                for mask in (dv, te):
                    if float(v[mask].max() - v[mask].min()) < 1e-7:
                        v[mask] = v[mask].mean()
            raw[nm] = v
            s9[nm] = np.round(v, 9)
        rs = np.load(ROOT / f"results/scores_{name}.npz", allow_pickle=False)
        for nm in ["esm35", "esm8", "onehot"]:
            md = float(np.abs(raw[nm] - rs[f"raw_{nm}"]).max())
            check(f"{name}_scipy_vs_numpy_raw_{nm}_lt_1e-5", md < 1e-5, f"{md:.3e}")
        tl = y[te]
        tids = [ids_all[i] for i in np.flatnonzero(te)]
        tpos_l = [pos_all[i] for i in np.flatnonzero(te)]
        perms = perms_matrix(len(tl), SEEDS)
        scores = {nm: s9[nm][te] for nm in ["esm35", "esm8", "onehot"]}
        scores["random"] = None
        trusts = runner["gate_esm35"]["gate_trusts"]
        scores["rgs35"] = scores["esm35"] if trusts else scores["onehot"]
        regs = {}
        for nm, sc in scores.items():
            regs[nm], _ = regrets_vec(tl, sc, tids, perms)
        bz = np.load(ROOT / f"results/boot/{name}.npz", allow_pickle=False)
        for nm in scores:
            check(f"{name}_per_seed_regrets_{nm}_bitwise", np.array_equal(regs[nm], bz[f"reg_{nm}"]),
                  f"maxdiff={float(np.abs(regs[nm] - bz[f'reg_{nm}']).max()):.3e}")
        boots = {}
        for nm, sc in scores.items():
            boots[nm] = cluster_boot(tl, sc, tids, tpos_l, cfg["bootstrap_seed"], SEEDS)
            md = float(np.abs(boots[nm] - bz[f"boot_{nm}"]).max())
            check(f"{name}_bootstrap_{nm}_bitwise", md == 0.0, f"maxdiff={md:.3e}")
            if (nm == "esm35"):
                print(f"[{name}] bootstrap done {nm}", flush=True)
        random_mean = float(regs["random"].mean())
        def contrast(a, b):
            point = float(regs[b].mean() - regs[a].mean())
            dist = boots[b] - boots[a]
            ci = [float(v) for v in np.percentile(dist, [2.5, 97.5])]
            p = float(min(1.0, 2 * min(((dist >= 0).sum() + 1) / (REPS + 1), ((dist <= 0).sum() + 1) / (REPS + 1))))
            return {"delta": point, "ci95": ci, "p": p}
        for cname, (a, b) in {"esm35_minus_random": ("random", "esm35"), "esm8_minus_random": ("random", "esm8"),
                              "rgs35_minus_random": ("random", "rgs35"), "esm35_minus_esm8": ("esm8", "esm35"),
                              "rgs35_minus_esm8": ("esm8", "rgs35")}.items():
            got = contrast(a, b)
            want = runner["contrasts"][cname]
            dd = abs(got["delta"] - want["delta"])
            dc = max(abs(x - yv) for x, yv in zip(got["ci95"], want["ci95"]))
            dp = abs(got["p"] - want["p"])
            check(f"{name}_contrast_{cname}", dd < 1e-9 and dc < 1e-9 and dp == 0.0,
                  f"dd={dd:.3e} dc={dc:.3e} dp={dp:.3e}")
        c8 = contrast("random", "esm8")
        rel8 = 100.0 * (random_mean - float(regs["esm8"].mean())) / random_mean
        check(f"{name}_anchor8_rel", abs(rel8 - anchor["esm_rel_pct"]) < 1e-9, f"{rel8}")
        check(f"{name}_anchor8_delta", abs(c8["delta"] - anchor["esm_delta"]) < 1e-9)
        check(f"{name}_anchor8_p", c8["p"] == anchor["esm_p"])
        check(f"{name}_anchor8_r2", abs(r2(raw["esm8"][te], tl) - anchor["test_r2_esm"]) < 1e-9)
        check(f"{name}_anchor8_spearman", abs(spearman(raw["esm8"][te], tl) - anchor["test_spearman_esm"]) < 1e-9)
        dl = y[dv]
        dids = [ids_all[i] for i in np.flatnonzero(dv)]
        rec8 = tail_recall(dl, s9["esm8"][dv], dids)
        check(f"{name}_anchor8_dev_recall", abs(rec8 - anchor["dev_tail_recall_esm"]) < 1e-9, f"{rec8}")
        rec35 = tail_recall(dl, s9["esm35"][dv], dids)
        check(f"{name}_dev_recall35_matches", abs(rec35 - runner["diagnostics"]["esm35"]["dev_tail_recall_tie_robust"]) < 1e-9)
        check(f"{name}_r2_35_matches", abs(r2(raw["esm35"][te], tl) - runner["diagnostics"]["esm35"]["test_r2_raw"]) < 1e-9)
        check(f"{name}_spearman_35_matches", abs(spearman(raw["esm35"][te], tl) - runner["diagnostics"]["esm35"]["test_spearman_raw"]) < 1e-9)
        deg = np.unique(s9["esm35"][dv], return_counts=True)[1].max() / int(dv.sum()) >= 0.5
        dego = np.unique(s9["onehot"][dv], return_counts=True)[1].max() / int(dv.sum()) >= 0.5
        check(f"{name}_gate35_degeneracy_matches", bool(deg) == runner["gate_esm35"]["degeneracy_primary"]["degenerate"]
              and bool(dego) == runner["gate_esm35"]["degeneracy_fallback"]["degenerate"])
    n_fail = sum(not c["ok"] for c in CHECKS)
    result = {"round": 2, "protocol_sha256": digest, "n_checks": len(CHECKS), "n_fail": n_fail,
              "all_pass": n_fail == 0, "checks": CHECKS}
    (ROOT / "verification").mkdir(exist_ok=True)
    out = ROOT / f"verification/round2_results{'_reembed' if mode == 'reembed' else ''}.json"
    out.write_text(json.dumps(result, indent=1) + "\n")
    print(f"ROUND2 {mode}: {len(CHECKS)} checks, {n_fail} failures", flush=True)
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())