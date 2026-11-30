#!/usr/bin/env python3
"""Round-2 independent verifier for the GSE304851 missense-only frozen surface (remote Linux).

Independent of run_gse304851_missense.py and esm_common.py: fresh GPU embedding
re-extraction (batch 32 vs run's 16, max abs diff < 1e-4), scipy Cholesky ridge,
independently coded X-safe one-hot / k-mer / split / lexsort tie-robust evaluation /
bootstrap with the same frozen seeds. All round9-based evaluation statistics must
match exactly (one-hot raw distinct count is solver-dependent ULP noise: round9 only).
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.stats import spearmanr

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_gse304851_missense_v1"
V1 = TEAMS / "paper1_gse304851_external_benefit_v1"
HERE = Path(__file__).resolve().parent
PROTOCOL_PATH = HERE / "gse304851_missense_frozen_protocol.json"
SEEDS = list(range(20261130, 20261330))
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
AA = "ACDEFGHIKLMNPQRSTVWY"
REPS = 5000
TCS = ["baseline_tie_robust", "perturb_1e-10", "idhash"]
ARMS = ["onehot", "kmer", "esm"]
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
    keys = [hashlib.sha256(f"{salt}_sub:{p}".encode()).hexdigest() for p in positions]
    order = np.argsort(np.asarray(keys), kind="stable")
    cut = int(0.8 * len(order))
    best = (float("inf"), None)
    for a in ALPHAS:
        w = ridge_scipy(X[order[:cut]], y[order[:cut]], a)
        resid = X[order[cut:]] @ w - y[order[cut:]]
        mse = float(np.mean(resid ** 2))
        if mse < best[0]:
            best = (mse, a)
    return best[1], best[0]


def jitter(ids):
    out = np.empty(len(ids))
    for k, i in enumerate(ids):
        h = hashlib.sha256(("gckmissense-perturb:" + str(i)).encode()).hexdigest()[:16]
        out[k] = 1e-10 * (int(h, 16) / 2 ** 64 - 0.5)
    return out


def idhash(ids):
    return np.asarray([hashlib.sha256(("gckmissense-idhash:" + str(i)).encode()).hexdigest() for i in ids])


def regret_mean(y, s, ids, perms, tc, jt=None):
    oi = np.lexsort((np.arange(len(y)), ids, -y))[0]
    ov = y[oi]
    if s is not None and tc == "perturb_1e-10":
        s = s + jt
    hh = idhash(ids) if (s is not None and tc == "idhash") else None
    out = np.empty(len(perms))
    for k, perm in enumerate(perms):
        head = perm[:16]
        if s is None:
            sel = int(head[0])
        elif tc == "idhash":
            sel = int(head[np.lexsort((head, hh[head], -s[head]))[0]])
        else:
            sel = int(head[np.lexsort((head, ids[head], -s[head]))[0]])
        out[k] = ov - y[sel]
    return float(out.mean())


def per_seed_regrets(y, s, ids, perms, tc, jt=None):
    oi = np.lexsort((np.arange(len(y)), ids, -y))[0]
    ov = y[oi]
    if s is not None and tc == "perturb_1e-10":
        s = s + jt
    hh = idhash(ids) if (s is not None and tc == "idhash") else None
    out = np.empty(len(perms))
    for k, perm in enumerate(perms):
        head = perm[:16]
        if s is None:
            sel = int(head[0])
        elif tc == "idhash":
            sel = int(head[np.lexsort((head, hh[head], -s[head]))[0]])
        else:
            sel = int(head[np.lexsort((head, ids[head], -s[head]))[0]])
        out[k] = ov - y[sel]
    return out


def perms_for(n):
    return [np.random.default_rng(sd).permutation(n) for sd in SEEDS]


def sign_p(dist):
    n = len(dist)
    return float(min(1.0, 2 * min((int((dist >= 0).sum()) + 1) / (n + 1), (int((dist <= 0).sum()) + 1) / (n + 1))))


def reextract(frame, ref, model_id, batch=32):
    import torch
    from transformers import EsmTokenizer, EsmModel, EsmForMaskedLM
    assert torch.cuda.is_available(), "CUDA required"
    torch.manual_seed(0)
    tok = EsmTokenizer.from_pretrained(model_id)
    model = EsmModel.from_pretrained(model_id, torch_dtype=torch.float32).to("cuda").eval()
    lm = EsmForMaskedLM.from_pretrained(model_id, torch_dtype=torch.float32).to("cuda").eval()
    dim = model.config.hidden_size
    seqs = frame["sequence"].tolist()
    poss = frame["pos"].to_numpy(dtype=int)
    h_mut = np.zeros((len(seqs), dim), dtype=np.float32)
    with torch.no_grad():
        for st in range(0, len(seqs), batch):
            enc = tok(seqs[st:st + batch], return_tensors="pt", padding=True).to("cuda")
            hid = model(**enc).last_hidden_state
            for j in range(enc["input_ids"].shape[0]):
                p = int(poss[st + j])
                assert int(enc["input_ids"][j, p]) == tok.convert_tokens_to_ids(frame.iloc[st + j]["alt"])
                h_mut[st + j] = hid[j, p].float().cpu().numpy()
            if (st // batch) % 100 == 0:
                print(f"reembed {st}/{len(seqs)}", flush=True)
        enc = tok([ref], return_tensors="pt").to("cuda")
        h_wt = model(**enc).last_hidden_state[0, 1:len(ref) + 1].float().cpu().numpy()
        masked = [ref[:p] + tok.mask_token + ref[p + 1:] for p in range(len(ref))]
        lp = np.zeros(len(ref), dtype=np.float32)
        for st in range(0, len(ref), batch):
            enc = tok(masked[st:st + batch], return_tensors="pt", padding=True).to("cuda")
            lsm = torch.log_softmax(lm(**enc).logits.float(), dim=-1)
            for j in range(enc["input_ids"].shape[0]):
                p = st + j
                lp[p] = lsm[j, p + 1, tok.convert_tokens_to_ids(ref[p])].cpu().item()
    X = np.concatenate([h_mut, h_mut - h_wt[poss - 1]], axis=1).astype(np.float32)
    return X, lp


def main():
    protocol = json.loads(PROTOCOL_PATH.read_text())
    summary = json.loads((ROOT / "results/summary.json").read_text())
    check("protocol_frozen", sha(PROTOCOL_PATH) == (ROOT / "protocol/protocol_sha256.txt").read_text().strip())
    check("summary_protocol_sha", summary["protocol_sha256"] == sha(PROTOCOL_PATH))

    dpath = V1 / "derived/gse304851_derived.tsv.gz"
    check("derived_readonly", sha(dpath) == protocol["source"]["derived_sha256"])
    frame = pd.read_csv(dpath, sep="\t")
    # independent missense definition (alt-based, not hgvs-suffix-based)
    m = (frame["alt"] != "=") & (frame["alt"] != frame["ref"]) & frame["alt"].isin(list(AA))
    check("missense_definition_equivalent", bool((m == ~frame["hgvs"].str.endswith("=")).all()))
    fm = frame.loc[m].reset_index(drop=True)
    check("missense_n", len(fm) == protocol["eligibility"]["expected_missense_rows"]
          and fm["pos"].nunique() == protocol["eligibility"]["expected_positions"])

    # independent WT reconstruction: assayed positions from ref alleles, others from a synonymous row
    syn_seq = frame.loc[frame["hgvs"].str.endswith("="), "sequence"].iloc[0]
    ref_map = fm.groupby("pos")["ref"].first().to_dict()
    ref = "".join(ref_map[p] if p in ref_map else syn_seq[p - 1] for p in range(1, 466))
    check("wt_sha", hashlib.sha256(ref.encode()).hexdigest() == protocol["source"]["reference"]["sequence_sha256"])
    check("wt_syn_consistent", all(s == ref for s in frame.loc[frame["hgvs"].str.endswith("="), "sequence"].unique()))

    cached = np.load(ROOT / "results/embeddings.npz", allow_pickle=False)
    X2, lp2 = reextract(fm, ref, protocol["model"]["hf_id"], batch=32)
    dX = float(np.abs(X2 - cached["X_esm"]).max())
    dlp = float(np.abs(lp2 - cached["wt_masked_logprob"]).max())
    check("embeddings_reproduce_batch32", dX < 1e-4 and dlp < 1e-4, f"maxdiff X={dX:.2e} lp={dlp:.2e}")
    X_esm = cached["X_esm"].astype(np.float64)
    wt_logprob = cached["wt_masked_logprob"]

    y = fm["score"].to_numpy(dtype=float)
    ids_all = fm["hgvs"].astype(str).to_numpy()
    pos_all = fm["pos"].to_numpy()
    L = len(ref)
    # independent X-safe one-hot via flat index assignment
    X_oh = np.zeros((len(fm), L * 20), dtype=np.float64)
    for i, s in enumerate(fm["sequence"]):
        idx = [j * 20 + AA.index(ch) for j, ch in enumerate(s) if ch in AA]
        X_oh[i, idx] = 1.0
    # independent X-safe k-mer via Counter
    X_km = np.zeros((len(fm), 400), dtype=np.float64)
    for i, s in enumerate(fm["sequence"]):
        pairs = [(a, b) for a, b in zip(s[:-1], s[1:]) if a in AA and b in AA]
        for a, b in pairs:
            X_km[i, AA.index(a) * 20 + AA.index(b)] += 1.0
        X_km[i] /= len(pairs)

    for cname in ["A_primary", "B_secondary"]:
        cfg = protocol["split_calibers"][cname]
        salt = cfg["salt"]
        pos_order = sorted(fm["pos"].unique(), key=lambda p: hashlib.sha256(f"{salt}:{p}".encode()).hexdigest())
        ntr = int(round(len(pos_order) * 0.7))
        ndv = int(round(len(pos_order) * 0.15))
        tr_p, dv_p = set(pos_order[:ntr]), set(pos_order[ntr:ntr + ndv])
        tr = fm["pos"].isin(tr_p).to_numpy()
        dv = fm["pos"].isin(dv_p).to_numpy()
        te = ~(tr | dv)
        want = cfg["expected_split"]
        check(f"{cname}:split_counts", int(tr.sum()) == want["train_variants"] and int(dv.sum()) == want["dev_variants"]
              and int(te.sum()) == want["test_variants"] and len(tr_p) == want["train_positions"]
              and len(dv_p) == want["dev_positions"] and int(fm.loc[te, "pos"].nunique()) == want["test_positions"])
        res = summary["calibers"][cname]
        tp = fm.loc[tr, "pos"].tolist()
        feats = {"onehot": X_oh, "kmer": X_km, "esm": X_esm}
        w = {}
        for nm in ARMS:
            a, mse = pick_alpha(feats[nm][tr], y[tr], tp, salt)
            check(f"{cname}:alpha_{nm}", a == res["alpha"][nm] and abs(mse - res["subval_mse"][nm]) < 1e-9,
                  f"{a} vs {res['alpha'][nm]}")
            w[nm] = ridge_scipy(feats[nm][tr], y[tr], a)
        raw = {nm: feats[nm] @ w[nm] for nm in ARMS}
        # degenerate-arm stabilization, identical frozen rule
        s9 = {}
        for nm in ARMS:
            v = raw[nm].copy()
            for mask in [te, dv]:
                if float(v[mask].max() - v[mask].min()) < 1e-7:
                    v[mask] = v[mask].mean()
            s9[nm] = np.round(v, 9)

        tf = pd.read_csv(ROOT / f"results/test_frame_{cname}.tsv.gz", sep="\t", float_precision="round_trip")
        check(f"{cname}:test_frame_ids", tf["id"].tolist() == ids_all[te].tolist())
        for nm in ARMS:
            d = float(np.abs(raw[nm][te] - tf[f"s_{nm}_raw"].to_numpy()).max())
            span = float(raw[nm][te].max() - raw[nm][te].min())
            if span < 1e-7:
                ev = tf[f"s_{nm}_r9"].to_numpy()
                check(f"{cname}:degenerate_{nm}_constant", bool((ev == ev[0]).all())
                      and bool((s9[nm][te] == s9[nm][te][0]).all())
                      and abs(span - res["degeneracy"][nm]["test_span_raw"]) < 1e-9,
                      f"raw maxdiff={d:.2e} span={span:.2e} (snapped; constant value solver-dependent)")
            else:
                check(f"{cname}:scores_reproduce_{nm}", d < 1e-5, f"maxdiff={d:.2e}")
                check(f"{cname}:r9_ordering_{nm}", bool((np.argsort(s9[nm][te], kind="stable") ==
                                                          np.argsort(tf[f"s_{nm}_r9"].to_numpy(), kind="stable")).all()))
        jt = jitter(ids_all[te])
        check(f"{cname}:jitter_column", bool((jt == tf["jitter_1e-10"].to_numpy()).all()))

        # mechanism assertion from independent weights
        ref_of = fm.groupby("pos")["ref"].first().to_dict()
        tps = sorted(set(pos_all[te].tolist()))
        altmax = max(abs(w["onehot"][(p - 1) * 20 + AA.index(a)]) for p in tps for a in AA if a != ref_of[p])
        rw = np.asarray([w["onehot"][(p - 1) * 20 + AA.index(ref_of[p])] for p in tps])
        check(f"{cname}:onehot_mechanism", altmax == 0.0 and float(rw.max() - rw.min()) < 1e-8,
              f"altmax={altmax:.2e} ref_spread={rw.max() - rw.min():.2e}")

        ty = y[te]
        tids = ids_all[te]
        tpos = pos_all[te]
        tperms = perms_for(len(ty))
        ps_rand = per_seed_regrets(ty, None, tids, tperms, "baseline_tie_robust")
        rr = float(ps_rand.mean())
        check(f"{cname}:random_regret", rr == res["random_regret_mean"], f"{rr:.9f}")
        boot_npz = np.load(ROOT / f"results/caliber_{cname}_boot.npz", allow_pickle=False)
        check(f"{cname}:per_seed_random_bitwise", bool((ps_rand == boot_npz["per_seed_random"]).all()))

        plist = sorted(set(tpos.tolist()))
        prows = [np.flatnonzero(tpos == p) for p in plist]
        rng = np.random.default_rng(cfg["bootstrap_seed"])
        boot = {nm: {tc: np.empty(REPS) for tc in TCS} for nm in ARMS}
        boot_rand = np.empty(REPS)
        ps = {nm: {tc: per_seed_regrets(ty, s9[nm][te], tids, tperms, tc, jt) for tc in TCS} for nm in ARMS}
        for nm in ARMS:
            for tc in TCS:
                check(f"{cname}:per_seed_{nm}_{tc}_bitwise", bool((ps[nm][tc] == boot_npz[f"per_seed_{nm}_{tc}"]).all()))
        for b in range(REPS):
            sampled = rng.integers(0, len(plist), size=len(plist))
            idx = np.concatenate([prows[i] for i in sampled])
            bl = ty[idx]
            bids = np.asarray([f"{tids[i]}#{r}" for r, i in enumerate(idx)])
            bperms = perms_for(len(bl))
            boot_rand[b] = regret_mean(bl, None, bids, bperms, "baseline_tie_robust")
            for nm in ARMS:
                for tc in TCS:
                    boot[nm][tc][b] = regret_mean(bl, s9[nm][te][idx], bids, bperms, tc, jt[idx])
            if b % 1000 == 0:
                print(f"{cname} boot {b}/{REPS}", flush=True)
        check(f"{cname}:boot_random_bitwise", bool((boot_rand == boot_npz["boot_random"]).all()))
        for nm in ARMS:
            for tc in TCS:
                check(f"{cname}:boot_{nm}_{tc}_bitwise", bool((boot[nm][tc] == boot_npz[f"boot_{nm}_{tc}"]).all()))
                dist = boot[nm][tc] - boot_rand
                point = float(ps[nm][tc].mean() - ps_rand.mean())
                ci = [float(v) for v in np.percentile(dist, [2.5, 97.5])]
                p = sign_p(dist)
                rel = 100.0 * (-point) / rr
                got = res["arms"][nm][tc]
                check(f"{cname}:stats_{nm}_{tc}", point == got["delta"] and ci[0] == got["ci95"][0]
                      and ci[1] == got["ci95"][1] and p == got["p"]
                      and abs(rel - got["relative_regret_reduction_pct"]) < 1e-9,
                      f"delta={point:.6f} rel={rel:.4f}% p={p:.4f}")
            # verdict re-application
            rob = [res["arms"][nm][tc] for tc in ["perturb_1e-10", "idhash"]]
            ben = all(r["delta"] < 0 and r["ci95"][1] < 0 and r["p"] < 0.05 for r in rob)
            harm = all(r["delta"] > 0 and r["ci95"][0] > 0 and r["p"] < 0.05 for r in rob)
            base = res["arms"][nm]["baseline_tie_robust"]
            base_sig = bool((base["ci95"][1] < 0 or base["ci95"][0] > 0) and base["p"] < 0.05)
            vd = "CONFIRMED_BENEFIT" if ben else "CONFIRMED_HARM" if harm else "TIE_FRAGILE" if base_sig else "NULL_BOUNDARY"
            check(f"{cname}:verdict_{nm}", vd == res["verdicts"][nm], vd)
            # degeneracy round9
            u, c = np.unique(s9[nm][te], return_counts=True)
            dg = res["degeneracy"][nm]
            span_nm = float(raw[nm][te].max() - raw[nm][te].min())
            check(f"{cname}:degeneracy_{nm}_r9", int(u.size) == dg["distinct_round9"]
                  and int(c.max()) == dg["largest_tie_group_round9"]
                  and abs(float(c[c > 1].sum() / len(ty)) - dg["frac_rows_in_tie_groups_round9"]) < 1e-12
                  and dg["snapped_to_constant"] == (span_nm < 1e-7)
                  and abs(span_nm - dg["test_span_raw"]) < 1e-9)
            ss_res = float(((ty - raw[nm][te]) ** 2).sum())
            ss_tot = float(((ty - ty.mean()) ** 2).sum())
            check(f"{cname}:r2_{nm}", abs(1 - ss_res / ss_tot - dg["test_r2_raw"]) < 1e-8)

        # extra contrasts
        for cn, (a, bnm) in {"esm_minus_onehot": ("onehot", "esm"), "esm_minus_kmer": ("kmer", "esm")}.items():
            for tc in TCS:
                dist = boot[bnm][tc] - boot[a][tc]
                point = float(ps[bnm][tc].mean() - ps[a][tc].mean())
                ci = [float(v) for v in np.percentile(dist, [2.5, 97.5])]
                p = sign_p(dist)
                got = res["contrasts_extra"][cn][tc]
                check(f"{cname}:contrast_{cn}_{tc}", point == got["delta"] and ci[0] == got["ci95"][0]
                      and ci[1] == got["ci95"][1] and p == got["p"])

        # dev diagnostics
        dvids = ids_all[dv]
        dperms = perms_for(int(dv.sum()))
        for nm in ARMS:
            k = max(3, int(np.ceil(0.1 * int(dv.sum()))))
            px = np.lexsort((np.arange(int(dv.sum())), dvids, -s9[nm][dv]))[:k]
            tx = np.lexsort((np.arange(int(dv.sum())), dvids, -y[dv]))[:k]
            rec = len(set(px.tolist()) & set(tx.tolist())) / k
            dreg = regret_mean(y[dv], s9[nm][dv], dvids, dperms, "baseline_tie_robust")
            check(f"{cname}:dev_{nm}", abs(rec - res["dev_diagnostics"][nm]["tail_recall_tie_robust"]) < 1e-12
                  and abs(dreg - res["dev_diagnostics"][nm]["dev_bon16_mean_regret"]) < 1e-9)

    # q4 predictability independent recompute (scipy spearmanr)
    pred = json.loads((ROOT / "results/predictability.json").read_text())
    per_pos = pred["per_position"]
    reduction = np.asarray([r["regret_reduction"] for r in per_pos])
    coverage = np.asarray([wt_logprob[r["pos"] - 1] for r in per_pos], dtype=float)
    rho = float(spearmanr(reduction, coverage).statistic)
    check("q4_rho", abs(rho - pred["spearman_rho"]) < 1e-9, f"{rho:.6f} vs {pred['spearman_rho']:.6f}")
    prng = np.random.default_rng(20261285)
    cnt = 0
    for t in range(10000):
        rp = float(spearmanr(reduction, prng.permutation(coverage)).statistic)
        if abs(rp) >= abs(rho):
            cnt += 1
    perm_p = (cnt + 1) / 10001
    check("q4_perm_p", abs(perm_p - pred["permutation_p_two_sided"]) < 1e-12, f"{perm_p:.6f}")
    check("q4_direction", bool(rho > 0 and perm_p < 0.05) == pred["direction_confirmed"])

    manifest = json.loads((ROOT / "results/input_manifest.json").read_text())
    manifest_after = json.loads((ROOT / "results/input_manifest_after.json").read_text())
    check("input_manifest_unchanged", manifest == manifest_after)
    check("input_manifest_v1_derived", manifest["v1_derived"] == protocol["read_only_inputs"]["v1_derived_sha256"])

    out = {"round": 2, "failures": FAILURES, "n_checks_approx": "see log",
           "embedding_maxdiff": dX, "logprob_maxdiff": dlp,
           "verdicts": {c: summary["calibers"][c]["verdicts"] for c in summary["calibers"]}}
    (ROOT / "verification").mkdir(exist_ok=True)
    (ROOT / "verification/round2_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(f"ROUND2 {'PASS' if not FAILURES else 'FAIL'} failures={FAILURES}", flush=True)
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()