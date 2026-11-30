#!/usr/bin/env python3
"""GSE304851 (GCK Y2H DMS) missense-only formal frozen evaluation surface.

Background: TIE_ROBUST_AUDIT_20261130 showed the v1 headline 6.30% benefit on the
full pool is a reference/synonymous-detection effect; within missense variants the
v1-trained one-hot proxy has zero discrimination (post-hoc diagnostic null).
This surface formalizes missense-only evaluation with missense-only training:
two pre-registered split calibers (A = v1 split missense subset, primary;
B = missense-first re-split), three proxy arms (one-hot ridge, k-mer ridge,
ESM2 frozen-embedding ridge) + random, equal-budget BoN-16, position-cluster
bootstrap, tie-robust significance. A benefit claim requires BOTH robust tie
calibers (perturb_1e-10 and idhash) to confirm (GBA1 artifact guard).

Protocol gse304851_missense_frozen_protocol.json frozen (SHA-256) before compute.
One-shot test evaluation per caliber. Reuses esm_common.py for ESM2 extraction,
alpha selection, ridge, and tie-robust evaluation primitives.
"""
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import esm_common as esm

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_gse304851_missense_v1"
V1 = TEAMS / "paper1_gse304851_external_benefit_v1"
PROTOCOL_PATH = HERE / "gse304851_missense_frozen_protocol.json"
AA = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INT = {a: i for i, a in enumerate(AA)}
SEEDS = esm.SEEDS  # range(20261130, 20261330), 200 seeds
REPS = 5000
TIE_CALIBERS = ["baseline_tie_robust", "perturb_1e-10", "idhash"]
ROBUST = ["perturb_1e-10", "idhash"]
ARMS = ["onehot", "kmer", "esm"]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def jitter_for(ids):
    return np.array([1e-10 * ((int(hashlib.sha256(("gckmissense-perturb:" + str(i)).encode()).hexdigest()[:16], 16)
                               / 2 ** 64) - 0.5) for i in ids], dtype=np.float64)


def hashes_for(ids):
    return [hashlib.sha256(("gckmissense-idhash:" + str(i)).encode()).hexdigest() for i in ids]


def onehot_xsafe(seqs, maxlen):
    x = np.zeros((len(seqs), maxlen * 20), dtype=np.float64)
    for i, s in enumerate(seqs):
        for j, ch in enumerate(s[:maxlen]):
            if ch in AA_TO_INT:
                x[i, j * 20 + AA_TO_INT[ch]] = 1.0
    return x


def kmer2_xsafe(seqs):
    x = np.zeros((len(seqs), 400), dtype=np.float64)
    for i, s in enumerate(seqs):
        cnt = 0
        for j in range(len(s) - 1):
            a, b = s[j], s[j + 1]
            if a in AA_TO_INT and b in AA_TO_INT:
                x[i, AA_TO_INT[a] * 20 + AA_TO_INT[b]] += 1.0
                cnt += 1
        x[i] /= cnt
    return x


def ridge_gram(gram, b, alpha):
    return np.linalg.solve(gram + alpha * np.eye(gram.shape[0]), b)


def select_alpha_gram(X, y, train_positions, salt):
    # identical convention to esm.select_alpha; Gram precomputed once (bitwise-identical
    # inputs to np.linalg.solve as esm.ridge_fit, which rebuilds the same Gram per alpha)
    rank = np.asarray([hashlib.sha256(f"{salt}_sub:{p}".encode()).hexdigest() for p in train_positions])
    order = np.argsort(rank, kind="stable")
    cut = int(0.8 * len(order))
    Xs, ys = X[order[:cut]], y[order[:cut]]
    gram = Xs.T @ Xs
    b = Xs.T @ ys
    best_alpha, best_mse = None, float("inf")
    for alpha in esm.ALPHAS:
        w = ridge_gram(gram, b, alpha)
        mse = float(np.mean((X[order[cut:]] @ w - y[order[cut:]]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    return best_alpha, best_mse


def regrets_idhash(labels, scores, ids, perms):
    oracle_value = labels[esm.oracle_index(labels, ids)]
    hh = hashes_for(ids)
    regrets = np.empty(len(perms))
    chosen = np.empty(len(perms), dtype=int)
    for k, order in enumerate(perms):
        prefix = order[:16]
        best = scores[prefix].max()
        tied = [int(i) for i in prefix if scores[i] == best]
        idx = min(tied, key=lambda i: (hh[i], i)) if len(tied) > 1 else tied[0]
        chosen[k] = idx
        regrets[k] = oracle_value - labels[idx]
    return regrets, chosen


def arm_regrets(labels, scores9, ids, perms, tc, jitter=None):
    if tc == "baseline_tie_robust":
        return esm.selected_regrets(labels, scores9, ids, perms)
    if tc == "perturb_1e-10":
        return esm.selected_regrets(labels, scores9 + jitter, ids, perms)
    if tc == "idhash":
        return regrets_idhash(labels, scores9, ids, perms)
    raise ValueError(tc)


def degeneracy(raw, eval9, labels, stab):
    u, c = np.unique(eval9, return_counts=True)
    gaps = np.diff(u)
    nz = gaps[gaps > 0]
    ss_res = float(((labels - raw) ** 2).sum())
    ss_tot = float(((labels - labels.mean()) ** 2).sum())
    return {"distinct_raw": int(np.unique(raw).size), "distinct_round9": int(u.size),
            "largest_tie_group_round9": int(c.max()),
            "frac_rows_in_tie_groups_round9": float(c[c > 1].sum() / len(eval9)),
            "min_nonzero_gap_round9": float(nz.min()) if nz.size else None,
            "test_r2_raw": 1.0 - ss_res / ss_tot,
            "test_spearman_raw": esm.spearman(raw, labels),
            "test_span_raw": stab["span_raw"], "snapped_to_constant": stab["snapped_to_constant"]}


def verdict_of(res):
    rob = [res[tc] for tc in ROBUST]
    ben = all(r["delta"] < 0 and r["ci95"][1] < 0 and r["p"] < 0.05 for r in rob)
    harm = all(r["delta"] > 0 and r["ci95"][0] > 0 and r["p"] < 0.05 for r in rob)
    base = res["baseline_tie_robust"]
    base_sig = bool((base["ci95"][1] < 0 or base["ci95"][0] > 0) and base["p"] < 0.05)
    if ben:
        return "CONFIRMED_BENEFIT"
    if harm:
        return "CONFIRMED_HARM"
    if base_sig:
        return "TIE_FRAGILE"
    return "NULL_BOUNDARY"


def build_split(frame, salt, expected):
    positions = sorted(frame["pos"].unique(), key=lambda p: hashlib.sha256(f"{salt}:{p}".encode()).hexdigest())
    n = len(positions)
    n_train = int(round(n * 0.7))
    n_dev = int(round(n * 0.15))
    train_p = set(positions[:n_train])
    dev_p = set(positions[n_train:n_train + n_dev])
    train_mask = frame["pos"].isin(train_p).to_numpy()
    dev_mask = frame["pos"].isin(dev_p).to_numpy()
    test_mask = ~(train_mask | dev_mask)
    got = {"train_positions": len(train_p), "dev_positions": len(dev_p),
           "test_positions": int(frame.loc[test_mask, "pos"].nunique()),
           "train_variants": int(train_mask.sum()), "dev_variants": int(dev_mask.sum()),
           "test_variants": int(test_mask.sum())}
    assert got == expected, f"split mismatch: {got} vs {expected}"
    return train_mask, dev_mask, test_mask, got


def run_caliber(name, cfg, frame_m, ref, X_esm64, wt_logprob, protocol):
    print(f"=== caliber {name} ===", flush=True)
    train_mask, dev_mask, test_mask, split_counts = build_split(frame_m, cfg["salt"], cfg["expected_split"])
    y = frame_m["score"].to_numpy(dtype=float)
    ids_all = frame_m["hgvs"].astype(str).tolist()
    pos_all = frame_m["pos"].tolist()
    seqs = frame_m["sequence"].tolist()
    train_pos_list = frame_m.loc[train_mask, "pos"].tolist()

    X_oh = onehot_xsafe(seqs, len(ref))
    X_km = kmer2_xsafe(seqs)
    alpha_oh, mse_oh = select_alpha_gram(X_oh[train_mask], y[train_mask], train_pos_list, cfg["salt"])
    gram_full = X_oh[train_mask].T @ X_oh[train_mask]
    w_oh = ridge_gram(gram_full, X_oh[train_mask].T @ y[train_mask], alpha_oh)
    alpha_km, mse_km = esm.select_alpha(X_km[train_mask], y[train_mask], train_pos_list, cfg["salt"])
    w_km = esm.ridge_fit(X_km[train_mask], y[train_mask], alpha_km)
    alpha_esm, mse_esm = esm.select_alpha(X_esm64[train_mask], y[train_mask], train_pos_list, cfg["salt"])
    w_esm = esm.ridge_fit(X_esm64[train_mask], y[train_mask], alpha_esm)
    raw = {"onehot": X_oh @ w_oh, "kmer": X_km @ w_km, "esm": X_esm64 @ w_esm}
    # degenerate-arm stabilization (frozen protocol): range < 1e-7 within a half -> snap to mean
    stab_info = {}
    s9 = {}
    for nm in ARMS:
        v = raw[nm].copy()
        stab_info[nm] = {}
        for half, mask in [("test", test_mask), ("dev", dev_mask)]:
            span = float(v[mask].max() - v[mask].min())
            snapped = span < 1e-7
            if snapped:
                v[mask] = v[mask].mean()
            stab_info[nm][half] = {"span_raw": span, "snapped_to_constant": snapped}
        s9[nm] = esm.tie_robust(v)
    print(f"alpha onehot={alpha_oh} kmer={alpha_km} esm={alpha_esm}", flush=True)

    # one-hot mechanism assertion: test-position alt weights exactly 0; ref weights all equal
    test_pos_set = sorted(set(frame_m.loc[test_mask, "pos"].tolist()))
    ref_of = frame_m.groupby("pos")["ref"].first().to_dict()
    alt_w_max = 0.0
    ref_ws = []
    for p in test_pos_set:
        rp = ref_of[p]
        ref_ws.append(w_oh[(p - 1) * 20 + AA_TO_INT[rp]])
        for a in AA:
            if a != rp:
                alt_w_max = max(alt_w_max, abs(w_oh[(p - 1) * 20 + AA_TO_INT[a]]))
    ref_w_arr = np.asarray(ref_ws)
    ref_spread = float(ref_w_arr.max() - ref_w_arr.min())
    total_ref_w = sum(w_oh[(p - 1) * 20 + AA_TO_INT[ref[p - 1]]] for p in range(1, len(ref) + 1)
                      if ref[p - 1] in AA_TO_INT)
    pred_const = total_ref_w - float(ref_w_arr.mean())
    test_span = float(raw["onehot"][test_mask].max() - raw["onehot"][test_mask].min())
    mech = {"alt_weight_max_abs_test_positions": float(alt_w_max),
            "ref_weight_spread_across_test_positions": ref_spread,
            "n_unique_ref_weights": int(np.unique(ref_w_arr).size),
            "ref_weight_mean": float(ref_w_arr.mean()),
            "predicted_constant_test_missense_score": float(pred_const),
            "max_abs_deviation_from_predicted_constant": float(np.abs(raw["onehot"][test_mask] - pred_const).max()),
            "test_score_range_raw": test_span}
    assert alt_w_max == 0.0, "test-position alt weights must be exactly 0"
    assert ref_spread < 1e-8 and test_span < 1e-7, "one-hot mechanism assertion failed"

    # dev diagnostics (descriptive only, no gate)
    dev_labels = y[dev_mask]
    dev_ids = [ids_all[i] for i in np.flatnonzero(dev_mask)]
    dev_perms = [esm.order_for_seed(len(dev_labels), s) for s in SEEDS]
    dev_diag = {}
    for nm in ARMS:
        rec = esm.tail_recall(dev_labels, s9[nm][dev_mask], dev_ids)
        dreg = float(esm.selected_regrets(dev_labels, s9[nm][dev_mask], dev_ids, dev_perms)[0].mean())
        dev_diag[nm] = {"tail_recall_tie_robust": rec, "dev_bon16_mean_regret": dreg}

    # test evaluation, one shot
    test_labels = y[test_mask]
    test_ids = [ids_all[i] for i in np.flatnonzero(test_mask)]
    test_pos = [pos_all[i] for i in np.flatnonzero(test_mask)]
    test_perms = [esm.order_for_seed(len(test_labels), s) for s in SEEDS]
    jitter = jitter_for(test_ids)
    per_seed_rand, _ = esm.selected_regrets(test_labels, None, test_ids, test_perms)
    random_regret = float(per_seed_rand.mean())
    per_seed = {}
    chosen_baseline = {}
    for nm in ARMS:
        per_seed[nm] = {}
        for tc in TIE_CALIBERS:
            reg, ch = arm_regrets(test_labels, s9[nm][test_mask], test_ids, test_perms, tc, jitter)
            per_seed[nm][tc] = reg
            if tc == "baseline_tie_robust":
                chosen_baseline[nm] = ch

    plist = sorted(set(test_pos))
    prows = [np.asarray([i for i, p in enumerate(test_pos) if p == pl], dtype=int) for pl in plist]
    rng = np.random.default_rng(cfg["bootstrap_seed"])
    boot = {nm: {tc: np.empty(REPS) for tc in TIE_CALIBERS} for nm in ARMS}
    boot_rand = np.empty(REPS)
    for b in range(REPS):
        sampled = rng.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in sampled])
        bl = test_labels[idx]
        bids = [f"{test_ids[i]}#{r}" for r, i in enumerate(idx)]
        bperms = [esm.order_for_seed(len(bl), s) for s in SEEDS]
        boot_rand[b] = esm.selected_regrets(bl, None, bids, bperms)[0].mean()
        for nm in ARMS:
            sc9 = s9[nm][test_mask][idx]
            jt = jitter[idx]
            for tc in TIE_CALIBERS:
                boot[nm][tc][b] = arm_regrets(bl, sc9, bids, bperms, tc, jt)[0].mean()
        if b % 500 == 0:
            print(f"{name} bootstrap {b}/{REPS}", flush=True)

    def contrast_stats(dist, point):
        ci = [float(v) for v in np.percentile(dist, [2.5, 97.5])]
        p = float(esm.sign_p(dist, REPS))
        return {"delta": float(point), "ci95": ci, "p": p,
                "relative_regret_reduction_pct": 100.0 * (-float(point)) / random_regret,
                "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}

    arm_results, verdicts = {}, {}
    for nm in ARMS:
        arm_results[nm] = {}
        for tc in TIE_CALIBERS:
            point = float(per_seed[nm][tc].mean() - per_seed_rand.mean())
            arm_results[nm][tc] = contrast_stats(boot[nm][tc] - boot_rand, point)
        arm_results[nm]["mean_regret_baseline"] = float(per_seed[nm]["baseline_tie_robust"].mean())
        verdicts[nm] = verdict_of(arm_results[nm])
    extra_contrasts = {}
    for cname, (a, bnm) in {"esm_minus_onehot": ("onehot", "esm"), "esm_minus_kmer": ("kmer", "esm")}.items():
        extra_contrasts[cname] = {}
        for tc in TIE_CALIBERS:
            point = float(per_seed[bnm][tc].mean() - per_seed[a][tc].mean())
            extra_contrasts[cname][tc] = contrast_stats(boot[bnm][tc] - boot[a][tc], point)

    diag = {nm: degeneracy(raw[nm][test_mask], s9[nm][test_mask], test_labels, stab_info[nm]["test"]) for nm in ARMS}

    # q4 coverage predictability (primary caliber A only, esm arm, baseline tie caliber)
    predictability = None
    if name == "A_primary":
        pindex = {p: k for k, p in enumerate(plist)}
        pos_reg_esm = np.zeros(len(plist))
        pos_reg_rand = np.zeros(len(plist))
        for k in range(len(SEEDS)):
            pos_reg_esm[pindex[test_pos[chosen_baseline["esm"][k]]]] += per_seed["esm"]["baseline_tie_robust"][k]
            pos_reg_rand[pindex[test_pos[int(test_perms[k][0])]]] += per_seed_rand[k]
        reduction = (pos_reg_rand - pos_reg_esm) / len(SEEDS)
        coverage = np.asarray([wt_logprob[p - 1] for p in plist], dtype=float)
        rho = esm.spearman(reduction, coverage)
        prng = np.random.default_rng(20261285)
        nperm = 10000
        perm_rhos = np.empty(nperm)
        for t in range(nperm):
            perm_rhos[t] = esm.spearman(reduction, prng.permutation(coverage))
        perm_p = float((np.abs(perm_rhos) >= abs(rho)).sum() + 1) / (nperm + 1)
        predictability = {
            "proxy": "ESM2 WT masked-marginal log-probability per position (evolutionary coverage proxy)",
            "outcome": "per-test-position mean regret reduction (random - esm, baseline tie-robust, 200 seeds)",
            "n_positions": len(plist), "spearman_rho": rho,
            "permutation_p_two_sided": perm_p, "n_permutations": nperm,
            "preregistered_direction": "positive", "direction_confirmed": bool(rho > 0 and perm_p < 0.05),
            "per_position": [{"pos": int(p), "wt_masked_logprob": float(coverage[k]),
                              "regret_reduction": float(reduction[k])} for k, p in enumerate(plist)]}

    # save frames + bootstrap arrays
    out = {"caliber": name, "split": split_counts,
           "alpha": {"onehot": alpha_oh, "kmer": alpha_km, "esm": alpha_esm},
           "subval_mse": {"onehot": mse_oh, "kmer": mse_km, "esm": mse_esm},
           "dev_diagnostics": dev_diag,
           "random_regret_mean": random_regret,
           "arms": arm_results, "verdicts": verdicts,
           "contrasts_extra": extra_contrasts,
           "degeneracy": diag, "mechanism_onehot": mech, "stabilization": stab_info,
           "test_evaluations": 1}
    tf = pd.DataFrame({"id": test_ids, "pos": test_pos, "label": test_labels,
                       "jitter_1e-10": jitter,
                       **{f"s_{nm}_raw": raw[nm][test_mask] for nm in ARMS},
                       **{f"s_{nm}_r9": s9[nm][test_mask] for nm in ARMS}})
    tf.to_csv(ROOT / f"results/test_frame_{name}.tsv.gz", sep="\t", index=False)
    df = pd.DataFrame({"id": dev_ids, "pos": [pos_all[i] for i in np.flatnonzero(dev_mask)],
                       "label": dev_labels,
                       **{f"s_{nm}_raw": raw[nm][dev_mask] for nm in ARMS},
                       **{f"s_{nm}_r9": s9[nm][dev_mask] for nm in ARMS}})
    df.to_csv(ROOT / f"results/dev_frame_{name}.tsv.gz", sep="\t", index=False)
    arrays = {"boot_random": boot_rand, "per_seed_random": per_seed_rand,
              "test_labels": test_labels, "test_pos": np.asarray(test_pos)}
    for nm in ARMS:
        for tc in TIE_CALIBERS:
            arrays[f"boot_{nm}_{tc}"] = boot[nm][tc]
            arrays[f"per_seed_{nm}_{tc}"] = per_seed[nm][tc]
    np.savez(ROOT / f"results/caliber_{name}_boot.npz", **arrays)
    print(f"{name} verdicts: {verdicts}", flush=True)
    return out, predictability


def main():
    assert os.environ.get("CUBLAS_WORKSPACE_CONFIG") == ":4096:8", "CUBLAS_WORKSPACE_CONFIG must be :4096:8"
    protocol = json.loads(PROTOCOL_PATH.read_text())
    digest = sha(PROTOCOL_PATH)
    ROOT.mkdir(parents=True, exist_ok=True)
    (ROOT / "protocol").mkdir(exist_ok=True)
    (ROOT / "results").mkdir(exist_ok=True)
    recorded = ROOT / "protocol/protocol_sha256.txt"
    if recorded.exists():
        assert recorded.read_text().strip() == digest, "protocol changed after freeze"
    else:
        recorded.write_text(digest + "\n")
    (ROOT / "protocol/gse304851_missense_frozen_protocol.json").write_text(PROTOCOL_PATH.read_text())
    print(f"protocol sha256 {digest}", flush=True)

    # input manifest (read-only v1 artifacts + library + model weights), before compute
    from huggingface_hub import try_to_load_from_cache
    inputs = {
        "v1_derived": V1 / "derived/gse304851_derived.tsv.gz",
        "v1_summary": V1 / "results/summary.json",
        "v1_runner_repo": HERE / "run_gse304851_external.py",
        "v1_runner_root": V1 / "run_gse304851_external.py",
        "v1_runner_derived": V1 / "derived/run_gse304851_external.py",
        "esm_common": HERE / "esm_common.py",
    }
    for wname in protocol["model"]["weight_sha256"]:
        cached = try_to_load_from_cache(protocol["model"]["hf_id"], wname)
        assert cached, f"missing weight {wname}"
        inputs[f"weight_{wname}"] = Path(cached)
    manifest = {k: sha(p) for k, p in inputs.items()}
    for k, want in [("v1_derived", protocol["read_only_inputs"]["v1_derived_sha256"]),
                    ("v1_summary", protocol["read_only_inputs"]["v1_summary_sha256"]),
                    ("v1_runner_repo", protocol["read_only_inputs"]["v1_runner_sha256"]),
                    ("esm_common", protocol["read_only_inputs"]["esm_common_sha256"])]:
        assert manifest[k] == want, f"input artifact changed: {k}"
    for wname, want in protocol["model"]["weight_sha256"].items():
        assert manifest[f"weight_{wname}"] == want, f"model weight changed: {wname}"
    esm.dump_json(manifest, ROOT / "results/input_manifest.json")

    # load + eligibility + reference reconstruction
    frame = pd.read_csv(inputs["v1_derived"], sep="\t")
    assert sha(inputs["v1_derived"]) == protocol["source"]["derived_sha256"]
    assert len(frame) == protocol["eligibility"]["expected_total_rows"]
    syn = frame["hgvs"].str.endswith("=")
    assert int(syn.sum()) == protocol["eligibility"]["expected_synonymous_rows"]
    assert frame["hgvs"].is_unique
    syn_seqs = frame.loc[syn, "sequence"].unique()
    assert len(syn_seqs) == 1
    ref = syn_seqs[0]
    assert len(ref) == protocol["source"]["reference"]["length"]
    assert hashlib.sha256(ref.encode()).hexdigest() == protocol["source"]["reference"]["sequence_sha256"]
    x_positions = [i + 1 for i, c in enumerate(ref) if c == "X"]
    assert x_positions == [12, 13, 15, 31, 39, 56, 90, 102, 104, 136, 140, 142, 161, 169, 291, 346, 414, 458, 459]
    assert set(frame["pos"]) == set(range(1, 466)) - set(x_positions) - {1}
    for r in frame.itertuples():
        assert ref[r.pos - 1] == r.ref, f"ref mismatch {r.hgvs}"
        expect = ref if r.alt == "=" else ref[:r.pos - 1] + r.alt + ref[r.pos:]
        assert r.sequence == expect, f"sequence mismatch {r.hgvs}"
    frame_m = frame.loc[~syn].reset_index(drop=True)
    assert len(frame_m) == protocol["eligibility"]["expected_missense_rows"]
    assert frame_m["pos"].nunique() == protocol["eligibility"]["expected_positions"]
    assert frame_m["alt"].isin(list(AA)).all() and (frame_m["alt"] != frame_m["ref"]).all()
    print(f"missense frame {frame_m.shape}, WT sha ok", flush=True)

    # ESM2 embeddings once for the full missense frame (shared by both calibers)
    emb_npz = ROOT / "results/embeddings.npz"
    if emb_npz.exists():
        cached = np.load(emb_npz, allow_pickle=False)
        X_esm = cached["X_esm"]
        wt_logprob = cached["wt_masked_logprob"]
        assert np.array_equal(cached["pos"], frame_m["pos"].to_numpy())
        assert np.array_equal(cached["hgvs"], frame_m["hgvs"].to_numpy(dtype=str))
        print("reusing cached embeddings", flush=True)
    else:
        X_esm, wt_logprob = esm.extract_embeddings(frame_m, ref, None, protocol, emb_npz)
    X_esm64 = X_esm.astype(np.float64)

    results, predictability = {}, None
    for name in ["A_primary", "B_secondary"]:
        cfg = protocol["split_calibers"][name]
        out, pred = run_caliber(name, cfg, frame_m, ref, X_esm64, wt_logprob, protocol)
        results[name] = out
        if pred is not None:
            predictability = pred

    headline_parts = []
    for name in results:
        v = results[name]["verdicts"]
        headline_parts.append(f"{name}: " + ", ".join(f"{nm}={v[nm]}" for nm in ARMS))
    any_benefit = any(results[c]["verdicts"][nm] == "CONFIRMED_BENEFIT" for c in results for nm in ARMS)
    summary = {
        "analysis_id": protocol["analysis_id"],
        "protocol_sha256": digest,
        "surface": "GSE304851 GCK Y2H DMS, missense-only formal frozen evaluation",
        "prior_test_exposure": protocol["prior_test_exposure_disclosure"],
        "missense_rows": len(frame_m), "positions": int(frame_m["pos"].nunique()),
        "calibers": results,
        "predictability_q4": {k: v for k, v in predictability.items() if k != "per_position"},
        "any_confirmed_benefit": any_benefit,
        "headline": "; ".join(headline_parts),
        "honest_positioning": ("GSE304851 v1 full-pool benefit is reference/synonymous detection; within-missense "
                               "discrimination at held-out positions is claimable only for CONFIRMED_BENEFIT arms"),
        "test_evaluations_per_caliber": 1,
    }
    esm.dump_json(summary, ROOT / "results/summary.json")
    esm.dump_json(predictability, ROOT / "results/predictability.json")
    esm.dump_json({c: results[c]["mechanism_onehot"] for c in results}, ROOT / "results/mechanism.json")

    manifest_after = {k: sha(p) for k, p in inputs.items()}
    esm.dump_json(manifest_after, ROOT / "results/input_manifest_after.json")
    assert manifest_after == manifest, "read-only inputs changed during run"
    print(json.dumps({k: summary[k] for k in ["headline", "any_confirmed_benefit", "predictability_q4"]}, indent=1), flush=True)
    print("DONE", flush=True)


if __name__ == "__main__":
    main()