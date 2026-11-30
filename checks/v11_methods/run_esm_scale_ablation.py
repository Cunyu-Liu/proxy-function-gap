#!/usr/bin/env python3
"""ESM2 model-scale ablation (t12_35M vs t6_8M) on the three external-benefit surfaces.

New model scale (esm2_t12_35M, 12 layers / 480 dim / 960-dim concat features) on the
SAME read-only position-cluster splits, SAME ridge head / alpha selection / tie-robust
BoN-16 evaluation as the frozen 8M runs. The 8M arm is recomputed from the frozen
cached embeddings (read-only, hash-verified) and anchored to the frozen 8M summaries;
the paired esm35-minus-esm8 contrast shares bootstrap resampling across arms.

Honest disclosure: all three splits were already evaluated (ridge v1, 8M ESM, RGS
v3.1). NOT a blind test. Protocol esm_scale_ablation_frozen_protocol.json frozen
(SHA-256) before any 35M extraction or evaluation. One-shot test per surface.

Commands: extract / gates / test --name NAME / summarize / all
"""
import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import esm_common as E

TEAMS = E.TEAMS
ROOT = TEAMS / "paper1_esm_scale_ablation_v1"
PROTOCOL_PATH = HERE / "esm_scale_ablation_frozen_protocol.json"
SEEDS = E.SEEDS
REPS = 5000
THRESHOLD = 0.5
SURFACES = ["gba1", "rad51d", "gck_missense"]
AA = E.AA
AA_TO_INT = E.AA_TO_INT
ARMS = ["esm35", "esm8", "onehot"]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def protocol():
    return json.loads(PROTOCOL_PATH.read_text())


def protocol_digest():
    return sha(PROTOCOL_PATH)


def assert_protocol():
    recorded = ROOT / "protocol/protocol_sha256.txt"
    assert recorded.exists(), "protocol must be frozen (sha256 recorded) before compute"
    assert recorded.read_text().strip() == protocol_digest(), "protocol changed after freeze"


def assert_env():
    assert os.environ.get("CUBLAS_WORKSPACE_CONFIG") == ":4096:8", "CUBLAS_WORKSPACE_CONFIG=:4096:8 required"


def load_surface(name, proto):
    cfg = proto["surfaces"][name]
    if name in ("gba1", "rad51d"):
        ecfg = E.CONFIGS[name]
        for k in ("derived_rel", "derived_sha256", "ref_sha256", "salt", "expected_n",
                  "expected_positions", "expected_split"):
            assert cfg[k] == ecfg[k], f"{name}: protocol vs esm_common mismatch on {k}"
        frame, ref = E.load_surface(cfg)
    else:
        derived = TEAMS / cfg["derived_rel"]
        assert sha(derived) == cfg["derived_sha256"]
        frame = pd.read_csv(derived, sep="\t")
        assert len(frame) == cfg["expected_total_rows"]
        syn = frame["hgvs"].str.endswith("=")
        assert int(syn.sum()) == cfg["expected_synonymous_rows"]
        assert frame["hgvs"].is_unique
        syn_seqs = frame.loc[syn, "sequence"].unique()
        assert len(syn_seqs) == 1
        ref = syn_seqs[0]
        assert len(ref) == 465
        assert hashlib.sha256(ref.encode()).hexdigest() == cfg["ref_sha256"]
        x_positions = [i + 1 for i, c in enumerate(ref) if c == "X"]
        assert x_positions == cfg["x_positions"]
        assert set(frame["pos"]) == set(range(1, 466)) - set(x_positions) - {1}
        for r in frame.itertuples():
            assert ref[r.pos - 1] == r.ref, f"ref mismatch {r.hgvs}"
            expect = ref if r.alt == "=" else ref[:r.pos - 1] + r.alt + ref[r.pos:]
            assert r.sequence == expect, f"sequence mismatch {r.hgvs}"
        frame = frame.loc[~syn].reset_index(drop=True)
        assert len(frame) == cfg["expected_n"]
        assert frame["pos"].nunique() == cfg["expected_positions"]
        assert frame["alt"].isin(list(AA)).all() and (frame["alt"] != frame["ref"]).all()
    train_mask, dev_mask, test_mask = E.make_split(frame, cfg)
    return frame, ref, train_mask, dev_mask, test_mask


def load_cached(name, cfg, frame, key):
    z = np.load(TEAMS / cfg[key], allow_pickle=False)
    assert np.array_equal(z["pos"], frame["pos"].to_numpy())
    assert np.array_equal(z["hgvs"], frame["hgvs"].to_numpy(dtype=str))
    return z


def onehot_xsafe(seqs, maxlen):
    x = np.zeros((len(seqs), maxlen * 20), dtype=np.float64)
    for i, s in enumerate(seqs):
        for j, ch in enumerate(s[:maxlen]):
            if ch in AA_TO_INT:
                x[i, j * 20 + AA_TO_INT[ch]] = 1.0
    return x


def ridge_gram(gram, b, alpha):
    return np.linalg.solve(gram + alpha * np.eye(gram.shape[0]), b)


def select_alpha_gram(X, y, train_positions, salt):
    rank = np.asarray([hashlib.sha256(f"{salt}_sub:{p}".encode()).hexdigest() for p in train_positions])
    order = np.argsort(rank, kind="stable")
    cut = int(0.8 * len(order))
    Xs, ys = X[order[:cut]], y[order[:cut]]
    gram = Xs.T @ Xs
    b = Xs.T @ ys
    best_alpha, best_mse = None, float("inf")
    for alpha in E.ALPHAS:
        w = ridge_gram(gram, b, alpha)
        mse = float(np.mean((X[order[cut:]] @ w - y[order[cut:]]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    return best_alpha, best_mse


def r2(scores, labels):
    ss_res = float(((labels - scores) ** 2).sum())
    ss_tot = float(((labels - labels.mean()) ** 2).sum())
    return 1.0 - ss_res / ss_tot


def degeneracy(scores):
    s9 = np.round(scores, 9)
    vals, counts = np.unique(s9, return_counts=True)
    n = len(scores)
    max_frac = float(counts.max() / n)
    return {"n": int(n), "n_unique9": int(len(vals)), "unique_ratio9": float(len(vals) / n),
            "max_tie_group9": int(counts.max()), "max_tie_frac9": max_frac,
            "degenerate": bool(max_frac >= THRESHOLD)}


def input_paths(proto):
    paths = [HERE / "esm_common.py", PROTOCOL_PATH]
    for name in SURFACES:
        cfg = proto["surfaces"][name]
        paths += [TEAMS / cfg["derived_rel"], TEAMS / cfg["esm8_embeddings_rel"],
                  TEAMS / cfg["esm8_summary_rel"]]
    from huggingface_hub import try_to_load_from_cache
    for wname in proto["model_35m"]["weight_sha256"]:
        cached = try_to_load_from_cache(proto["model_35m"]["hf_id"], wname)
        assert cached, f"missing 35M weight {wname}"
        paths.append(Path(cached))
    return paths


def write_manifest(proto, out_name):
    manifest = {str(p): sha(p) for p in input_paths(proto)}
    E.dump_json(manifest, ROOT / f"results/{out_name}")
    return manifest


def assert_manifest_unchanged(proto, manifest):
    after = {str(p): sha(p) for p in input_paths(proto)}
    assert after == manifest, "read-only inputs changed during run"
    E.dump_json(after, ROOT / "results/input_manifest_after.json")


def cmd_extract():
    assert_protocol()
    assert_env()
    proto = protocol()
    ROOT.mkdir(parents=True, exist_ok=True)
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "protocol").mkdir(exist_ok=True)
    (ROOT / "protocol" / PROTOCOL_PATH.name).write_text(PROTOCOL_PATH.read_text())
    for wname, want in proto["model_35m"]["weight_sha256"].items():
        from huggingface_hub import try_to_load_from_cache
        cached = try_to_load_from_cache(proto["model_35m"]["hf_id"], wname)
        assert cached and sha(cached) == want, f"35M weight changed: {wname}"
    manifest = write_manifest(proto, "input_manifest.json")
    for name in SURFACES:
        cfg = proto["surfaces"][name]
        out_npz = ROOT / f"results/embeddings_35m_{name}.npz"
        if out_npz.exists():
            print(f"[{name}] 35M embeddings already extracted, skipping", flush=True)
            continue
        frame, ref, tr, dv, te = load_surface(name, proto)
        load_cached(name, cfg, frame, "esm8_embeddings_rel")
        print(f"[{name}] extracting 35M embeddings n={len(frame)} batch={proto['model_35m']['batch_size']}", flush=True)
        E.extract_embeddings(frame, ref, None, {"model": proto["model_35m"]}, out_npz)
    assert_manifest_unchanged(proto, manifest)
    print("EXTRACT DONE", flush=True)


def cmd_gates():
    assert_protocol()
    proto = protocol()
    manifest = json.loads((ROOT / "results/input_manifest.json").read_text())
    audit = {"analysis_id": proto["analysis_id"], "protocol_sha256": protocol_digest(),
             "stage": "degeneracy_aware_gate_before_test", "degeneracy_threshold": THRESHOLD,
             "primary_arm": "esm35", "fallback_arm": "onehot", "surfaces": {}}
    for name in SURFACES:
        cfg = proto["surfaces"][name]
        frame, ref, tr, dv, te = load_surface(name, proto)
        y = frame["score"].to_numpy(dtype=float)
        ids_all = frame["hgvs"].astype(str).tolist()
        pos_all = frame["pos"].tolist()
        seqs = frame["sequence"].tolist()
        train_pos_list = frame.loc[tr, "pos"].tolist()
        z35 = np.load(ROOT / f"results/embeddings_35m_{name}.npz", allow_pickle=False)
        assert np.array_equal(z35["pos"], frame["pos"].to_numpy())
        assert np.array_equal(z35["hgvs"], frame["hgvs"].to_numpy(dtype=str))
        z8 = load_cached(name, cfg, frame, "esm8_embeddings_rel")
        X = {"esm35": z35["X_esm"].astype(np.float64), "esm8": z8["X_esm"].astype(np.float64)}
        assert X["esm35"].shape[1] == 2 * proto["model_35m"]["embedding_dim"]
        assert X["esm8"].shape[1] == 2 * proto["model_8m_reference"]["embedding_dim"]
        if name == "gck_missense":
            X["onehot"] = onehot_xsafe(seqs, len(ref))
        else:
            X["onehot"] = E.onehot(seqs, len(ref))

        alpha, mse, w = {}, {}, {}
        for nm in ARMS:
            if name == "gck_missense" and nm == "onehot":
                alpha[nm], mse[nm] = select_alpha_gram(X[nm][tr], y[tr], train_pos_list, cfg["salt"])
                gram = X[nm][tr].T @ X[nm][tr]
                w[nm] = ridge_gram(gram, X[nm][tr].T @ y[tr], alpha[nm])
            else:
                alpha[nm], mse[nm] = E.select_alpha(X[nm][tr], y[tr], train_pos_list, cfg["salt"])
                w[nm] = E.ridge_fit(X[nm][tr], y[tr], alpha[nm])
        raw = {nm: X[nm] @ w[nm] for nm in ARMS}

        if name == "gck_missense":
            test_pos_set = sorted(set(frame.loc[te, "pos"].tolist()))
            ref_of = frame.groupby("pos")["ref"].first().to_dict()
            alt_w_max = 0.0
            ref_ws = []
            for p in test_pos_set:
                rp = ref_of[p]
                ref_ws.append(w["onehot"][(p - 1) * 20 + AA_TO_INT[rp]])
                for a in AA:
                    if a != rp:
                        alt_w_max = max(alt_w_max, abs(w["onehot"][(p - 1) * 20 + AA_TO_INT[a]]))
            ref_spread = float(np.asarray(ref_ws).max() - np.asarray(ref_ws).min())
            test_span = float(raw["onehot"][te].max() - raw["onehot"][te].min())
            assert alt_w_max == 0.0 and ref_spread < 1e-8 and test_span < 1e-7, "one-hot mechanism assertion failed"

        stab = {}
        s9 = {}
        for nm in ARMS:
            v = raw[nm].copy()
            stab[nm] = {}
            if name == "gck_missense":
                for half, mask in [("test", te), ("dev", dv)]:
                    span = float(v[mask].max() - v[mask].min())
                    snapped = span < 1e-7
                    if snapped:
                        v[mask] = v[mask].mean()
                    stab[nm][half] = {"span_raw": span, "snapped_to_constant": bool(snapped)}
            s9[nm] = E.tie_robust(v)

        dev_labels = y[dv]
        dev_ids = [ids_all[i] for i in np.flatnonzero(dv)]
        dev_perms = [E.order_for_seed(len(dev_labels), s) for s in SEEDS]
        dev_recall, dev_regret = {}, {}
        for nm in ARMS:
            dev_recall[nm] = E.tail_recall(dev_labels, s9[nm][dv], dev_ids)
            dev_regret[nm] = float(E.selected_regrets(dev_labels, s9[nm][dv], dev_ids, dev_perms)[0].mean())

        def gate(primary):
            deg_p = degeneracy(s9[primary][dv])
            deg_f = degeneracy(s9["onehot"][dv])
            dual = bool(dev_recall[primary] > dev_recall["onehot"] and dev_regret[primary] < dev_regret["onehot"])
            if deg_p["degenerate"] and deg_f["degenerate"]:
                trusts, rule = False, "both_degenerate_reject"
            elif deg_p["degenerate"]:
                trusts, rule = False, "primary_degenerate_trust_fallback"
            elif deg_f["degenerate"]:
                trusts, rule = True, "fallback_degenerate_trust_primary"
            else:
                trusts, rule = dual, "both_non_degenerate_frozen"
            return {"degeneracy_primary": deg_p, "degeneracy_fallback": deg_f,
                    "dual_condition_trusts": dual, "gate_trusts": bool(trusts), "rule_applied": rule}

        g35 = gate("esm35")
        g8 = gate("esm8")
        anchor = cfg["anchor_8m"]
        assert g8["gate_trusts"] == anchor["v31_gate_trusts_esm8"], f"{name}: 8M gate decision anchor mismatch"
        assert g8["rule_applied"] == anchor["v31_rule_esm8"], f"{name}: 8M gate rule anchor mismatch"
        assert abs(dev_recall["esm8"] - anchor["dev_tail_recall_esm"]) < 1e-9, f"{name}: 8M dev recall anchor mismatch"
        assert alpha["esm8"] == anchor["alpha_esm"], f"{name}: 8M alpha anchor mismatch"
        if "subval_mse_esm" in anchor:
            assert abs(mse["esm8"] - anchor["subval_mse_esm"]) < 1e-9, f"{name}: 8M subval anchor mismatch"

        train_r2 = {nm: r2(raw[nm][tr], y[tr]) for nm in ARMS}
        audit["surfaces"][name] = {
            "gate_esm35": g35, "gate_esm8_reference": g8,
            "dev_tail_recall": dev_recall, "dev_bon16_mean_regret": dev_regret,
            "alpha": alpha, "subval_mse": mse, "train_r2": train_r2,
            "stabilization": stab,
            "n_train": int(tr.sum()), "n_dev": int(dv.sum()), "n_test": int(te.sum())}
        np.savez(ROOT / f"results/scores_{name}.npz",
                 y=y, pos=np.asarray(pos_all), ids=np.asarray(ids_all),
                 train_mask=tr, dev_mask=dv, test_mask=te,
                 **{f"raw_{nm}": raw[nm] for nm in ARMS},
                 **{f"s9_{nm}": s9[nm] for nm in ARMS})
        print(f"[{name}] gate35={g35['gate_trusts']} ({g35['rule_applied']}) "
              f"gate8={g8['gate_trusts']} ({g8['rule_applied']}) "
              f"alpha35={alpha['esm35']} alpha8={alpha['esm8']} "
              f"recall35={dev_recall['esm35']:.4f} recall8={dev_recall['esm8']:.4f}", flush=True)
    (ROOT / "audit").mkdir(exist_ok=True)
    E.dump_json(audit, ROOT / "audit/gate_audit.json")
    assert_manifest_unchanged(proto, manifest)
    print("GATES DONE (audit written before any test evaluation)", flush=True)


def jitter_for(ids, scale):
    u = np.asarray([int(hashlib.sha256(("esmscale-perturb:" + str(i)).encode()).hexdigest()[:16], 16) / 2 ** 64 - 0.5
                    for i in ids], dtype=np.float64)
    return scale * u


def cmd_test(name):
    assert_protocol()
    assert_env()
    proto = protocol()
    cfg = proto["surfaces"][name]
    anchor = cfg["anchor_8m"]
    out_json = ROOT / f"results/{name}.json"
    assert not out_json.exists(), f"{name}: test already evaluated (one-shot discipline)"
    gate_audit = json.loads((ROOT / "audit/gate_audit.json").read_text())["surfaces"][name]
    g35 = gate_audit["gate_esm35"]
    trusts = g35["gate_trusts"]
    z = np.load(ROOT / f"results/scores_{name}.npz", allow_pickle=False)
    y, pos, ids = z["y"], z["pos"], z["ids"].tolist()
    tr, dv, te = z["train_mask"], z["dev_mask"], z["test_mask"]
    raw = {nm: z[f"raw_{nm}"] for nm in ARMS}
    s9 = {nm: z[f"s9_{nm}"] for nm in ARMS}

    test_labels = y[te]
    test_ids = [ids[i] for i in np.flatnonzero(te)]
    test_pos = [int(pos[i]) for i in np.flatnonzero(te)]
    test_perms = [E.order_for_seed(len(test_labels), s) for s in SEEDS]
    scores = {nm: s9[nm][te] for nm in ARMS}
    scores["random"] = None
    scores["rgs35"] = scores["esm35"] if trusts else scores["onehot"]
    regs, chosen = {}, {}
    for nm, sc in scores.items():
        regs[nm], chosen[nm] = E.selected_regrets(test_labels, sc, test_ids, test_perms)
    random_mean = float(regs["random"].mean())

    plist = sorted(set(test_pos))
    prows = [np.asarray([i for i, p in enumerate(test_pos) if p == pl], dtype=int) for pl in plist]
    rng = np.random.default_rng(cfg["bootstrap_seed"])
    boot = {nm: np.empty(REPS) for nm in scores}
    for b in range(REPS):
        sampled = rng.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in sampled])
        bl = test_labels[idx]
        bids = [f"{test_ids[i]}#{r}" for r, i in enumerate(idx)]
        bperms = [E.order_for_seed(len(bl), s) for s in SEEDS]
        for nm, sc in scores.items():
            bsc = None if sc is None else sc[idx]
            boot[nm][b] = float(E.selected_regrets(bl, bsc, bids, bperms)[0].mean())
        if b % 500 == 0:
            print(f"[{name}] bootstrap {b}/{REPS}", flush=True)

    def arm_summary(nm):
        m = float(regs[nm].mean())
        return {"mean_regret": m, "relative_regret_reduction_pct": 100.0 * (random_mean - m) / random_mean,
                "regret_ci95": [float(v) for v in np.percentile(boot[nm], [2.5, 97.5])]}

    def contrast(a, b):
        point = float(regs[b].mean() - regs[a].mean())
        dist = boot[b] - boot[a]
        ci = [float(v) for v in np.percentile(dist, [2.5, 97.5])]
        p = float(E.sign_p(dist, REPS))
        return {"delta": point, "ci95": ci, "p": p,
                "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}

    c8 = contrast("random", "esm8")
    checks = {
        "esm8_mean_diff": abs(float(regs["esm8"].mean()) - anchor["esm_mean_regret"]),
        "random_mean_diff": abs(random_mean - anchor["random_regret_mean"]),
        "esm8_delta_diff": abs(c8["delta"] - anchor["esm_delta"]),
        "esm8_ci_diff": max(abs(x - yv) for x, yv in zip(c8["ci95"], anchor["esm_ci95"])),
        "esm8_rel_diff": abs(arm_summary("esm8")["relative_regret_reduction_pct"] - anchor["esm_rel_pct"]),
        "esm8_p_diff": abs(c8["p"] - anchor["esm_p"]),
        "test_r2_diff": abs(r2(raw["esm8"][te], test_labels) - anchor["test_r2_esm"]),
        "test_spearman_diff": abs(E.spearman(raw["esm8"][te], test_labels) - anchor["test_spearman_esm"]),
    }
    assert max(checks[k] for k in checks if k != "esm8_p_diff") < 1e-9, f"{name}: 8M anchor mismatch {checks}"
    assert checks["esm8_p_diff"] == 0.0, f"{name}: 8M p anchor mismatch {checks}"

    diag = {}
    for nm in ARMS:
        diag[nm] = {"distinct_test_scores_raw": int(np.unique(raw[nm][te]).size),
                    "distinct_test_scores_round9": int(np.unique(s9[nm][te]).size),
                    "test_degeneracy": degeneracy(s9[nm][te]),
                    "test_r2_raw": r2(raw[nm][te], test_labels),
                    "test_spearman_raw": E.spearman(raw[nm][te], test_labels),
                    "train_r2_raw": gate_audit["train_r2"][nm],
                    "dev_tail_recall_tie_robust": gate_audit["dev_tail_recall"][nm],
                    "alpha": gate_audit["alpha"][nm], "subval_mse": gate_audit["subval_mse"][nm]}

    perturb = {}
    raw_test = {nm: raw[nm][te] for nm in ARMS}
    sel_raw = raw_test["esm35"] if trusts else raw_test["onehot"]
    uniq = np.unique(sel_raw)
    gaps = np.diff(uniq)
    min_gap = float(gaps[gaps > 0].min()) if np.any(gaps > 0) else 0.0
    for scale in [1e-10, 1e-12]:
        jt = jitter_for(test_ids, scale)
        row = {"min_nonzero_raw_gap_selected_arm": min_gap}
        for nm in ["esm35", "esm8", "rgs35"]:
            base = raw_test["esm35"] if nm == "rgs35" and trusts else (
                raw_test["onehot"] if nm == "rgs35" else raw_test[nm])
            sc_j = base + jt
            reg_j = float(E.selected_regrets(test_labels, sc_j, test_ids, test_perms)[0].mean())
            row[nm] = {"mean_regret": reg_j,
                       "relative_regret_reduction_pct": 100.0 * (random_mean - reg_j) / random_mean}
        row["selection_invariant"] = bool(min_gap > 2 * scale)
        perturb[str(scale)] = row

    z35 = np.load(ROOT / f"results/embeddings_35m_{name}.npz", allow_pickle=False)
    wt_logprob = z35["wt_masked_logprob"]
    pindex = {p: k for k, p in enumerate(plist)}
    pos_reg35 = np.zeros(len(plist))
    pos_rand = np.zeros(len(plist))
    for k in range(len(SEEDS)):
        pos_reg35[pindex[test_pos[chosen["esm35"][k]]]] += regs["esm35"][k]
        pos_rand[pindex[test_pos[int(test_perms[k][0])]]] += regs["random"][k]
    reduction = (pos_rand - pos_reg35) / len(SEEDS)
    coverage = np.asarray([wt_logprob[p - 1] for p in plist], dtype=float)
    rho = E.spearman(reduction, coverage)
    prng = np.random.default_rng(cfg["coverage_perm_seed"])
    nperm = 10000
    perm_rhos = np.empty(nperm)
    for t in range(nperm):
        perm_rhos[t] = E.spearman(reduction, prng.permutation(coverage))
    perm_p = float((np.abs(perm_rhos) >= abs(rho)).sum() + 1) / (nperm + 1)
    predictability = {"proxy": "ESM2 t12_35M WT masked-marginal log-probability per position",
                      "outcome": "per-test-position mean regret reduction (random - esm35, tie-robust, 200 seeds)",
                      "n_positions": len(plist), "spearman_rho": rho,
                      "permutation_p_two_sided": perm_p, "n_permutations": nperm,
                      "preregistered_direction": "positive", "direction_confirmed": bool(rho > 0 and perm_p < 0.05),
                      "per_position": [{"pos": int(p), "wt_masked_logprob_35m": float(coverage[k]),
                                        "regret_reduction": float(reduction[k])} for k, p in enumerate(plist)]}

    c35 = contrast("random", "rgs35")
    paired = contrast("esm8", "esm35")
    rel35 = arm_summary("rgs35")["relative_regret_reduction_pct"]
    guard_ok = bool(perturb["1e-12"]["rgs35"]["relative_regret_reduction_pct"] > 0)
    result = {
        "surface": name, "analysis_id": proto["analysis_id"], "protocol_sha256": protocol_digest(),
        "prior_test_exposure": proto["prior_test_exposure_disclosure"],
        "caliber": "tie-robust primary: round9 (+GCK per-half stabilization); BoN-16; ties by (hgvs, row index)",
        "n_train": int(tr.sum()), "n_dev": int(dv.sum()), "n_test": int(te.sum()),
        "test_positions": len(plist),
        "gate_esm35": g35, "gate_esm8_reference": gate_audit["gate_esm8_reference"],
        "arms": {nm: arm_summary(nm) for nm in scores},
        "contrasts": {"esm35_minus_random": contrast("random", "esm35"),
                      "esm8_minus_random": c8,
                      "rgs35_minus_random": c35,
                      "onehot_minus_random": contrast("random", "onehot"),
                      "esm35_minus_esm8": paired,
                      "rgs35_minus_esm8": contrast("esm8", "rgs35")},
        "anchor_8m_checks": checks,
        "diagnostics": diag,
        "perturbation_guard_raw_caliber": perturb,
        "predictability_q4": {k: v for k, v in predictability.items() if k != "per_position"},
        "significant_benefit_35m": bool(c35["ci95"][1] < 0 and c35["p"] < 0.05),
        "benefit_ge_8m": bool(rel35 >= anchor["esm_rel_pct"]),
        "perturbation_guard_ok": guard_ok,
        "surface_success": bool(rel35 >= anchor["esm_rel_pct"] and c35["ci95"][1] < 0 and c35["p"] < 0.05 and guard_ok),
        "bootstrap_replicates": REPS, "bootstrap_seed": cfg["bootstrap_seed"],
        "algorithm_seeds": len(SEEDS), "test_evaluations": 1,
        "compute": "35M embeddings real CUDA fp32 batch 8; ridge CPU numpy float64; 8M from frozen cached embeddings",
    }
    bd = ROOT / "results/boot"
    bd.mkdir(exist_ok=True)
    np.savez(bd / f"{name}.npz",
             **{f"boot_{nm}": boot[nm] for nm in scores},
             **{f"reg_{nm}": regs[nm] for nm in scores},
             test_labels=test_labels, test_pos=np.asarray(test_pos))
    np.savez(ROOT / f"results/test_scores_{name}.npz",
             test_labels=test_labels, test_ids=np.asarray(test_ids), test_pos=np.asarray(test_pos),
             **{f"s_{nm}_raw": raw[nm][te] for nm in ARMS},
             **{f"s_{nm}_r9": s9[nm][te] for nm in ARMS},
             dev_labels=y[dv], dev_ids=np.asarray([ids[i] for i in np.flatnonzero(dv)]),
             **{f"s_{nm}_dev_raw": raw[nm][dv] for nm in ARMS},
             **{f"s_{nm}_dev_r9": s9[nm][dv] for nm in ARMS})
    E.dump_json(predictability, ROOT / f"results/predictability_{name}.json")
    E.dump_json(result, out_json)
    print(json.dumps({name: {"gate35": trusts, "rel35": rel35, "rel8_anchor": anchor["esm_rel_pct"],
                             "rgs35_minus_random": c35, "esm35_minus_esm8": paired,
                             "surface_success": result["surface_success"]}}, indent=1), flush=True)
    return result


def cmd_summarize():
    assert_protocol()
    proto = protocol()
    rows = []
    for name in SURFACES:
        cfg = proto["surfaces"][name]
        anchor = cfg["anchor_8m"]
        r = json.loads((ROOT / f"results/{name}.json").read_text())
        d35, d8 = r["diagnostics"]["esm35"], r["diagnostics"]["esm8"]
        c35 = r["contrasts"]["rgs35_minus_random"]
        paired = r["contrasts"]["esm35_minus_esm8"]
        rows.append({
            "surface": name,
            "test_r2_8m": d8["test_r2_raw"], "test_r2_35m": d35["test_r2_raw"],
            "test_spearman_8m": d8["test_spearman_raw"], "test_spearman_35m": d35["test_spearman_raw"],
            "train_r2_8m": d8["train_r2_raw"], "train_r2_35m": d35["train_r2_raw"],
            "alpha_8m": d8["alpha"], "alpha_35m": d35["alpha"],
            "dev_recall_8m": d8["dev_tail_recall_tie_robust"], "dev_recall_35m": d35["dev_tail_recall_tie_robust"],
            "rel_pct_8m": anchor["esm_rel_pct"], "rel_pct_35m": r["arms"]["rgs35"]["relative_regret_reduction_pct"],
            "delta_35m": c35["delta"], "ci95_35m": c35["ci95"], "p_35m": c35["p"],
            "significant_35m": r["significant_benefit_35m"],
            "gate_35m_trusts": r["gate_esm35"]["gate_trusts"], "gate_35m_rule": r["gate_esm35"]["rule_applied"],
            "deg_dev_35m": r["gate_esm35"]["degeneracy_primary"]["degenerate"],
            "deg_test_35m": d35["test_degeneracy"]["degenerate"],
            "distinct_round9_35m": d35["distinct_test_scores_round9"], "n_test": r["n_test"],
            "paired_delta_35m_minus_8m": paired["delta"], "paired_ci95": paired["ci95"], "paired_p": paired["p"],
            "benefit_ge_8m": r["benefit_ge_8m"], "perturb_guard_ok": r["perturbation_guard_ok"],
            "surface_success": r["surface_success"],
            "rel_pct_35m_perturb_1e-12": r["perturbation_guard_raw_caliber"]["1e-12"]["rgs35"]["relative_regret_reduction_pct"],
        })
    pd.DataFrame(rows).to_csv(ROOT / "results/summary_table.tsv", sep="\t", index=False)
    n_success = sum(r["surface_success"] for r in rows)
    p1 = sum(r["test_r2_35m"] >= r["test_r2_8m"] for r in rows) >= 2
    p2 = sum(r["dev_recall_35m"] >= r["dev_recall_8m"] for r in rows) >= 2
    p3 = sum(r["paired_delta_35m_minus_8m"] <= 0 for r in rows) >= 2
    p4 = all(r["distinct_round9_35m"] == r["n_test"] for r in rows)
    sig_preserved = sum(r["significant_35m"] for r in rows)
    declines = [r["surface"] for r in rows if r["rel_pct_35m"] < r["rel_pct_8m"]]
    summary = {
        "analysis_id": proto["analysis_id"], "protocol_sha256": protocol_digest(),
        "freeze_history": proto["freeze_history"],
        "prior_test_exposure": proto["prior_test_exposure_disclosure"],
        "rows": rows, "n_surfaces": len(rows),
        "S1_main_success_count": n_success, "S1_target": 2, "S1_met": bool(n_success >= 2),
        "predictions": {"P1_test_r2_ge_on_2plus": bool(p1), "P2_dev_recall_ge_on_2plus": bool(p2),
                        "P3_paired_delta_le0_on_2plus": bool(p3), "P4_nondegenerate_all": bool(p4)},
        "significance_preserved_count": sig_preserved,
        "significance_preserved_all": bool(sig_preserved == len(rows)),
        "decline_surfaces": declines,
        "all_success_rules_met": bool(n_success >= 2),
        "all_predictions_met": bool(p1 and p2 and p3 and p4),
        "negative_results_retained": True,
        "honest_positioning": "non-blind scale ablation on seen splits; 8M anchors reproduced from frozen cached embeddings; paired bootstrap shared across arms",
    }
    E.dump_json(summary, ROOT / "results/summary.json")
    manifest = json.loads((ROOT / "results/input_manifest.json").read_text())
    assert_manifest_unchanged(proto, manifest)
    print(pd.DataFrame(rows).to_string(index=False))
    print(json.dumps({k: summary[k] for k in ("S1_main_success_count", "S1_met", "predictions",
                                              "significance_preserved_count", "decline_surfaces",
                                              "all_success_rules_met", "all_predictions_met")}, indent=1))
    print("SUMMARIZE DONE", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("command", choices=["extract", "gates", "test", "summarize", "all"])
    parser.add_argument("--name", choices=SURFACES)
    args = parser.parse_args()
    if args.command == "extract":
        cmd_extract()
    elif args.command == "gates":
        cmd_gates()
    elif args.command == "test":
        if not args.name:
            raise SystemExit("--name required")
        cmd_test(args.name)
    elif args.command == "summarize":
        cmd_summarize()
    elif args.command == "all":
        cmd_extract()
        cmd_gates()
        for name in SURFACES:
            cmd_test(name)
        cmd_summarize()


if __name__ == "__main__":
    main()