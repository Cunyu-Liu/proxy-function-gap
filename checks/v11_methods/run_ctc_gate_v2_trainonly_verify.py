#!/usr/bin/env python3
"""CTC-Gate v2 train-only fallback-alpha rerun (frozen protocol)."""
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_ctc_gate_v2_trainonly_verify"
V2 = TEAMS / "paper1_ctc_gate_v2"
PROTOCOL_PATH = Path(__file__).resolve().parent / "ctc_gate_v2_trainonly_frozen_protocol.json"
PROTOCOL_SHA256 = "579c9d452932beafe51324ff5b44b50a0670ab798ecb1dfae7c48019c47fbba9"
SEEDS = list(range(20261129, 20261329))
ALPHA_TOTAL = 0.1
ALPHA_PER_ARM = 0.05


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def conformal_cover_quantile_v2(labels, scores, alpha=ALPHA_PER_ARM):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    true_top = np.argsort(-labels, kind="stable")[:k]
    ranks = np.empty(n, dtype=int)
    ranks[np.argsort(-scores, kind="stable")] = np.arange(1, n + 1)
    elite_ranks = np.sort(ranks[true_top])
    m = len(elite_ranks)
    q = int(np.ceil((m + 1) * (1 - alpha)))
    if q > m:
        return None, k, m, q
    return int(elite_ranks[q - 1]), k, m, q


def gate_trusts(t_primary, t_fallback):
    if t_primary is None:
        return False
    if t_fallback is None:
        return True
    return bool(t_primary <= t_fallback)


def effect(labels, scores, ids, perms):
    key = np.lexsort((np.arange(len(ids)), ids, -labels))
    oracle = labels[key[0]]
    out = np.empty(len(perms))
    for k, perm in enumerate(perms):
        rr = oracle - labels[int(perm[0])]
        if scores is None:
            out[k] = 0.0
            continue
        prefix = perm[:16]
        best = scores[prefix].max()
        tied = [int(i) for i in prefix if scores[i] == best]
        chosen = min(tied, key=lambda i: (ids[i], i)) if len(tied) > 1 else tied[0]
        out[k] = (oracle - labels[chosen]) - rr
    return float(out.mean())


def select_alpha_dev(R, feats, labels, train_mask, dev_mask):
    best_alpha, best_mse = None, float("inf")
    for alpha in R.ALPHAS:
        w = R.ridge_fit(feats[train_mask], labels[train_mask], alpha)
        mse = float(np.mean((feats[dev_mask] @ w - labels[dev_mask]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    return best_alpha, best_mse


def select_alpha_train(R, feats, labels, train_mask, clusters, surface):
    train_clusters = sorted(np.unique(clusters[train_mask]),
                            key=lambda c: hashlib.sha256(f"20261206ctc:{surface}:{c}".encode()).hexdigest())
    n_fit = int(round(0.8 * len(train_clusters)))
    fit_c = set(train_clusters[:n_fit])
    fit_mask = train_mask & np.isin(clusters, list(fit_c))
    select_mask = train_mask & ~np.isin(clusters, list(fit_c))
    assert fit_mask.sum() > 0 and select_mask.sum() > 0
    best_alpha, best_mse = None, float("inf")
    for alpha in R.ALPHAS:
        w = R.ridge_fit(feats[fit_mask], labels[fit_mask], alpha)
        mse = float(np.mean((feats[select_mask] @ w - labels[select_mask]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    return best_alpha, best_mse, len(train_clusters), n_fit


def main():
    digest = sha256(PROTOCOL_PATH)
    if digest != PROTOCOL_SHA256:
        raise RuntimeError(f"protocol hash mismatch: {digest}")
    protocol = json.loads(PROTOCOL_PATH.read_text())
    assert protocol["alpha_total"] == ALPHA_TOTAL and protocol["alpha_per_arm"] == ALPHA_PER_ARM
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")

    sys.path.insert(0, str(TEAMS / "paper1_rgs_multisurface_v1/protocol"))
    import run_rgs_multisurface as R
    import torch
    if not torch.cuda.is_available():
        raise RuntimeError("real CUDA required; CPU fallback forbidden")
    ROOT.mkdir(parents=True, exist_ok=True)
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "results/artifacts").mkdir(exist_ok=True)
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    device = torch.device("cuda:0")

    surfaces = {}
    for ctx in ["defined_tcell_r1", "defined_tcell_r2", "n50_hek293t_r1", "defined_hepg2_r1"]:
        surfaces[ctx] = R.load_mrna(ctx)
    surfaces["cao_pc3"] = R.load_cao()
    gse = R.load_gse(); gse["proxy"] = R.score_frozen(gse, "kmer", device); surfaces["gse349290"] = gse
    og = R.load_ogden(); og["proxy"] = R.score_frozen(og, "cnn", device); surfaces["ogden"] = og
    assert list(surfaces) == protocol["surfaces_order"]

    v2_sum = json.loads((V2 / "results/summary.json").read_text())
    v2_rows = {r["surface"]: r for r in v2_sum["rows"]}
    rows, failures = [], []
    max_primary_t_dev = 0.0
    max_blind_effect_dev = 0.0
    max_unchanged_alpha_dev = 0.0

    for i, (name, frame) in enumerate(surfaces.items()):
        seed_split = 20261250 + i
        clusters = frame["cluster"].astype(str).to_numpy()
        unique_clusters = sorted(np.unique(clusters),
                                 key=lambda c: hashlib.sha256(f"{seed_split}:{c}".encode()).hexdigest())
        n = len(unique_clusters); n_train = int(round(n * 0.5)); n_dev = int(round(n * 0.25))
        train_c = set(unique_clusters[:n_train]); dev_c = set(unique_clusters[n_train:n_train + n_dev])
        train_mask = np.isin(clusters, list(train_c)); dev_mask = np.isin(clusters, list(dev_c))
        test_mask = ~(train_mask | dev_mask)
        labels = frame["label"].to_numpy(dtype=float)
        ids = frame["id"].astype(str).tolist()
        proxy = frame["proxy"].to_numpy(dtype=float)

        if name in ("cao_pc3", "gse349290"):
            feats = np.stack([R.kmer_features(s) for s in frame["sequence"].astype(str)])
        else:
            maxlen = max(len(s) for s in frame["sequence"])
            alphabet = R.BASES if name.startswith(("defined", "n50")) else {a: j for j, a in enumerate("ACDEFGHIKLMNPQRSTVWY")}
            feats = np.zeros((len(frame), len(alphabet) * maxlen), dtype=np.float32)
            for r_i, s in enumerate(frame["sequence"].astype(str)):
                for j, ch in enumerate(s):
                    if ch in alphabet:
                        feats[r_i, j * len(alphabet) + alphabet[ch]] = 1.0

        alpha_legacy, mse_legacy = select_alpha_dev(R, feats, labels, train_mask, dev_mask)
        alpha_train, mse_train, n_train_clusters, n_fit_clusters = select_alpha_train(
            R, feats, labels, train_mask, clusters, name)
        w_legacy = R.ridge_fit(feats[train_mask], labels[train_mask], alpha_legacy)
        w_train = R.ridge_fit(feats[train_mask], labels[train_mask], alpha_train)
        ridge_legacy = feats @ w_legacy
        ridge_train = feats @ w_train

        dev_labels = labels[dev_mask]
        t_p, k_req, m_dev, q_v2 = conformal_cover_quantile_v2(dev_labels, proxy[dev_mask])
        t_f_legacy, _, _, _ = conformal_cover_quantile_v2(dev_labels, ridge_legacy[dev_mask])
        t_f_train, _, _, _ = conformal_cover_quantile_v2(dev_labels, ridge_train[dev_mask])
        trust_legacy = gate_trusts(t_p, t_f_legacy)
        trust_train = gate_trusts(t_p, t_f_train)

        test_labels = labels[test_mask]
        test_ids = [ids[j] for j in np.flatnonzero(test_mask)]
        perms = [np.random.default_rng(s).permutation(len(test_labels)) for s in SEEDS]
        blind_eff = effect(test_labels, proxy[test_mask], test_ids, perms)
        ridge_legacy_eff = effect(test_labels, ridge_legacy[test_mask], test_ids, perms)
        ridge_train_eff = effect(test_labels, ridge_train[test_mask], test_ids, perms)
        ctc_legacy_eff = blind_eff if trust_legacy else ridge_legacy_eff
        ctc_train_eff = blind_eff if trust_train else ridge_train_eff

        old = v2_rows[name]
        primary_t_dev = 0.0 if t_p == old["t_primary"] else 1.0
        blind_eff_dev = abs(blind_eff - old["blind_minus_random"])
        unchanged_alpha_dev = 0.0
        if alpha_train == alpha_legacy:
            unchanged_alpha_dev = max(
                0.0 if t_f_train == old["t_fallback"] else 1.0,
                abs(ridge_train_eff - old["ridge_minus_random"]),
                abs(ctc_train_eff - old["ctc_minus_random"]),
            )
        max_primary_t_dev = max(max_primary_t_dev, primary_t_dev)
        max_blind_effect_dev = max(max_blind_effect_dev, blind_eff_dev)
        max_unchanged_alpha_dev = max(max_unchanged_alpha_dev, unchanged_alpha_dev)
        if primary_t_dev:
            failures.append(f"{name}: primary t changed")
        if blind_eff_dev > 1e-6:
            failures.append(f"{name}: blind effect deviation {blind_eff_dev}")
        if alpha_train == alpha_legacy and unchanged_alpha_dev > 1e-6:
            failures.append(f"{name}: unchanged-alpha fallback deviation {unchanged_alpha_dev}")

        rows.append({
            "surface": name, "n_dev": int(dev_mask.sum()), "n_test": int(test_mask.sum()),
            "n_train_clusters": n_train_clusters, "n_fit_clusters": n_fit_clusters,
            "ridge_alpha_legacy_dev": alpha_legacy, "legacy_dev_mse": mse_legacy,
            "ridge_alpha_trainonly": alpha_train, "train_internal_mse": mse_train,
            "alpha_changed": bool(alpha_train != alpha_legacy),
            "t_primary": t_p, "t_fallback_legacy": t_f_legacy, "t_fallback_trainonly": t_f_train,
            "ctc_trusts_legacy": trust_legacy, "ctc_trusts_trainonly": trust_train,
            "decision_changed": bool(trust_train != trust_legacy),
            "blind_minus_random": blind_eff,
            "ridge_legacy_minus_random": ridge_legacy_eff,
            "ridge_trainonly_minus_random": ridge_train_eff,
            "ctc_legacy_minus_random": ctc_legacy_eff,
            "ctc_trainonly_minus_random": ctc_train_eff,
            "primary_t_deviation": primary_t_dev,
            "blind_effect_deviation": blind_eff_dev,
            "unchanged_alpha_deviation": unchanged_alpha_dev,
        })
        np.savez(ROOT / "results/artifacts" / f"{name}.npz",
                 dev_labels=dev_labels, dev_proxy=proxy[dev_mask],
                 dev_ridge_legacy=ridge_legacy[dev_mask], dev_ridge_trainonly=ridge_train[dev_mask],
                 test_labels=test_labels, test_proxy=proxy[test_mask],
                 test_ridge_legacy=ridge_legacy[test_mask], test_ridge_trainonly=ridge_train[test_mask],
                 test_ids=np.asarray(test_ids, dtype=object))
        print(json.dumps(rows[-1]), flush=True)

    if failures:
        (ROOT / "results/equivalence_failures.json").write_text(
            json.dumps({"failures": failures, "rows": rows}, indent=1) + "\n")
        raise RuntimeError("equivalence gates failed; summary NOT written: " + "; ".join(failures))

    summary = {
        "analysis_id": "paper1_ctc_gate_v2_trainonly_verify",
        "protocol_sha256": digest,
        "script_sha256": sha256(Path(__file__)),
        "legacy_summary_sha256": sha256(V2 / "results/summary.json"),
        "theorem_assumption_i_closed": True,
        "rows": rows,
        "alpha_changes": [r["surface"] for r in rows if r["alpha_changed"]],
        "decision_changes": [r["surface"] for r in rows if r["decision_changed"]],
        "legacy_trust_count": sum(r["ctc_trusts_legacy"] for r in rows),
        "trainonly_trust_count": sum(r["ctc_trusts_trainonly"] for r in rows),
        "equivalence": {
            "all_pass": True,
            "max_primary_t_deviation": max_primary_t_dev,
            "max_blind_effect_deviation": max_blind_effect_dev,
            "max_unchanged_alpha_deviation": max_unchanged_alpha_dev,
        },
    }
    (ROOT / "results/summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps({"alpha_changes": summary["alpha_changes"],
                      "decision_changes": summary["decision_changes"],
                      "legacy_trust_count": summary["legacy_trust_count"],
                      "trainonly_trust_count": summary["trainonly_trust_count"],
                      "equivalence": summary["equivalence"]}, indent=1))


if __name__ == "__main__":
    sys.exit(main())
