#!/usr/bin/env python3
"""CTC-Gate v2: per-arm alpha/2 recalibration + cap fix (frozen protocol rerun).

Fixes two proven defects of CTC-Gate v1 (CTC_THEOREM_APPENDIX_20261130.md):
  Q3 gate selection bias: each arm calibrated at alpha/2 = 0.05 so that ANY
     dev-measurable arm selection certifies the selected arm at 1-alpha = 0.9
     (Theorem 7.1, union bound; v1's per-arm alpha=0.1 only certifies 0.8).
  Q4 cap defect: q = ceil((m+1)(1-alpha/2)) > m returns t = +inf (encoded as
     None/null), never the invalid min(q,m) truncation; an infinite-t arm is
     automatically untrusted.

Splits, features, fallback ridge and frozen proxy scores are reproduced
verbatim from the v1 pipeline (read-only). Equivalence gates: recomputed
alpha=0.1 t values and trust flags must equal the frozen v1 summary exactly,
and recomputed effects must match within 1e-6, BEFORE any v2 summary is
written. Also reports actual m = min(k, n) (v1 reporting defect fix).
"""
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_ctc_gate_v2"
V1 = TEAMS / "paper1_ctc_gate_v1"
PROTOCOL_PATH = Path(__file__).resolve().parent / "ctc_gate_v2_frozen_protocol.json"
PROTOCOL_SHA256 = "5f3e8ae9a7c6e5caa6fc6a2a0bc88bc98c1518c8368cd0820a61c978e92ddc4f"
SEEDS = list(range(20261129, 20261329))
ALPHA_TOTAL = 0.1
ALPHA_PER_ARM = 0.05


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def conformal_cover_quantile_v2(labels, scores, alpha=ALPHA_PER_ARM):
    """Returns (t_or_None, k_requested, m_actual, q); None encodes t=+inf."""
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
    """None = +inf. Both infinite -> reject (preregistered conservative default)."""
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


def main():
    digest = sha256(PROTOCOL_PATH)
    if digest != PROTOCOL_SHA256:
        raise RuntimeError(f"protocol hash mismatch: {digest}")
    protocol = json.loads(PROTOCOL_PATH.read_text())
    assert protocol["alpha_total"] == ALPHA_TOTAL
    assert protocol["alpha_per_arm"] == ALPHA_PER_ARM
    for rel, expected in protocol["frozen_inputs_sha256"].items():
        actual = sha256(TEAMS / rel)
        if actual != expected:
            raise RuntimeError(f"frozen input hash mismatch: {rel} {actual}")
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")

    sys.path.insert(0, str(TEAMS / "paper1_rgs_multisurface_v1/protocol"))
    import run_rgs_multisurface as R
    import run_ctc_gate as V1code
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

    v1_sum = json.loads((V1 / "results/summary.json").read_text())
    v1_rows = {r["surface"]: r for r in v1_sum["rows"]}
    rgs_sum = json.loads((TEAMS / "paper1_rgs_multisurface_v1/results/summary.json").read_text())["surfaces"]

    rows = []
    failures = []
    max_effect_dev = 0.0
    for i, (name, frame) in enumerate(surfaces.items()):
        seed_split = 20261250 + i
        clusters = sorted(frame["cluster"].unique(),
                          key=lambda c: hashlib.sha256(f"{seed_split}:{c}".encode()).hexdigest())
        n = len(clusters); n_train = int(round(n * 0.5)); n_dev = int(round(n * 0.25))
        train_c = set(clusters[:n_train]); dev_c = set(clusters[n_train:n_train + n_dev])
        train_mask = frame["cluster"].isin(train_c).to_numpy()
        dev_mask = frame["cluster"].isin(dev_c).to_numpy()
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
            for r_i, s in enumerate(frame["sequence"]):
                for j, ch in enumerate(s):
                    if ch in alphabet:
                        feats[r_i, j * len(alphabet) + alphabet[ch]] = 1.0
        best_alpha, best_mse = None, float("inf")
        for alpha in R.ALPHAS:
            w = R.ridge_fit(feats[train_mask], labels[train_mask], alpha)
            mse = float(np.mean((feats[dev_mask] @ w - labels[dev_mask]) ** 2))
            if mse < best_mse:
                best_mse, best_alpha = mse, alpha
        w = R.ridge_fit(feats[train_mask], labels[train_mask], best_alpha)
        ridge = feats @ w

        dev_labels = labels[dev_mask]
        t_p_v1, k_v1 = V1code.conformal_cover_quantile(dev_labels, proxy[dev_mask])
        t_f_v1, _ = V1code.conformal_cover_quantile(dev_labels, ridge[dev_mask])
        trust_v1 = bool(t_p_v1 <= t_f_v1)
        t_p, k_req, m_dev, q_v2 = conformal_cover_quantile_v2(dev_labels, proxy[dev_mask])
        t_f, _, m_dev_f, q_v2_f = conformal_cover_quantile_v2(dev_labels, ridge[dev_mask])
        assert m_dev == m_dev_f and q_v2 == q_v2_f
        trusts = gate_trusts(t_p, t_f)

        test_labels = labels[test_mask]
        test_ids = [ids[j] for j in np.flatnonzero(test_mask)]
        perms = [np.random.default_rng(s).permutation(len(test_labels)) for s in SEEDS]
        ctc_scores = proxy[test_mask] if trusts else ridge[test_mask]
        ctc_eff = effect(test_labels, ctc_scores, test_ids, perms)
        blind_eff = effect(test_labels, proxy[test_mask], test_ids, perms)
        ridge_eff = effect(test_labels, ridge[test_mask], test_ids, perms)
        v1 = v1_rows[name]
        t_match = (t_p_v1 == v1["t_primary"] and t_f_v1 == v1["t_fallback"])
        trust_match = (trust_v1 == v1["ctc_trusts"])
        ctc_v1_eff = blind_eff if trust_v1 else ridge_eff
        devs = [abs(blind_eff - v1["blind_minus_random"]),
                abs(ridge_eff - v1["ridge_minus_random"]),
                abs(ctc_v1_eff - v1["ctc_minus_random"])]
        dev_max = max(devs)
        max_effect_dev = max(max_effect_dev, dev_max)
        if not t_match:
            failures.append(f"{name}: v1 t mismatch recomputed=({t_p_v1},{t_f_v1}) frozen=({v1['t_primary']},{v1['t_fallback']})")
        if not trust_match:
            failures.append(f"{name}: v1 trust mismatch")
        if dev_max > protocol["equivalence_gates"]["v1_effects_tolerance"]:
            failures.append(f"{name}: v1 effect deviation {dev_max} > 1e-6")
        better = "blind" if blind_eff <= ridge_eff else "ridge"
        selected = "blind" if trusts else "ridge"
        sel_t = t_p if trusts else t_f
        rgs_regret = rgs_sum[name]["arms"]["rgs"]["mean_regret"]
        rows.append({
            "surface": name, "n_dev": int(dev_mask.sum()), "n_test": int(test_mask.sum()),
            "k_dev_requested": k_req, "m_dev": m_dev, "q_v2": q_v2,
            "t_primary": t_p, "t_fallback": t_f,
            "primary_finite": t_p is not None, "fallback_finite": t_f is not None,
            "ctc_trusts": trusts,
            "t_primary_v1_recomputed": t_p_v1, "t_fallback_v1_recomputed": t_f_v1,
            "v1_t_match": t_match, "trust_v1_recomputed": trust_v1, "v1_trust_match": trust_match,
            "decision_changed_vs_v1": bool(trusts != v1["ctc_trusts"]),
            "ctc_minus_random": ctc_eff, "blind_minus_random": blind_eff, "ridge_minus_random": ridge_eff,
            "max_effect_deviation_vs_v1": dev_max,
            "better_arm": better, "selected_better_arm": bool(selected == better),
            "selected_t_over_n_test": (sel_t / int(test_mask.sum())) if sel_t is not None else None,
            "ridge_alpha": best_alpha,
            "ctc_equals_rgs": bool(abs(ctc_eff - (rgs_regret - rgs_sum[name]["arms"]["random"]["mean_regret"])) < 1e-6),
        })
        np.savez(ROOT / "results/artifacts" / f"{name}.npz",
                 dev_labels=dev_labels, dev_proxy=proxy[dev_mask], dev_ridge=ridge[dev_mask],
                 test_labels=test_labels, test_proxy=proxy[test_mask], test_ridge=ridge[test_mask],
                 test_ids=np.asarray(test_ids, dtype=object))
        print(json.dumps(rows[-1]), flush=True)

    if failures:
        (ROOT / "results" / "equivalence_failures.json").write_text(
            json.dumps({"failures": failures, "rows": rows}, indent=1) + "\n")
        raise RuntimeError("equivalence gates failed; v2 summary NOT written: " + "; ".join(failures))

    v1_better = sum((r["ctc_trusts"] and r["blind_minus_random"] <= r["ridge_minus_random"])
                    or (not r["ctc_trusts"] and r["ridge_minus_random"] <= r["blind_minus_random"])
                    for r in v1_sum["rows"])
    summary = {
        "analysis_id": "paper1_ctc_gate_v2",
        "alpha_total": ALPHA_TOTAL, "alpha_per_arm": ALPHA_PER_ARM,
        "protocol_sha256": digest, "script_sha256": sha256(Path(__file__)),
        "null_encodes": "t=null means t=+inf (cap regime, arm untrusted)",
        "rows": rows,
        "ctc_trusts_count": sum(r["ctc_trusts"] for r in rows),
        "selected_better_arm_count": sum(r["selected_better_arm"] for r in rows),
        "v1_selected_better_arm_count": int(v1_better),
        "decision_changes": [r["surface"] for r in rows if r["decision_changed_vs_v1"]],
        "equivalence": {"all_pass": True, "max_effect_deviation_vs_v1": max_effect_dev},
        "certificate_semantics": protocol["certificate_semantics"],
        "theorem": "per-arm alpha/2 calibration + union bound: any dev-measurable arm selection has marginal selected-arm coverage >= 1-alpha=0.9 and E[L_opp] <= alpha*Delta_max=0.1*Delta_max (top-t prefix, indicator semantics, under exchangeability); preregistered single arm at alpha/2 certifies 0.95",
    }
    (ROOT / "results/summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps({"ctc_trusts_count": summary["ctc_trusts_count"],
                      "selected_better_arm_count": summary["selected_better_arm_count"],
                      "decision_changes": summary["decision_changes"],
                      "max_effect_deviation_vs_v1": max_effect_dev, "n": len(rows)}, indent=1))


if __name__ == "__main__":
    sys.exit(main())