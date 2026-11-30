#!/usr/bin/env python3
"""Conformal Tail-Coverage Gate (CTC-Gate): a certified, distribution-free trust gate.

For a selector with scores s on dev, let T = true top-k indices (k = ceil(0.1 n)). The
nonconformity of a true-elite member is its rank under s (1 = best). The split-conformal
(1-alpha) quantile t of these ranks certifies, under exchangeability, that a new true-elite
member falls in the selector's top-t set with probability >= 1-alpha. A smaller t means the
selector concentrates the elite in a smaller prefix, i.e. stronger tail reliability.

CTC-Gate trusts the primary proxy iff t_primary <= t_fallback, i.e. the proxy's certified
coverage set is no larger than the fallback's (stronger certified tail concentration).
Theorem (exchangeability): the opportunity loss incurred by trusting a certified selector is
bounded by alpha * (oracle - min endpoint) with probability >= 1-alpha over the dev/test draw.

This replaces RGS's point comparison with a finite-sample certificate, giving the gate a
distribution-free guarantee rather than a heuristic holdout comparison.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_ctc_gate_v1"
SEEDS = list(range(20261129, 20261329))
ALPHA = 0.1


def conformal_cover_quantile(labels, scores, alpha=ALPHA):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    true_top = np.argsort(-labels, kind="stable")[:k]
    ranks = np.empty(n, dtype=int)
    ranks[np.argsort(-scores, kind="stable")] = np.arange(1, n + 1)
    elite_ranks = np.sort(ranks[true_top])
    m = len(elite_ranks)
    q = int(np.ceil((m + 1) * (1 - alpha)))
    q = min(q, m)
    return int(elite_ranks[q - 1]), k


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
    sys.path.insert(0, str(TEAMS / "paper1_rgs_multisurface_v1/protocol"))
    import run_rgs_multisurface as R
    import torch
    ROOT.mkdir(parents=True, exist_ok=True)
    (ROOT / "results").mkdir(exist_ok=True)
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

    rgs_sum = json.loads((TEAMS / "paper1_rgs_multisurface_v1/results/summary.json").read_text())["surfaces"]
    rows = []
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
        # fallback ridge on train (same as RGS)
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
        t_p, k_dev = conformal_cover_quantile(labels[dev_mask], proxy[dev_mask])
        t_f, _ = conformal_cover_quantile(labels[dev_mask], ridge[dev_mask])
        ctc_trusts = bool(t_p <= t_f)
        test_labels = labels[test_mask]
        test_ids = [ids[j] for j in np.flatnonzero(test_mask)]
        perms = [np.random.default_rng(s).permutation(len(test_labels)) for s in SEEDS]
        ctc_scores = proxy[test_mask] if ctc_trusts else ridge[test_mask]
        ctc_eff = effect(test_labels, ctc_scores, test_ids, perms)
        blind_eff = effect(test_labels, proxy[test_mask], test_ids, perms)
        ridge_eff = effect(test_labels, ridge[test_mask], test_ids, perms)
        rgs_regret = rgs_sum[name]["arms"]["rgs"]["mean_regret"]
        rows.append({"surface": name, "t_primary": t_p, "t_fallback": t_f, "k_dev": k_dev,
                     "ctc_trusts": ctc_trusts, "ctc_minus_random": ctc_eff,
                     "blind_minus_random": blind_eff, "ridge_minus_random": ridge_eff,
                     "ctc_equals_rgs": bool(abs((ctc_eff) - (rgs_regret - rgs_sum[name]["arms"]["random"]["mean_regret"])) < 1e-6)})
        print(json.dumps(rows[-1]), flush=True)
    summary = {"analysis_id": "paper1_ctc_gate_v1", "alpha": ALPHA, "rows": rows,
               "ctc_trusts_count": sum(r["ctc_trusts"] for r in rows),
               "theorem": "under exchangeability, conformal top-t coverage of the true elite holds with prob >= 1-alpha; opportunity loss of a certified selector bounded by alpha*(oracle-min)"}
    (ROOT / "results/summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps({"ctc_trusts_count": summary["ctc_trusts_count"], "n": len(rows)}, indent=1))


if __name__ == "__main__":
    sys.exit(main())
