#!/usr/bin/env python3
"""Cluster-level BCa sensitivity for eTIS and GB1 paired functional regrets."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import gammaln
from scipy.stats import bootstrap

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "deliverables/reports/docs/bca_cluster_sensitivity_20261206"
BOOTSTRAP = 5000
SEED = 20261206


def best_rank_weights(n, budget=16):
    ranks = np.arange(1, n - budget + 2)
    log_den = gammaln(n + 1) - gammaln(budget + 1) - gammaln(n - budget + 1)
    log_num = gammaln(n - ranks + 1) - gammaln(budget) - gammaln(n - ranks - budget + 2)
    w = np.zeros(n)
    w[:len(ranks)] = np.exp(log_num - log_den)
    w /= w.sum()
    return w


def utility(y, scores):
    scores = np.round(scores, 9)
    order = np.argsort(-scores, kind="stable")
    ss = scores[order]
    first = np.r_[0, np.flatnonzero(ss[1:] != ss[:-1]) + 1]
    widths = np.diff(np.r_[first, len(y)])
    group_y = np.add.reduceat(y[order], first) / widths
    mass = np.add.reduceat(best_rank_weights(len(y)), first)
    return float(np.sum(mass * group_y))


def load_etis():
    with np.load(ROOT / ".pool_staging/etis_staging/round3/scores_all.npz", allow_pickle=True) as z:
        mask = z["split"] == "test"
        frame = pd.DataFrame({
            "cluster": z["cluster"][mask].astype(str),
            "label": z["label"][mask].astype(float),
            "ridge": z["s_ridge_raw"][mask].astype(float),
            "cnn": z["s_cnn_raw"][mask].astype(float),
        })
    with np.load(ROOT / ".pool_staging/etis_staging/round3/etis_boot.npz") as z:
        original = {
            "ridge_minus_random": float(z["reg_ridge"].mean() - z["reg_random"].mean()),
            "cnn_minus_random": float(z["reg_cnn"].mean() - z["reg_random"].mean()),
            "ridge_minus_cnn": float(z["reg_ridge"].mean() - z["reg_cnn"].mean()),
        }
    return frame, original, ["ridge", "cnn"]


def load_gb1():
    with np.load(ROOT / ".pool_staging/rgs_v3_staging/results/frames/scenario_gb1.npz", allow_pickle=True) as z:
        frame = pd.DataFrame({
            "cluster": z["test_cluster"].astype(str),
            "label": z["test_label"].astype(float),
            "fallback": z["test_fallback"].astype(float),
            "proxy": z["test_primary"].astype(float),
        })
    with np.load(ROOT / ".pool_staging/rgs_v3_staging/results/boot/scenario_gb1.npz") as z:
        original = {
            "fallback_minus_proxy": float(z["reg_fallback"].mean() - z["reg_proxy"].mean()),
            "fallback_minus_random": float(z["reg_fallback"].mean() - z["reg_random"].mean()),
            "proxy_minus_random": float(z["reg_proxy"].mean() - z["reg_random"].mean()),
        }
    return frame, original, ["fallback", "proxy"]


def analyze(name, frame, original, arms):
    clusters = np.array(sorted(frame.cluster.unique()))
    groups = {c: np.flatnonzero(frame.cluster.to_numpy() == c) for c in clusters}
    labels = frame.label.to_numpy()
    scores = {a: frame[a].to_numpy() for a in arms}

    def regrets(idx):
        rows = np.concatenate([groups[c] for c in idx])
        y = labels[rows]
        oracle = float(y.max())
        out = {"random": oracle - float(y.mean())}
        for a in arms:
            out[a] = oracle - utility(y, scores[a][rows])
        return out

    full = regrets(clusters)
    contrasts = []
    for key in original:
        a, b = key.split("_minus_")
        exact_delta = full[a] - full[b]

        def stat(idx, _ignored, a=a, b=b):
            r = regrets(idx)
            return r[a] - r[b]

        common = dict(paired=True, vectorized=False, batch=500, random_state=SEED)
        pct = bootstrap((clusters, clusters), stat, n_resamples=BOOTSTRAP, method="percentile", **common)
        bca = bootstrap((clusters, clusters), stat, n_resamples=BOOTSTRAP, method="BCa", **common)
        contrasts.append({
            "contrast": key,
            "original_seeded_delta": original[key],
            "exact_expectation_delta": float(exact_delta),
            "percentile_ci95": [float(x) for x in pct.confidence_interval],
            "bca_ci95": [float(x) for x in bca.confidence_interval],
            "percentile_contains_point": bool(pct.confidence_interval.low <= exact_delta <= pct.confidence_interval.high),
            "bca_contains_point": bool(bca.confidence_interval.low <= exact_delta <= bca.confidence_interval.high),
        })
    return {"surface": name, "n_rows": len(frame), "n_clusters": len(clusters),
            "arms": arms, "contrasts": contrasts}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    results = []
    for name, loader in (("etis", load_etis), ("gb1", load_gb1)):
        frame, original, arms = loader()
        result = analyze(name, frame, original, arms)
        results.append(result)
        print(name, json.dumps(result, indent=1), flush=True)
    summary = {"bootstrap": BOOTSTRAP, "seed": SEED, "results": results}
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")


if __name__ == "__main__":
    main()
