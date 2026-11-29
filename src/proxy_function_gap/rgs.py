"""Reliability-Gated Selection (RGS) and the equal-budget functional-regret harness.

Reusable acceptance-standard toolkit released with the RGS methods paper:

* :func:`tail_recall` — unified top-decile tail reliability of a proxy against measured labels.
* :func:`bon_random_regrets` — equal-budget BoN-B vs RandomN realized regrets over algorithm seeds.
* :func:`cluster_bootstrap_ci` — percentile CI and two-sided sign p over biological clusters.
* :func:`rgs_gate` — the pre-registered held-out gate (tail-recall and regret conditions).

All functions are pure numpy/pandas (CPU); model inference is left to the caller so the
harness stays model-agnostic. Deterministic algorithm seeds are required for reproducibility.
"""
from __future__ import annotations

import numpy as np

__all__ = ["tail_recall", "bon_random_regrets", "cluster_bootstrap_ci", "rgs_gate", "oracle_index"]


def tail_recall(labels, scores, fraction: float = 0.1, min_k: int = 3) -> float:
    """Top-decile recall |top-k(scores) ∩ top-k(labels)| / k, k = max(min_k, ceil(fraction*n))."""
    labels = np.asarray(labels, dtype=float)
    scores = np.asarray(scores, dtype=float)
    n = len(labels)
    k = max(min_k, int(np.ceil(fraction * n)))
    proxy_top = set(np.argsort(-scores, kind="stable")[:k].tolist())
    true_top = set(np.argsort(-labels, kind="stable")[:k].tolist())
    return len(proxy_top & true_top) / k


def oracle_index(labels, ids) -> int:
    """Index of the maximum label, ties broken by lexicographic id then row position."""
    labels = np.asarray(labels, dtype=float)
    return sorted(range(len(labels)), key=lambda i: (-labels[i], ids[i], i))[0]


def bon_random_regrets(labels, scores, ids, seeds, cap: int = 16):
    """Per-seed (random_regret, bon_regret) under nested PCG64 proposal prefixes.

    ``scores=None`` selects row 0 (RandomN). Returns arrays of shape (len(seeds),).
    """
    labels = np.asarray(labels, dtype=float)
    n = len(labels)
    oracle_value = labels[oracle_index(labels, ids)]
    random_regret = np.empty(len(seeds))
    bon_regret = np.empty(len(seeds))
    for k, seed in enumerate(seeds):
        order = np.random.default_rng(seed).permutation(n)
        random_regret[k] = oracle_value - labels[int(order[0])]
        if scores is None:
            bon_regret[k] = random_regret[k]
            continue
        prefix = order[:cap]
        best = scores[prefix].max()
        tied = [int(i) for i in prefix if scores[i] == best]
        chosen = min(tied, key=lambda i: (ids[i], i)) if len(tied) > 1 else tied[0]
        bon_regret[k] = oracle_value - labels[chosen]
    return random_regret, bon_regret


def cluster_bootstrap_ci(per_cluster_values, replicates: int = 10000, seed: int = 0):
    """Percentile 95% CI and two-sided sign p for a mean over resampled clusters.

    ``per_cluster_values`` is a 1-D array of per-cluster mean effects.
    """
    values = np.asarray(per_cluster_values, dtype=float)
    rng = np.random.default_rng(seed)
    n = len(values)
    reps = np.empty(replicates)
    for b in range(replicates):
        reps[b] = values[rng.integers(0, n, size=n)].mean()
    ci = [float(x) for x in np.percentile(reps, [2.5, 97.5])]
    p = min(1.0, 2 * min(((reps >= 0).sum() + 1) / (replicates + 1),
                         ((reps <= 0).sum() + 1) / (replicates + 1)))
    return ci, float(p)


def rgs_gate(dev_labels, dev_primary_scores, dev_fallback_scores, dev_ids, seeds, cap: int = 16):
    """Pre-registered RGS gate calibrated on held-out dev data.

    Returns ``(trusts_primary, audit)`` where trust requires BOTH the tail-recall and the
    equal-budget regret condition to favor the primary proxy. The dev split must be unseen
    by both selectors (fallback trained on train only).
    """
    r_primary = tail_recall(dev_labels, dev_primary_scores)
    r_fallback = tail_recall(dev_labels, dev_fallback_scores)
    rand_p, bon_p = bon_random_regrets(dev_labels, dev_primary_scores, dev_ids, seeds, cap)
    rand_f, bon_f = bon_random_regrets(dev_labels, dev_fallback_scores, dev_ids, seeds, cap)
    regret_p = float(bon_p.mean())
    regret_f = float(bon_f.mean())
    trusts = bool(r_primary > r_fallback and regret_p < regret_f)
    audit = {"primary_tail_recall": r_primary, "fallback_tail_recall": r_fallback,
             "primary_dev_regret": regret_p, "fallback_dev_regret": regret_f,
             "trusts_primary": trusts}
    return trusts, audit
