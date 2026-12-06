#!/usr/bin/env python3
"""DAS-v1 exact estimand, reused VERBATIM (read-only) from the frozen DAS-v1 runner.

Source: .pool_staging/das_v1_staging/run_das_v1.py (frozen protocol
das_v1_frozen_protocol.json, estimand k=16 / round-9). Functions below are copied
unchanged so the fresh-inventory confirmatory run reports the SAME tie-neutral /
id-lex / DAS-sec utilities and caliber-matched cluster bootstrap as DAS-v1.
No scientific change. numpy / scipy only; no labels parsed here (callers supply
arrays). The secondary-key dev gate G2 permutation helper is factored out of the
DAS-v1 main loop without changing its logic.
"""
import numpy as np
from scipy.special import gammaln
from scipy.stats import spearmanr

K = 16
ROUND = 9
B = 5000


def best_rank_weights(n, k=K):
    if n < k:
        raise ValueError("n<k")
    r = np.arange(1, n - k + 2)
    ld = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)
    ln = gammaln(n - r + 1) - gammaln(k) - gammaln(n - r - k + 2)
    w = np.zeros(n)
    w[: len(r)] = np.exp(ln - ld)
    return w / w.sum()


_W_CACHE = {}


def weights(n):
    if n not in _W_CACHE:
        _W_CACHE[n] = best_rank_weights(n)
    return _W_CACHE[n]


def u_tie_neutral(y, s):
    """Exact E[label of uniform-tie-break proxy-best in random k-subset] (U_tn).

    Canonical reduction: sort by (-score9, label) so within-tie label sums are
    row-permutation-invariant BITWISE (engineering canonicalization; the group
    partition and estimand are unchanged; differs from np.sum stable order by
    <1e-12, within the 1e-9 anchor tolerance).
    """
    s = np.round(np.asarray(s, float), ROUND)
    y = np.asarray(y, float)
    n = len(y)
    order = np.lexsort((y, -s))
    ss, yy = s[order], y[order]
    first = np.r_[0, np.flatnonzero(ss[1:] != ss[:-1]) + 1]
    widths = np.diff(np.r_[first, n])
    w = weights(n)
    mass = np.add.reduceat(w, first)
    gy = np.add.reduceat(yy, first) / widths
    return float(np.sum(mass * gy))


def u_key_order(y, key_rank):
    """Exact E[label of proxy-best under a fixed total order (integer key_rank)."""
    y = np.asarray(y, float)
    n = len(y)
    order = np.argsort(key_rank, kind="stable")
    w = weights(n)
    return float(np.sum(w[: n - K + 1] * y[order][: n - K + 1]))


def make_id_key_rank(s, ids):
    s = np.round(np.asarray(s, float), ROUND)
    ids = np.asarray(ids).astype(str)
    # ascending (-s, id, row) == descending score then id then row
    order = np.lexsort((np.arange(len(s)), ids, -s))
    rank = np.empty(len(s), dtype=np.int64)
    rank[order] = np.arange(len(s))
    return rank


def make_sec_key_rank(sp, sf, ids):
    sp = np.round(np.asarray(sp, float), ROUND)
    sf = np.round(np.asarray(sf, float), ROUND)
    ids = np.asarray(ids).astype(str)
    order = np.lexsort((np.arange(len(sp)), ids, -sf, -sp))
    rank = np.empty(len(sp), dtype=np.int64)
    rank[order] = np.arange(len(sp))
    return rank


def dev_audit(s, y, k=K):
    s = np.round(np.asarray(s, float), ROUND)
    y = np.asarray(y, float)
    n = len(s)
    order = np.argsort(-s, kind="stable")
    ss = s[order]
    uniq = np.unique(ss)
    first = np.r_[0, np.flatnonzero(ss[1:] != ss[:-1]) + 1]
    widths = np.diff(np.r_[first, n])
    gaps = np.diff(uniq)
    out = {"n": n, "n_unique9": int(len(uniq)),
           "max_tie_frac": float(widths.max() / n),
           "min_pos_gap": float(gaps.min()) if len(gaps) else None,
           "degenerate": bool(widths.max() / n >= 0.5),
           "boundary_cut": False, "boundary_group": 0, "slots_inside": 0}
    if n > k:
        out["boundary_cut"] = bool(ss[k - 1] == ss[k])
        gi = int(np.flatnonzero(first <= k - 1)[-1])
        g0 = int(first[gi]); g1 = g0 + int(widths[gi])
        out["boundary_group"] = int(widths[gi])
        out["slots_inside"] = max(0, min(k, g1) - g0)
        out["boundary_group_idx"] = (g0, g1)
    return out


def secondary_gate(d_dep, da_sec, dev_dep_scores, dev_sec_scores, dev_labels, seed,
                   nperm=10000):
    """DAS-v1 secondary-key dev gate G1 AND G2 (verbatim logic from run_das_v1.py).

    G1: secondary arm non-degenerate AND min_pos_gap > 2e-10.
    G2: within the deployed-arm dev boundary group, Spearman(secondary9, label)
        one-sided permutation p <= 0.05 (frozen seed, nperm permutations).
    """
    g1 = (not da_sec["degenerate"]) and (da_sec["min_pos_gap"] is not None) and (da_sec["min_pos_gap"] > 2e-10)
    g2 = False; rho = None; pval = None
    if g1 and "boundary_group_idx" in d_dep:
        g0, g1e = d_dep["boundary_group_idx"]
        order = np.argsort(-np.round(dev_dep_scores, ROUND), kind="stable")
        grp_rows = order[g0:g1e]
        if len(grp_rows) >= 3:
            sf = np.round(dev_sec_scores[grp_rows], ROUND)
            yl = dev_labels[grp_rows]
            if np.unique(sf).size > 1 and np.unique(yl).size > 1:
                rho = float(spearmanr(sf, yl).statistic)
                rng = np.random.default_rng(seed)
                obs = rho
                cnt = 0
                for _ in range(nperm):
                    if float(spearmanr(sf, rng.permutation(yl)).statistic) >= obs:
                        cnt += 1
                pval = (cnt + 1) / (nperm + 1)
                g2 = pval <= 0.05
    return {"G1": bool(g1), "G2": bool(g2), "spearman": rho, "perm_p": pval,
            "pass": bool(g1 and g2)}


def boot_contrast(test, stat_fn, seed, b=B):
    """Caliber-matched cluster bootstrap (verbatim from run_das_v1.py).

    Resample frozen position clusters with replacement; each replicate recomputes
    stat_fn with the SAME tie handling as the point estimate. Percentile CI95 +
    two-sided sign-p (floor 2/(B+1)).
    """
    clusters = np.array(sorted(np.unique(test["cluster"])))
    groups = {c: np.flatnonzero(test["cluster"] == c) for c in clusters}
    rng = np.random.default_rng(seed)
    vals = np.empty(b)
    for i in range(b):
        idx = rng.integers(0, len(clusters), len(clusters))
        rows = np.concatenate([groups[clusters[c]] for c in idx])
        vals[i] = stat_fn(rows)
    lo, hi = np.percentile(vals, [2.5, 97.5])
    p = min(1.0, 2 * min(((vals >= 0).sum() + 1) / (b + 1), ((vals <= 0).sum() + 1) / (b + 1)))
    return {"ci95": [float(lo), float(hi)], "sign_p": float(p),
            "mean": float(vals.mean()), "se": float(vals.std(ddof=1))}, vals