#!/usr/bin/env python3
"""Supplementary MECHANISM diagnostic for gse304851 (post-hoc, read-only, no protocol change).

Round-1 degeneracy metrics showed the one-hot ridge test scores collapse to two effective
levels (round9: 1061 rows at 0.86272, 57 rows at 0.86455). This diagnostic identifies the
high-score group, decomposes the headline benefit, and evaluates the missense-only subset
(where the predictor is constant up to ULP) under the same tie conventions. Diagnostic only:
it does not redefine the frozen headline and involves no tuning.
"""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE / "round3_data"
SEEDS = list(range(20261129, 20261329))
REPS = 5000


def jitter(ids, eps):
    return np.array([eps * ((int(hashlib.sha256(("tieaudit-perturb:" + str(i)).encode()).hexdigest()[:16], 16)
                             / 2 ** 64) - 0.5) for i in ids], dtype=np.float64)


def hashes(ids):
    return [hashlib.sha256(("tieaudit-idhash:" + str(i)).encode()).hexdigest() for i in ids]


def pick(prefix, scores, ids, hh=None):
    best = scores[prefix].max()
    tied = [int(i) for i in prefix if scores[i] == best]
    if len(tied) == 1:
        return tied[0]
    if hh is None:
        return min(tied, key=lambda i: (ids[i], i))
    return min(tied, key=lambda i: (hh[i], i))


def per_seed(labels, scores, ids, perms, hh=None):
    oracle = float(labels.max())
    out = np.empty(len(perms))
    for k, perm in enumerate(perms):
        rr = oracle - labels[int(perm[0])]
        if scores is None:
            out[k] = -rr
        else:
            chosen = pick(perm[:16], scores, ids, hh)
            out[k] = (oracle - labels[chosen]) - rr
    return out


def sign_p(dist):
    n = len(dist)
    return float(min(1.0, 2 * min((int((dist >= 0).sum()) + 1) / (n + 1),
                                  (int((dist <= 0).sum()) + 1) / (n + 1))))


def main():
    tf = pd.read_csv(DATA / "gse304851_test_frame.tsv.gz", sep="\t", float_precision="round_trip")
    ids = tf["id"].tolist()
    y = tf["label"].to_numpy(dtype=float)
    s = tf["ridge"].to_numpy(dtype=float)
    pos = tf["pos"].tolist()
    syn = np.array([i.endswith("=") for i in ids])
    perms = [np.random.default_rng(sd).permutation(len(y)) for sd in SEEDS]
    prefix_has_syn = float(np.mean([syn[p[:16]].any() for p in perms]))

    out = {
        "surface": "gse304851",
        "type": "post-hoc mechanism diagnostic (no protocol change, no tuning)",
        "n_test": len(y), "n_synonymous": int(syn.sum()), "n_missense": int((~syn).sum()),
        "mean_label_synonymous": float(y[syn].mean()), "mean_label_missense": float(y[~syn].mean()),
        "score_level_synonymous": float(np.unique(np.round(s[syn], 9))[0]),
        "score_levels_missense_round9": [float(v) for v in np.unique(np.round(s[~syn], 9))],
        "frac_seeds_prefix_contains_synonymous": prefix_has_syn,
        "mechanism": "one-hot ridge weights for unseen-position alt residues are exactly 0; a test variant scores backbone minus w[pos,ref] if missense, full backbone if it carries the reference residue. The 57 high-score rows are ALL synonymous reference rows (p.Xnn=), which genuinely have higher fitness (WT-like). The proxy is a reference/synonymous detector, not a missense ranker.",
    }

    # missense-only subset evaluation under three tie conventions
    m = ~syn
    ml = y[m]
    ms = s[m]
    mids = [i for i, k in zip(ids, m) if k]
    mpos = [p for p, k in zip(pos, m) if k]
    mperms = [np.random.default_rng(sd).permutation(len(ml)) for sd in SEEDS]
    j10 = jitter(mids, 1e-10)
    mh = hashes(mids)
    variants = {"baseline_idlex": (ms, None), "perturb_1e-10": (ms + j10, None), "idhash": (ms, mh)}
    rand = per_seed(ml, None, mids, mperms)
    rand_point = float(-rand.mean())  # random regret mean
    plist = sorted(set(mpos))
    prows = [np.asarray([i for i, p in enumerate(mpos) if p == pl], dtype=int) for pl in plist]
    rng = np.random.default_rng(20261282)  # diagnostic-only bootstrap seed (differs from frozen 20261281)
    boot = {v: np.empty(REPS) for v in variants}
    for b in range(REPS):
        sampled = rng.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in sampled])
        bl = ml[idx]
        bids = [f"{mids[i]}#{r}" for r, i in enumerate(idx)]
        bp = [np.random.default_rng(sd).permutation(len(bl)) for sd in SEEDS]
        bh = None
        for v, (sc_full, hh) in variants.items():
            sc = sc_full[idx]
            if v == "idhash":
                if bh is None:
                    bh = hashes(bids)
                boot[v][b] = float(per_seed(bl, sc, bids, bp, hh=bh).mean())
            else:
                boot[v][b] = float(per_seed(bl, sc, bids, bp).mean())
    res = {}
    for v, (sc_full, hh) in variants.items():
        eff = per_seed(ml, sc_full, mids, mperms, hh=hh)
        point = float(eff.mean())
        dist = boot[v]
        ci = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
        res[v] = {"proxy_minus_random": point,
                  "relative_regret_reduction_pct": 100.0 * (-point) / rand_point,
                  "ci95": ci, "p": sign_p(dist),
                  "significant_benefit": bool(ci[1] < 0 and sign_p(dist) < 0.05)}
    out["missense_only"] = {"n": len(ml), "n_positions": len(plist), "random_regret_mean": rand_point,
                            "variants": res,
                            "conclusion": "within missense variants the predictor is constant up to ULP; any residual effect is tie-breaking noise"}
    print(json.dumps(out, indent=1))
    (HERE / "gse304851_mechanism_diagnostic.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()