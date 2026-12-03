#!/usr/bin/env python3
"""P0-2: correlate cross-RBP binding-probe transfer with sequence (k-mer) similarity.

Tests the association between sequence-composition similarity and transfer AUROC.
Reads p0_report.json transfer matrix; computes 3-mer spectra from positive windows.
"""
import argparse
import itertools
import json
import math
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata


def kmer_spectrum(seqs, k=3):
    keys = ["".join(p) for p in itertools.product("ACGU", repeat=k)]
    idx = {s: i for i, s in enumerate(keys)}
    vec = np.zeros(len(keys))
    for s in seqs:
        s = s.upper().replace("T", "U")
        for i in range(len(s) - k + 1):
            j = idx.get(s[i:i + k])
            if j is not None:
                vec[j] += 1
    n = vec.sum()
    return vec / n if n else vec


def ranked_edges(matrix, adjust=False):
    """Return unit-length, centered ranks on directed off-diagonal edges."""
    n = len(matrix)
    source, target = np.where(~np.eye(n, dtype=bool))
    rank = rankdata(matrix[source, target])
    rank -= rank.mean()
    if adjust:
        identity = np.eye(n)
        design = np.column_stack((identity[source], identity[target, 1:]))
        rank -= design @ np.linalg.lstsq(design, rank, rcond=None)[0]
    norm = np.linalg.norm(rank)
    if norm < 1e-10:
        raise ValueError("Constant rank statistic after adjustment")
    result = np.zeros_like(matrix, dtype=float)
    result[source, target] = rank / norm
    return result


def node_orders(groups, total, exact, seed):
    n = sum(map(len, groups))
    if exact:
        for pieces in itertools.product(*(itertools.permutations(g) for g in groups)):
            perm = np.arange(n)
            for g, piece in zip(groups, pieces):
                perm[g] = piece
            yield perm
    else:
        rng = np.random.default_rng(seed)
        for _ in range(total):
            perm = np.arange(n)
            for g in groups:
                perm[g] = rng.permutation(g)
            yield perm


def transfer_tests(similarity, transfer, tiers, seed=20261204):
    n = len(transfer)
    ranks = ranked_edges(similarity)
    adjusted = ranked_edges(similarity, adjust=True)
    outcome = ranked_edges(transfer)
    residual = ranked_edges(transfer, adjust=True)
    drop = ranked_edges(np.diag(transfer)[:, None] - transfer)
    sx = [ranks, adjusted, ranks]
    ty = [outcome, residual, drop]
    names = ["raw", "source_target_adjusted", "diagonal_minus_transfer"]
    groups = [np.flatnonzero(tiers == t) for t in np.unique(tiers)]
    space = math.prod(math.factorial(len(g)) for g in groups)
    exact = space <= 1_000_000
    total = space if exact else 19999

    # Each ordered edge is equiprobable within its source/target tier block.
    null_means = []
    for x, y in zip(sx, ty):
        center = 0.0
        for g in groups:
            for h in groups:
                r, c = np.meshgrid(g, h, indexing="ij")
                off = r != c
                if off.any():
                    center += x[r[off], c[off]].mean() * y[r[off], c[off]].sum()
        null_means.append(center)
    observed = np.array([np.sum(x * y) for x, y in zip(sx, ty)])
    distance = np.abs(observed - null_means)
    extreme = np.zeros(3, dtype=int)
    orders = node_orders(groups, total, exact, seed)
    while batch := list(itertools.islice(orders, 512)):
        idx = np.stack(batch)
        for j, (x, y) in enumerate(zip(sx, ty)):
            shuffled = x[idx[:, :, None], idx[:, None, :]]
            statistics = np.einsum("bij,ij->b", shuffled, y)
            extreme[j] += np.count_nonzero(np.abs(statistics - null_means[j]) >= distance[j] - 1e-12)
    correction = int(not exact)
    tests = {key: dict(rho=float(obs), null_mean=float(mu), extreme=int(k),
                       p_two_sided=float((k + correction) / (total + correction)))
             for key, obs, mu, k in zip(names, observed, null_means, extreme)}
    return {"tests": tests, "exact": exact, "n_permutations": total, "seed": seed,
            "tier_sizes": [len(g) for g in groups]}


def overlap_sensitivity(similarity, transfer, names, overlap):
    """Bound the raw Spearman rho after deleting exact source-training sequences.

    Full AUROC is a mixture of retained positive-negative comparisons and the rest.
    The resulting clean AUROC intervals imply minimum/maximum ranks for each edge.
    """
    data = overlap.set_index(["source", "target", "label"])
    i, j = np.where(~np.eye(len(names), dtype=bool))
    keys = [(names[a], names[b]) for a, b in zip(i, j)]
    if not data.index.is_unique:
        raise ValueError("Duplicate source-target class counts")
    retained = np.ones(len(keys))
    for label in ("positive", "negative"):
        counts = data.loc[[(*key, label) for key in keys]]
        retained *= (1 - counts.same_sequence / counts.n).to_numpy()
    if np.any(retained <= 0):
        raise ValueError("Removing overlaps leaves at least one target class empty")
    auc = transfer[i, j]
    # Round outward before ordering intervals, including old scores stored as floats.
    low = np.maximum(0, (auc + retained - 1) / retained) - 1e-12
    high = np.minimum(1, auc / retained) + 1e-12
    size = len(auc)
    min_rank = 1 + (high[None, :] < low[:, None]).sum(axis=1)
    max_rank = size - (low[None, :] > high[:, None]).sum(axis=1)
    center = (size + 1) / 2
    x = rankdata(similarity[i, j]) - center
    numerator_min = np.sum(x * (np.where(x > 0, min_rank, max_rank) - center))
    # The maximum norm is attained with no tied transfer ranks.
    denom_max = np.linalg.norm(x) * np.linalg.norm(np.arange(1, size + 1) - center)
    lower = numerator_min / denom_max if numerator_min > 0 else -1.0
    return {"raw_rho_lower_bound": float(lower), "n_edges": size,
            "maximum_fraction_of_auc_pairs_removed": float(1 - retained.min()),
            "condition": "Fixed fitted probes and full-panel spectra; remove target rows whose "
                         "sequence occurs in the source training set."}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--report", default="/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/p0_proxy_probe_v1/p0_report.json")
    ap.add_argument("--windows-dir", default="/root/rareseq/data/e0/windows")
    ap.add_argument("--out", default="/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/p0_proxy_probe_v1")
    ap.add_argument("--k", type=int, default=3)
    ap.add_argument("--similarity", help="Reuse the verified positive-window spectrum matrix JSON")
    ap.add_argument("--tiers", help="TSV with experiment and tier columns for within-tier permutations")
    ap.add_argument("--overlap", help="Legacy source-training sequence overlap counts by target class")
    args = ap.parse_args()
    rep = json.load(open(args.report))
    exps = rep["transfer_matrix"]["exps"]
    T = np.array(rep["transfer_matrix"]["auroc"])
    if args.similarity:
        cached = json.loads(Path(args.similarity).read_text())
        if cached["exps"] != exps or cached["k"] != args.k:
            raise ValueError("Spectrum matrix and transfer matrix use different ordered probes or k")
        S = np.asarray(cached["similarity_matrix"])
    else:
        spectra = []
        for exp in exps:
            win = pd.read_csv(os.path.join(args.windows_dir, f"{exp}.windows.tsv"), sep="\t", usecols=["seq"])
            spectra.append(kmer_spectrum(win.seq.tolist(), args.k))
        specs = np.stack(spectra)
        unit = specs / np.linalg.norm(specs, axis=1, keepdims=True).clip(min=1e-9)
        S = unit @ unit.T
    tiers = (pd.read_csv(args.tiers, sep="\t").set_index("experiment").loc[exps, "tier"].to_numpy()
             if args.tiers else np.repeat("all", len(exps)))
    inference = transfer_tests(S, T, tiers)
    tests = inference["tests"]
    rho = tests["raw"]["rho"]
    p = tests["raw"]["p_two_sided"]
    influence = {}
    for i, name in enumerate(exps):
        keep = np.arange(len(exps)) != i
        sm, tm = S[np.ix_(keep, keep)], T[np.ix_(keep, keep)]
        influence[name] = {label: float((ranked_edges(sm, adj) * ranked_edges(tm, adj)).sum())
                           for label, adj in (("raw", False), ("source_target_adjusted", True))}
    result = {"k": args.k, "spearman_similarity_vs_transfer": rho, "p": p,
              "spearman_similarity_vs_transfer_drop": tests["diagonal_minus_transfer"]["rho"],
              "p_drop": tests["diagonal_minus_transfer"]["p_two_sided"],
              "P0_2_supported": bool(rho > 0.3 and p < 0.05),
              "inference": inference, "leave_one_rbp_out": influence, "tiers": tiers.tolist(),
              "inputs": {"report": args.report, "tiers": args.tiers, "similarity": args.similarity},
              "similarity_matrix": S.tolist(), "exps": exps}
    if args.overlap:
        overlap = pd.read_csv(args.overlap, sep="\t")
        result["exact_sequence_sensitivity"] = overlap_sensitivity(S, T, exps, overlap)
        result["inputs"]["overlap"] = args.overlap
    Path(args.out).mkdir(parents=True, exist_ok=True)
    with open(os.path.join(args.out, "p0_kmer_transfer.json"), "w") as h:
        json.dump(result, h, indent=2)
    print("P0_2", json.dumps({k: result[k] for k in ["spearman_similarity_vs_transfer", "p", "spearman_similarity_vs_transfer_drop", "P0_2_supported"]}, indent=2))


if __name__ == "__main__":
    main()
