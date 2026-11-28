#!/usr/bin/env python3
"""P0-2: correlate cross-RBP binding-probe transfer with sequence (k-mer) similarity.

Tests prediction P0-2: transfer is explained by sequence-composition proxy similarity.
Reads p0_report.json transfer matrix; computes 3-mer spectra from positive windows.
"""
import argparse
import itertools
import json
import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def kmer_spectrum(seqs, k=3):
    from collections import Counter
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--report", default="/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/p0_proxy_probe_v1/p0_report.json")
    ap.add_argument("--windows-dir", default="/root/rareseq/data/e0/windows")
    ap.add_argument("--out", default="/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/p0_proxy_probe_v1")
    ap.add_argument("--k", type=int, default=3)
    args = ap.parse_args()
    rep = json.load(open(args.report))
    exps = rep["transfer_matrix"]["exps"]
    T = np.array(rep["transfer_matrix"]["auroc"])
    specs = []
    for e in exps:
        win = pd.read_csv(os.path.join(args.windows_dir, f"{e}.windows.tsv"), sep="\t", usecols=["seq"])
        specs.append(kmer_spectrum(win.seq.tolist(), args.k))
    specs = np.array(specs)
    norms = np.linalg.norm(specs, axis=1, keepdims=True).clip(min=1e-9)
    S = (specs / norms) @ (specs / norms).T
    n = len(exps)
    off = ~np.eye(n, dtype=bool)
    rho, p = spearmanr(S[off], T[off])
    # also correlate transfer DROP (diag - off) with similarity
    drop = np.diag(T)[:, None] - T
    rho_drop, p_drop = spearmanr(S[off], drop[off])
    result = {"k": args.k, "spearman_similarity_vs_transfer": float(rho), "p": float(p),
              "spearman_similarity_vs_transfer_drop": float(rho_drop), "p_drop": float(p_drop),
              "P0_2_supported": bool(rho > 0.3 and p < 0.05),
              "similarity_matrix": S.tolist(), "exps": exps}
    with open(os.path.join(args.out, "p0_kmer_transfer.json"), "w") as h:
        json.dump(result, h, indent=2)
    print("P0_2", json.dumps({k: result[k] for k in ["spearman_similarity_vs_transfer", "p", "spearman_similarity_vs_transfer_drop", "P0_2_supported"]}, indent=2))


if __name__ == "__main__":
    main()