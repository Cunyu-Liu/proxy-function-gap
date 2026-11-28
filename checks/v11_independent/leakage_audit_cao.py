#!/usr/bin/env python3
"""P1a leakage audit: Cao endogenous UTR pools vs Sample train/dev/cal + Castillo full library.

Rules (pre-registered, inherited from PERSIST frozen protocol):
- exact: exclude the entire conflict group if the exact sequence occurs in any training role
- hamming1: for equal-length sequences only (Cao 50nt vs training 50nt), exclude if Hamming
  distance 1 occurs against any training sequence
- propagation: one conflict excludes all rows sharing the exact sequence AND all rows sharing
  the gene symbol (biological cluster); no row-wise rescue, no subset tuning
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

DATA = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/data")
CAO_DIR = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_independent_cao_v1")
OUT = CAO_DIR / "protocol"
OUT.mkdir(parents=True, exist_ok=True)

SAMPLE_ROLES = {
    "train": DATA / "derived/gate0_fresh_proxy_v1/build_a/learner/train.tsv.gz",
    "dev": DATA / "derived/gate0_fresh_proxy_v1/build_a/learner/dev.tsv.gz",
    "calibration": DATA / "derived/gate0_fresh_proxy_v1/build_a/learner/calibration.tsv.gz",
}
CASTILLO = sorted((DATA / "raw/castillo_hair_gse232927").glob("GSE232927_processed_*.csv.gz"))
POOLS = {
    "pc3": CAO_DIR / "derived/cao_pc3_endogenous_te.tsv.gz",
    "HEK_Andrev2015": CAO_DIR / "derived/cao_HEK_Andrev2015_endogenous_te.tsv.gz",
    "Muscle": CAO_DIR / "derived/cao_Muscle_endogenous_te.tsv.gz",
}
BASES = "ACGT"


def seq_hash(seq):
    import hashlib
    return int.from_bytes(hashlib.blake2b(seq.encode(), digest_size=8).digest(), "big")


def load_training_hashes():
    hashes = np.empty(0, dtype=np.uint64)
    parts = []
    n_rows = 0
    for role, path in SAMPLE_ROLES.items():
        count = 0
        with gzip.open(path, "rt") as handle:
            header = handle.readline().rstrip("\n").split("\t")
            col = header.index("utr50")
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                parts.append(seq_hash(fields[col]))
                count += 1
        n_rows += count
        print(f"  sample/{role}: {count} rows", flush=True)
    for path in CASTILLO:
        count = 0
        with gzip.open(path, "rt") as handle:
            for line in handle:
                fields = line.split(",")
                seq = fields[0]
                if seq and set(seq) <= set(BASES):
                    parts.append(seq_hash(seq))
                    count += 1
        n_rows += count
        print(f"  castillo/{path.name}: {count} rows", flush=True)
    hashes = np.asarray(parts, dtype=np.uint64)
    hashes.sort()
    return hashes, n_rows


def membership(sorted_hashes, values):
    values = np.asarray(values, dtype=np.uint64)
    idx = np.searchsorted(sorted_hashes, values)
    idx_clipped = np.clip(idx, 0, len(sorted_hashes) - 1)
    return sorted_hashes[idx_clipped] == values


def hamming1_variants(seq):
    for i in range(len(seq)):
        for b in BASES:
            if b != seq[i]:
                yield seq[:i] + b + seq[i + 1:]


def main():
    print("loading training hashes...", flush=True)
    train_hashes, n_train_rows = load_training_hashes()
    unique_train = len(train_hashes)
    print(f"training rows={n_train_rows} unique_hashes={unique_train}", flush=True)

    summary = {"training_rows": n_train_rows, "training_unique_hashes": int(unique_train),
               "pools": {}}
    for name, path in POOLS.items():
        frame = pd.read_csv(path, sep="\t")
        seqs = frame["sequence"].astype(str).tolist()
        own = np.asarray([seq_hash(s) for s in seqs], dtype=np.uint64)
        exact_hit = membership(train_hashes, own)
        h1_hit = np.zeros(len(seqs), dtype=bool)
        n50 = np.asarray([len(s) == 50 for s in seqs])
        n50_count = int(n50.sum())
        h1_checked = 0
        for i, s in enumerate(seqs):
            if not n50[i]:
                continue
            h1_checked += 1
            for variant in hamming1_variants(s):
                if membership(train_hashes, [seq_hash(variant)])[0]:
                    h1_hit[i] = True
                    break
        conflict = exact_hit | h1_hit
        # propagate: exact-sequence duplicates and gene clusters
        frame["conflict"] = conflict
        by_seq = frame.loc[conflict, "sequence"].unique()
        seq_propagated = frame["sequence"].isin(set(by_seq.tolist()))
        genes = frame.loc[frame["conflict"] | seq_propagated, "gene_symbol"].dropna().unique()
        gene_propagated = frame["gene_symbol"].isin(set(genes.tolist()))
        frame["excluded"] = conflict | seq_propagated | gene_propagated
        eligible = frame.loc[~frame["excluded"]].copy()
        stats = {
            "rows": len(frame),
            "exact_conflicts": int(exact_hit.sum()),
            "h1_checked_50nt": h1_checked,
            "h1_conflicts": int(h1_hit.sum()),
            "propagated_same_sequence": int((seq_propagated & ~conflict).sum()),
            "propagated_gene_cluster": int((gene_propagated & ~seq_propagated & ~conflict).sum()),
            "excluded_total": int(frame["excluded"].sum()),
            "eligible_rows": len(eligible),
            "eligible_genes": int(eligible["gene_symbol"].nunique()),
            "eligible_unique_sequences": int(eligible["sequence"].nunique()),
            "eligible_length_min": int(eligible["sequence"].str.len().min()),
            "eligible_length_max": int(eligible["sequence"].str.len().max()),
            "eligible_te_min": float(eligible["endpoint_te"].min()),
            "eligible_te_max": float(eligible["endpoint_te"].max()),
        }
        summary["pools"][name] = stats
        print(f"[{name}] {stats}", flush=True)
        eligible.to_csv(OUT / f"cao_{name}_eligible.tsv.gz", sep="\t", index=False, compression="gzip")
        excluded = frame.loc[frame["excluded"], ["transcript_id", "gene_symbol", "sequence", "endpoint_te"]]
        excluded.to_csv(OUT / f"cao_{name}_excluded.tsv.gz", sep="\t", index=False, compression="gzip")
    (OUT / "cao_leakage_audit.json").write_text(json.dumps(summary, indent=1) + "\n")
    print("audit written:", OUT / "cao_leakage_audit.json")


if __name__ == "__main__":
    sys.exit(main())
