#!/usr/bin/env python3
"""P1b: Ogden 2019 AAV2 liver tropism data preparation.

Source: GSE139657_AAV2VP1_Pos561_588_multi-mutants_LiverTropism.csv.gz
Endpoint semantics (frozen): in vivo mouse liver tropism selection, log2_mean_sel_m1m2
(log2 mean selection across two mouse replicates m1/m2). NOT production, NOT infectivity,
NOT transgene expression, NOT clinical efficacy.
Primary pool: canonical 28-aa region variants (uppercase, no insertions). Lowercase
residues in the source mark insertions relative to the 28-aa reference backbone; rows with
insertions are excluded from the primary pool and reported in the audit.
Replicates: duplicate sequences are aggregated by arithmetic mean endpoint (the variant is
the biological unit); replicate spread is recorded.
"""
import csv
import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
RAW = ROOT / "GSE139657_LiverTropism.csv.gz"
OUT = ROOT / "derived_p1b"
OUT.mkdir(parents=True, exist_ok=True)

AA_ALPHABET = set("ACDEFGHIKLMNPQRSTVWY")
COMPONENT_SHUFFLE_SEED = 20261129
DEV_FRACTION = 0.15
TEST_FRACTION = 0.15


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_raw():
    with gzip.open(RAW, "rt") as handle:
        rows = list(csv.reader(handle))
    frame = pd.DataFrame(rows[1:], columns=rows[0])
    frame["endpoint"] = pd.to_numeric(frame["log2_mean_sel_m1m2"], errors="coerce")
    return frame


def components(sequences):
    """Connected components under Hamming distance <= 1 (equal-length sequences only)."""
    n = len(sequences)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    keymap = {}
    length = len(sequences[0])
    for i, s in enumerate(sequences):
        for p in range(length):
            keymap.setdefault(s[:p] + "*" + s[p + 1:], []).append(i)
    for idxs in keymap.values():
        for j in idxs[1:]:
            union(idxs[0], j)
    groups = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(i)
    return list(groups.values())


def main():
    frame = load_raw()
    audit = {"source_file": RAW.name, "source_sha256": sha256(RAW), "rows": len(frame)}
    nonfinite = int(frame["endpoint"].isna().sum())
    audit["nonfinite_endpoint_excluded"] = nonfinite
    frame = frame.loc[np.isfinite(frame["endpoint"])].copy()

    lengths = frame["aa_seq"].str.len()
    uppercase = frame["aa_seq"].map(lambda s: s.isupper() and set(s) <= AA_ALPHABET)
    canonical = (lengths == 28) & uppercase
    audit["rows_after_nonfinite_exclusion"] = len(frame)
    audit["canonical_28aa_rows"] = int(canonical.sum())
    audit["insertion_or_invalid_rows_excluded"] = int((~canonical).sum())
    audit["length_distribution"] = {str(k): int(v) for k, v in lengths.value_counts().sort_index().items()}
    audit["method_counts_all"] = frame["method"].value_counts().to_dict()
    pool = frame.loc[canonical].copy()

    dup_groups = pool.groupby("aa_seq")["endpoint"].agg(["count", "nunique", "std"])
    audit["duplicate_sequence_rows"] = int((dup_groups["count"] > 1).sum())
    audit["duplicate_sequence_extra_rows"] = int((dup_groups["count"] - 1).clip(lower=0).sum())
    audit["duplicate_groups_differing_endpoint"] = int((dup_groups["nunique"] > 1).sum())
    audit["replicate_std_median"] = float(dup_groups["std"].median()) if len(dup_groups) else None
    aggregated = pool.groupby("aa_seq", as_index=False).agg(
        endpoint=("endpoint", "mean"), replicate_count=("endpoint", "size"),
        endpoint_std=("endpoint", "std"), methods=("method", lambda s: "+".join(sorted(set(s)))))
    audit["unique_variants"] = len(aggregated)

    sequences = aggregated["aa_seq"].tolist()
    comps = components(sequences)
    comp_sizes = Counter(len(c) for c in comps)
    audit["n_components"] = len(comps)
    audit["component_size_distribution"] = {str(k): int(v) for k, v in sorted(comp_sizes.items())}
    audit["largest_component_size"] = max(len(c) for c in comps)
    comp_of = {}
    for ci, idxs in enumerate(comps):
        for i in idxs:
            comp_of[i] = ci

    ordered = sorted(comps, key=lambda idxs: hashlib.sha256(
        (str(COMPONENT_SHUFFLE_SEED) + ":" + sequences[min(idxs, key=lambda i: sequences[i])]).encode()).hexdigest())
    giant = max(comps, key=len)
    audit["giant_component_assigned"] = "train"
    n_total = len(sequences)
    dev_target = int(round(n_total * DEV_FRACTION))
    test_target = int(round(n_total * TEST_FRACTION))
    dev_idx, test_idx, train_idx = [], [], list(giant)
    for idxs in ordered:
        if idxs is giant:
            continue
        if len(dev_idx) + len(idxs) <= dev_target:
            dev_idx.extend(idxs)
        elif len(test_idx) + len(idxs) <= test_target:
            test_idx.extend(idxs)
        else:
            train_idx.extend(idxs)
    audit["split_sizes"] = {"train": len(train_idx), "dev": len(dev_idx), "test": len(test_idx)}
    audit["split_fractions"] = {"dev": DEV_FRACTION, "test": TEST_FRACTION}

    split = np.empty(n_total, dtype="U8")
    split[np.asarray(train_idx, dtype=int)] = "train"
    split[np.asarray(dev_idx, dtype=int)] = "dev"
    split[np.asarray(test_idx, dtype=int)] = "test"
    aggregated["split"] = split
    aggregated["component_id"] = [hashlib.sha256(sequences[comp_of[i]].encode()).hexdigest()[:24] for i in range(n_total)]

    train_seqs = set(sequences[i] for i in train_idx)
    for name, idxs in (("dev", dev_idx), ("test", test_idx)):
        for i in idxs:
            s = sequences[i]
            for p in range(len(s)):
                for b in AA_ALPHABET:
                    if b != s[p] and (s[:p] + b + s[p + 1:]) in train_seqs:
                        raise AssertionError(f"isolation violated: {name} variant {s} is Hamming<=1 of a train variant")
    audit["cross_isolation_assert"] = "PASS: no dev/test variant is Hamming<=1 of any train variant"

    out = aggregated[["aa_seq", "endpoint", "replicate_count", "endpoint_std", "methods", "split", "component_id"]]
    out = out.rename(columns={"aa_seq": "sequence", "endpoint": "endpoint_log2_tropism"})
    out_path = OUT / "ogden_aav2_liver_tropism_pool.tsv.gz"
    out.to_csv(out_path, sep="\t", index=False, compression="gzip")
    audit["pool_file"] = out_path.name
    audit["pool_sha256"] = sha256(out_path)
    audit["pool_rows"] = len(out)
    audit["endpoint_stats"] = {
        "min": float(out["endpoint_log2_tropism"].min()),
        "max": float(out["endpoint_log2_tropism"].max()),
        "median": float(out["endpoint_log2_tropism"].median()),
        "mean": float(out["endpoint_log2_tropism"].mean()),
    }
    for name in ("train", "dev", "test"):
        sub = out.loc[out["split"] == name, "endpoint_log2_tropism"]
        audit[f"{name}_endpoint_stats"] = {"n": len(sub), "median": float(sub.median()), "max": float(sub.max())}
    (OUT / "ogden_prep_audit.json").write_text(json.dumps(audit, indent=1) + "\n")
    print(json.dumps(audit, indent=1))


if __name__ == "__main__":
    main()
