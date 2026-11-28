#!/usr/bin/env python3
"""Cao 2021 endogenous 5'UTR TE: local data preparation and qualification audit.

Source: https://codeload.github.com/zzz2010/5UTR_Optimizer/tar.gz/refs/heads/master
Endpoint semantics (frozen): endogenous translation efficiency TE = rpkm_riboseq / rpkm_rnaseq
(Ribo-seq RPKM divided by RNA-seq RPKM, per transcript). NOT protein production, NOT MRL.
Repo-standard filters (README run_pipeline examples): min_rna_rpkm=5, min_riboseq_rpkm=0.1.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
CAO = ROOT / "cao_repo" / "5UTR_Optimizer-master" / "data"
OUT = ROOT / "derived"
OUT.mkdir(parents=True, exist_ok=True)

MIN_RNA_RPKM = 5.0
MIN_RIBOSEQ_RPKM = 0.1
BASES = set("ACGT")

CELLS = {
    "HEK_Andrev2015": "df_counts_and_len.TE_sorted.HEK_Andrev2015.with_annot.txt",
    "Muscle": "df_counts_and_len.TE_sorted.Muscle.with_annot.txt",
    "pc3": "df_counts_and_len.TE_sorted.pc3.with_annot.txt",
}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_fasta(path):
    """Repo rules (FeatureExtraction_final.py): skip <30bp, require ATG, keep longest per id."""
    raw = {}
    name = None
    chunks = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    raw[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            elif line:
                chunks.append(line.upper())
    if name is not None:
        raw[name] = "".join(chunks)
    records = {}
    skipped_short = 0
    skipped_no_atg = 0
    header_lines = 0
    for tx, seq in raw.items():
        header_lines += 1
        if len(seq) < 30:
            skipped_short += 1
            continue
        if "ATG" not in seq:
            skipped_no_atg += 1
            continue
        if tx not in records or len(seq) > len(records[tx]):
            records[tx] = seq
    audit = {"header_lines": header_lines, "unique_ids": len(raw),
             "duplicate_header_lines": header_lines - len(raw),
             "skipped_short": skipped_short, "skipped_no_atg": skipped_no_atg,
             "kept": len(records)}
    return records, audit


def main():
    report = {"source": {}, "cells": {}}
    fasta_path = CAO / "gencode_v17_5utr_15bpcds.fa"
    sequences, fasta_audit = read_fasta(fasta_path)
    report["source"]["fasta"] = {
        "file": fasta_path.name,
        "sha256": sha256(fasta_path),
        **fasta_audit,
        "length_min": min(map(len, sequences.values())),
        "length_max": max(map(len, sequences.values())),
    }

    for cell, filename in CELLS.items():
        path = CAO / filename
        frame = pd.read_csv(path, sep=None, engine="python", index_col=0)
        stats = {"file": filename, "sha256": sha256(path), "rows": len(frame)}
        assert frame.index.is_unique, f"{cell}: transcript id index not unique"
        recomputed = frame["rpkm_riboseq"] / frame["rpkm_rnaseq"]
        stats["te_identity_max_abs_diff"] = float((recomputed - frame["te"]).abs().max())
        keep = (frame["rpkm_rnaseq"] >= MIN_RNA_RPKM) & (frame["rpkm_riboseq"] >= MIN_RIBOSEQ_RPKM)
        filtered = frame.loc[keep].copy()
        stats["rows_after_rpkm_filter"] = len(filtered)
        stats["filtered_out"] = int((~keep).sum())
        filtered["sequence"] = filtered.index.map(sequences)
        missing = filtered["sequence"].isna().sum()
        stats["missing_sequence"] = int(missing)
        joined = filtered.loc[filtered["sequence"].notna()].copy()
        joined["sequence"] = joined["sequence"].astype(str)
        valid = joined["sequence"].map(lambda s: len(s) >= 30 and "ATG" in s and not (set(s) - BASES))
        stats["invalid_sequence"] = int((~valid).sum())
        joined = joined.loc[valid].copy()
        stats["finite_te"] = bool(np.isfinite(joined["te"]).all())
        joined = joined.loc[np.isfinite(joined["te"])].copy()
        stats["unique_transcripts"] = int(joined["ensembl_tx_id"].nunique())
        stats["unique_index_ids"] = int(joined.index.nunique())
        stats["unique_sequences"] = int(joined["sequence"].nunique())
        stats["te_min"] = float(joined["te"].min())
        stats["te_max"] = float(joined["te"].max())
        stats["te_median"] = float(joined["te"].median())
        stats["sequence_length_min"] = int(joined["sequence"].str.len().min())
        stats["sequence_length_max"] = int(joined["sequence"].str.len().max())
        stats["sequence_length_median"] = float(joined["sequence"].str.len().median())
        stats["biotype_counts"] = joined["transcript_biotype"].value_counts().to_dict()
        out = joined[["ensembl_tx_id", "external_gene_id", "transcript_biotype", "sequence", "te",
                      "rpkm_rnaseq", "rpkm_riboseq", "cds_length"]].copy()
        out.insert(0, "transcript_id_versioned", joined.index)
        out = out.rename(columns={"ensembl_tx_id": "transcript_id", "external_gene_id": "gene_symbol",
                                  "te": "endpoint_te"})
        out_path = OUT / f"cao_{cell}_endogenous_te.tsv.gz"
        out.to_csv(out_path, sep="\t", index=False, compression="gzip")
        stats["derived_file"] = out_path.name
        stats["derived_sha256"] = sha256(out_path)
        stats["derived_rows"] = len(out)
        report["cells"][cell] = stats
        print(f"[{cell}] rows={stats['rows']} after_filter={stats['rows_after_rpkm_filter']} "
              f"joined={stats['derived_rows']} uniq_tx={stats['unique_transcripts']} "
              f"te_med={stats['te_median']:.3f} len_med={stats['sequence_length_median']:.0f}")

    report["filters"] = {"min_rna_rpkm": MIN_RNA_RPKM, "min_riboseq_rpkm": MIN_RIBOSEQ_RPKM,
                         "source": "5UTR_Optimizer README run_pipeline examples"}
    (OUT / "cao_prep_audit.json").write_text(json.dumps(report, indent=1) + "\n")
    print("audit written:", OUT / "cao_prep_audit.json")


if __name__ == "__main__":
    sys.exit(main())
