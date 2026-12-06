"""Independently replay every matching constraint of the SUV3 GSE301408 panels.

Reads the emitted windows/negatives/peak_matching tables plus the author files
and the hg38 reference, re-derives sequences, gene labels, exonic status and the
author-peak exclusion, and writes verification.json. Audit only, no scoring.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

from ecclip_ssb_windows import annotation, sequence
from ro60_iclip_background import interval_index, touches
from suv3_ecclip_background import EXCLUSION_NT, FILES, OFFSETS, WIDTH


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("downloads", "ref", "fasta", "panel"):
        p.add_argument("--" + key, type=Path, required=True)
    args = p.parse_args()

    raws = {name: pd.read_csv(args.downloads / fname, sep="\t") for name, (fname, _) in FILES.items()}
    union = pd.concat(raws.values(), ignore_index=True)
    exclusion = interval_index(union)
    tx = pd.read_csv(args.ref / "transcripts.tsv", sep="\t").query("basic == 1")
    ids = sorted(tx.gene_id.unique())
    codes = {g: i for i, g in enumerate(ids)}
    genes = {key: annotation(part, codes) for key, part in tx.groupby(["chrom", "strand"])}
    exons = pd.read_csv(
        args.ref / "exons.bed", sep="\t",
        names=["chrom", "start", "end", "transcript", "score", "strand"],
    )
    exon_index = interval_index(
        exons[exons.transcript.isin(tx.transcript_id)].drop_duplicates(["chrom", "strand", "start", "end"])
    )

    report = {}
    with pysam.FastaFile(str(args.fasta)) as fasta:
        for experiment in FILES:
            pos = pd.read_csv(args.panel / f"{experiment}.windows.tsv", sep="\t")
            neg = pd.read_csv(args.panel / f"{experiment}.negatives.tsv", sep="\t")
            member = pd.read_csv(args.panel / f"{experiment}.peak_matching.tsv", sep="\t")
            raw = raws[experiment]
            checks = {}
            checks["accounting"] = bool(
                len(pos) + int((member.reason != "matched").sum()) == len(raw)
                and set(member.name) == set(raw.name)
            )
            checks["pair_one_to_one"] = bool(
                pos.pair_id.is_unique and neg.pair_id.is_unique
                and set(pos.pair_id) == set(neg.pair_id) and len(pos) == len(neg)
            )
            merged = pos.merge(neg, on="pair_id", suffixes=("_p", "_n"))
            checks["pair_shared_fields"] = bool(
                (merged.gene_p == merged.gene_n).all()
                and (merged.chrom_p == merged.chrom_n).all()
                and (merged.strand_p == merged.strand_n).all()
                and (merged.exonic_p == merged.exonic_n).all()
                and (merged.is_chrm_p == merged.is_chrm_n).all()
            )
            checks["window_ids_unique"] = bool(pos.window_id.is_unique and neg.window_id.is_unique)
            checks["negative_centres_unique"] = bool(
                not neg.duplicated(["chrom", "strand", "start"]).any()
            )
            offsets_ok, gene_ok, exon_ok, excl_ok, seq_ok = True, True, True, True, True
            for r in merged.itertuples():
                cp, cn = r.start_p + WIDTH // 2, r.start_n + WIDTH // 2
                key = (r.chrom_p, r.strand_p)
                offsets_ok &= (cn - cp) in OFFSETS
                boundaries, labels = genes[key]
                gp = labels[boundaries.searchsorted(cp, side="right") - 1]
                gn = labels[boundaries.searchsorted(cn, side="right") - 1]
                gene_ok &= gp >= 0 and gp == gn and ids[gp] == r.gene_p
                ep = bool(touches(exon_index, key, cp, cp + 1))
                en = bool(touches(exon_index, key, cn, cn + 1))
                exon_ok &= ep == en == bool(r.exonic_p)
                excl_ok &= not touches(
                    exclusion, key, cn - WIDTH // 2 - EXCLUSION_NT, cn + WIDTH // 2 + 1 + EXCLUSION_NT
                )
                seq_ok &= sequence(fasta, r.chrom_p, cp, r.strand_p) == r.seq_p
                seq_ok &= sequence(fasta, r.chrom_n, cn, r.strand_n) == r.seq_n
            checks["offsets_in_preregistered_set"] = bool(offsets_ok)
            checks["same_unique_basic_gene"] = bool(gene_ok)
            checks["same_exonic_status"] = bool(exon_ok)
            checks["outside_author_peak_exclusion"] = bool(excl_ok)
            checks["sequences_match_hg38"] = bool(seq_ok)
            checks["width_101"] = bool(
                (pos.end - pos.start == WIDTH).all() and (neg.end - neg.start == WIDTH).all()
                and (pos.seq.str.len() == WIDTH).all() and (neg.seq.str.len() == WIDTH).all()
            )
            checks["chrm_flag_and_subset"] = bool(
                (pos.is_chrm == (pos.chrom == "chrM")).all()
                and (neg.is_chrm == (neg.chrom == "chrM")).all()
            )
            for suffix, frame in (("windows", pos), ("negatives", neg)):
                try:
                    subset = pd.read_csv(args.panel / f"{experiment}.chrM.{suffix}.tsv", sep="\t")
                except pd.errors.EmptyDataError:
                    subset = pd.DataFrame()
                checks["chrm_flag_and_subset"] &= len(subset) == int(frame.is_chrm.sum())
            checks["no_score_filter"] = bool(len(member) == len(raw))
            report[experiment] = dict(
                all_pass=all(checks.values()),
                checks=checks,
                n_pairs=len(pos),
                n_chrm_pairs=int(pos.is_chrm.sum()),
            )
    out = args.panel / "verification.json"
    out.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2), flush=True)
    if not all(r["all_pass"] for r in report.values()):
        raise SystemExit("SUV3 panel verification failed")


if __name__ == "__main__":
    main()