"""Pair GM12878 Ro60 iCLIP peaks with local, strand- and annotation-matched background."""

import argparse
import json
import subprocess
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

from ecclip_ssb_windows import annotation, sequence
from ro60_iclip_windows import BED


EXTERNAL = "TROVE2_GM12878_iCLIP"


def interval_index(rows):
    result = {}
    for key, part in rows.groupby(["chrom", "strand"]):
        part = part.sort_values("start")
        result[key] = part.start.to_numpy(), np.maximum.accumulate(part.end.to_numpy())
    return result


def touches(index, key, start, end):
    if key not in index:
        return False
    starts, ends = index[key]
    i = np.searchsorted(starts, end, side="left") - 1
    return i >= 0 and ends[i] > start


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("centers", "raw", "chain", "crossmap", "ref", "fasta", "out"):
        p.add_argument("--" + k, required=True, type=Path)
    p.add_argument("--offsets", type=int, nargs="+", default=[-1000, -750, -500, 500, 750, 1000])
    p.add_argument("--seed", type=int, default=20261204)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    positive = pd.read_csv(args.centers, sep="\t").sort_values(["chrom", "strand", "start"])
    raw = pd.read_csv(args.raw, sep="\t").rename(columns={"chr": "chrom"})
    raw["id"] = np.arange(len(raw))
    bed = args.out / "all_peaks.hg19.bed"
    target = args.out / "all_peaks.hg38.bed"
    raw[BED].to_csv(bed, sep="\t", header=False, index=False)
    subprocess.run([str(args.crossmap), "bed", str(args.chain), str(bed), str(target)], check=True)
    lifted = pd.read_csv(target, sep="\t", names=BED)
    exclusion = interval_index(lifted)
    tx = pd.read_csv(args.ref / "transcripts.tsv", sep="\t").query("basic == 1")
    ids = sorted(tx.gene_id.unique())
    codes = {g: i for i, g in enumerate(ids)}
    genes = {key: annotation(part, codes) for key, part in tx.groupby(["chrom", "strand"])}
    exons = pd.read_csv(
        args.ref / "exons.bed",
        sep="\t",
        names=["chrom", "start", "end", "transcript", "score", "strand"],
    )
    exon_index = interval_index(
        exons[exons.transcript.isin(tx.transcript_id)].drop_duplicates(
            ["chrom", "strand", "start", "end"]
        )
    )
    del exons
    excluded = {}
    paired_pos, paired_neg, used = [], [], set()
    rng = np.random.default_rng(args.seed)
    with pysam.FastaFile(str(args.fasta)) as fasta:
        for row in positive.itertuples():
            chrom, strand, center = row.chrom, row.strand, row.start + 50
            if strand not in ("+", "-"):
                excluded[row.window_id] = "unspecified_strand"
                continue
            key = (chrom, strand)
            if key not in genes:
                excluded[row.window_id] = "no_unique_basic_gene"
                continue
            boundaries, labels = genes[key]

            def gene(c):
                return labels[boundaries.searchsorted(c, side="right") - 1]

            g = gene(center)
            if g < 0:
                excluded[row.window_id] = "no_unique_basic_gene"
                continue
            exonic = bool(touches(exon_index, key, center, center + 1))
            candidates = []
            for delta in args.offsets:
                c = center + delta
                if c < 50 or (key, c) in used or g != gene(c):
                    continue
                if bool(touches(exon_index, key, c, c + 1)) != exonic or touches(
                    exclusion, key, c - 350, c + 351
                ):
                    continue
                seq = sequence(fasta, chrom, c, strand)
                if seq is not None:
                    candidates.append((c, seq))
            if not candidates:
                excluded[row.window_id] = "no_eligible_local_background"
                continue
            c, neg_seq = candidates[int(rng.integers(len(candidates)))]
            used.add((key, c))
            shared = dict(
                pair_id=len(paired_pos), gene=ids[g], exonic=exonic, chrom=chrom, strand=strand
            )
            paired_pos.append(
                dict(
                    **shared, window_id=row.window_id, start=row.start, end=row.end, seq=row.seq, len=101
                )
            )
            paired_neg.append(
                dict(
                    **shared,
                    window_id=f"{EXTERNAL}|{chrom}|{c}|{strand}|local",
                    start=c - 50,
                    end=c + 51,
                    seq=neg_seq,
                    len=101,
                )
            )
    counts = Counter(excluded.values())
    membership = positive[["window_id", "peak_id", "geo_score"]].copy()
    membership["reason"] = membership.window_id.map(excluded).fillna("matched")
    membership.to_csv(args.out / "peak_matching.tsv", sep="\t", index=False)
    pos, neg = pd.DataFrame(paired_pos), pd.DataFrame(paired_neg)
    if len(pos) + sum(counts.values()) != len(positive) or not neg.window_id.is_unique:
        raise ValueError("Inconsistent matched GM12878 panel")
    pos.to_csv(args.out / f"{EXTERNAL}.windows.tsv", sep="\t", index=False)
    neg.to_csv(args.out / f"{EXTERNAL}.negatives.tsv", sep="\t", index=False)
    report = dict(
        usable_peaks=len(positive),
        matched_pairs=len(pos),
        genes=int(pos.gene.nunique()),
        exonic_pairs=int(pos.exonic.sum()),
        all_excluded_source_peaks=len(raw),
        source_peaks_with_lifted_interval=int(lifted.id.nunique()),
        loss=dict(counts),
        offsets=list(args.offsets),
        exclusion_bp=300,
        seed=args.seed,
    )
    (args.out / "matching.json").write_text(json.dumps(report, indent=2) + "\n")
    print(report, flush=True)


if __name__ == "__main__":
    main()
