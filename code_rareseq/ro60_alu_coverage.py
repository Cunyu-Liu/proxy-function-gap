"""Describe Alu and canonical Y RNA coverage after matching GM12878 Ro60 peaks.

Use rmsk.txt.gz and refGene.txt.gz from the UCSC goldenPath/hg19/database directory.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def annotate_positions(peaks, rmsk):
    # UCSC hg19 rmsk.txt columns follow rmsk.sql. Both inputs use BED coordinates.
    use = [5, 6, 7, 9, 11, 12]
    blocks = []
    for chunk in pd.read_csv(rmsk, sep="\t", header=None, usecols=use, chunksize=300_000):
        alu = chunk[(chunk[11] == "SINE") & (chunk[12] == "Alu")]
        blocks.append(alu[[5, 6, 7, 9]])
    regions = pd.concat(blocks, ignore_index=True)
    if not len(regions):
        raise ValueError("No SINE/Alu records in the supplied UCSC annotation")
    hits = pd.DataFrame(False, index=peaks.index, columns=["sense", "antisense"])
    for (chrom, strand), seg in regions.groupby([5, 9]):
        query = peaks[(peaks.chrom == chrom) & peaks.strand.isin(["+", "-"])]
        pos = query.center.to_numpy()
        # Difference in cumulative starts and ends gives interval coverage at each peak midpoint.
        coverage = np.searchsorted(np.sort(seg[6]), pos, side="right") - np.searchsorted(
            np.sort(seg[7]), pos, side="right"
        )
        for name, overlap in (("sense", query.strand == strand), ("antisense", query.strand != strand)):
            hits.loc[query.index[overlap], name] = coverage[overlap] > 0
    return np.select(
        [~peaks.strand.isin(["+", "-"]), hits.sense & hits.antisense, hits.antisense, hits.sense],
        ["unspecified_strand", "both", "antisense", "sense"],
        default="outside_Alu",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("e5", "rmsk", "refgene", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    assay = args.e5 / "ro60_iclip_2015"
    centers = assay / "peak_centers" / "GM12878"
    read = lambda path: pd.read_csv(path, sep="\t")
    peaks = read(centers / "unique_hg19_peaks.tsv").rename(columns={"id": "peak_id"})
    windows = read(centers / "windows.tsv")[["peak_id", "window_id", "geo_score"]]
    matched = read(assay / "gm_matched" / "TROVE2_GM12878_iCLIP.windows.tsv")
    pairs = read(args.e5 / "external_multiresbind_20261204" / "TROVE2" / "pairs.tsv.gz")
    if not matched.window_id.is_unique or set(matched.window_id) != set(pairs.positive_id):
        raise ValueError("Paired strict evaluation refers to a different set of GM12878 peaks")
    peaks = peaks.merge(windows, how="left", validate="one_to_one", on="peak_id")
    peaks["usable"] = peaks.window_id.notna()
    np.testing.assert_array_equal(peaks.loc[peaks.usable, "score"], peaks.loc[peaks.usable, "geo_score"])
    peaks["matched"] = peaks.window_id.isin(matched.window_id)
    peaks["held_out"] = peaks.window_id.isin(pairs.loc[pairs.retained, "positive_id"])
    if [int(peaks[c].sum()) for c in ("usable", "matched", "held_out")] != [
        len(windows),
        len(matched),
        int(pairs.retained.sum()),
    ]:
        raise ValueError("A peak was lost while joining the original and eligible windows")
    peaks["center"] = (peaks.start + peaks.end) // 2
    peaks["alu_orientation"] = annotate_positions(peaks, args.rmsk)
    args.out.mkdir(parents=True, exist_ok=True)
    # Four named RefSeq transcripts in the native hg19 assembly, with pseudogenes excluded.
    ref = pd.read_csv(args.refgene, sep="\t", header=None, usecols=[1, 2, 3, 4, 5, 12])
    named = {"RNY1", "RNY3", "RNY4", "RNY5"}
    ref = ref[ref[12].isin(named)].drop_duplicates([2, 3, 4, 5, 12])
    if set(ref[12]) != named or len(ref) != 4:
        raise ValueError("Expected one canonical hg19 transcript locus per Y RNA")
    loci = []
    for accession, chrom, strand, start, end, gene in ref.itertuples(index=False, name=None):
        hit = peaks[
            (peaks.chrom == chrom) & (peaks.strand == strand) & (peaks.start < end) & (peaks.end > start)
        ]
        for row in hit.itertuples():
            loci.append(
                dict(
                    gene=gene,
                    accession=accession,
                    chrom=chrom,
                    strand=strand,
                    transcript_start=start,
                    transcript_end=end,
                    peak_id=row.peak_id,
                    score=row.score,
                    center_in_transcript=start <= row.center < end,
                    usable=row.usable,
                    matched=row.matched,
                    held_out=row.held_out,
                )
            )
    pd.DataFrame(loci).to_csv(args.out / "canonical_y_rna.tsv", sep="\t", index=False)
    peaks.drop(columns="geo_score").to_csv(args.out / "peak_membership.tsv.gz", sep="\t", index=False)
    records = []
    for group, frame in [("all", peaks), *list(peaks.groupby("alu_orientation"))]:
        for label, selected in [("deposited", frame)] + [
            (c, frame[frame[c]]) for c in ("usable", "matched", "held_out")
        ]:
            n = len(selected)
            quartiles = selected.score.quantile([0.25, 0.5, 0.75]).to_numpy()
            records.append(
                dict(
                    orientation=group,
                    stage=label,
                    peaks=n,
                    score_q25=quartiles[0],
                    score_median=quartiles[1],
                    score_q75=quartiles[2],
                )
            )
    pd.DataFrame(records).to_csv(args.out / "coverage.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
