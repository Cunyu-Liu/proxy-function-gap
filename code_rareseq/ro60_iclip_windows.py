"""Reconstruct two Ro60 iCLIP peak totals and map stranded peak centers to GRCh38."""

import argparse
import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pysam


LOCI = ["chrom", "start", "end", "strand"]
BED = ["chrom", "start", "end", "id", "score", "strand"]
FILES = {"GM12878": ("GSM1863313", 2445), "K562": ("GSM1863314", 8273)}


def count_overlapping(query, reference, stranded):
    if stranded:
        query = query[query.strand.isin(["+", "-"])]
        reference = reference[reference.strand.isin(["+", "-"])]
    keys = ["chrom", "strand"] if stranded else ["chrom"]
    positions = {}
    for key, group in reference.groupby(keys):
        group = group.sort_values("start")
        positions[key] = group.start.to_numpy(), np.maximum.accumulate(group.end.to_numpy())
    covered = 0
    for key, group in query.groupby(keys):
        if key in positions:
            starts, ends = positions[key]
            idx = np.searchsorted(starts, group.end.to_numpy(), side="left") - 1
            covered += int(
                np.count_nonzero((idx >= 0) & (ends[np.maximum(0, idx)] > group.start.to_numpy()))
            )
    return covered


def convert(frame, kind, out, chain, executable):
    old = out / f"{kind}.hg19.bed"
    new = out / f"{kind}.hg38.bed"
    frame[BED].to_csv(old, sep="\t", header=False, index=False)
    subprocess.run([str(executable), "bed", str(chain), str(old), str(new)], check=True)
    result = pd.read_csv(new, sep="\t", names=BED)
    n = result.id.value_counts().reindex(frame.id, fill_value=0)
    stats = {kind + "_unmapped": int((n == 0).sum()), kind + "_multiple_rows": int((n > 1).sum())}
    return result[result.id.isin(n[n == 1].index)].set_index("id"), stats


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("input", "out", "chain", "crossmap", "genome"):
        p.add_argument("--" + key, type=Path, required=True)
    args = p.parse_args()
    all_peaks, summaries = {}, []
    with pysam.FastaFile(str(args.genome)) as genome:
        assembly_contigs = set(genome.references)
        for cell, (accession, expected) in FILES.items():
            directory = args.out / cell
            directory.mkdir(parents=True, exist_ok=True)
            path = args.input / f"{accession}_{cell}_peaks.bed.gz"
            raw = pd.read_csv(path, sep="\t").rename(columns={"chr": "chrom"})
            qualified = raw[raw.score >= 5]
            peaks = qualified.sort_values("score", ascending=False).drop_duplicates(LOCI)
            peaks = peaks.sort_values(LOCI).reset_index(drop=True)
            if len(peaks) != expected:
                raise ValueError(f"{cell}: reconstructed peak count differs from publication")
            peaks["id"] = [f"{accession}.{i}" for i in range(len(peaks))]
            all_peaks[cell] = peaks
            midpoint = (peaks.start + peaks.end) // 2
            point = peaks.assign(start=midpoint, end=midpoint + 1)
            interval, peaked = convert(peaks, "interval", directory, args.chain, args.crossmap)
            anchor, anchored = convert(point, "anchor", directory, args.chain, args.crossmap)
            combined = anchor.join(interval, how="inner", rsuffix="_interval")
            ok = (combined.chrom == combined.chrom_interval) & (
                combined.strand == combined.strand_interval
            )
            ok &= (combined.end - combined.start == 1) & (combined.start >= combined.start_interval)
            ok &= combined.end <= combined.end_interval
            kept = combined[ok].sort_values(["score", "start"], ascending=[False, True]).copy()
            unique = kept.drop_duplicates(LOCI)
            represented = unique[unique.chrom.isin(assembly_contigs)]
            windows = []
            for row in represented.itertuples():
                left, right = row.start - 50, row.start + 51
                seq = genome.fetch(row.chrom, max(0, left), right).upper()
                if len(seq) != 101 or set(seq) - set("ACGT"):
                    continue
                if row.strand == "-":
                    seq = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
                elif row.strand != "+":
                    # Keep the mapped coordinate for assay coverage, without assigning an RNA orientation.
                    seq = ""
                windows.append(
                    dict(
                        window_id=f"TROVE2_{cell}_iCLIP|{row.chrom}|{row.start}|{row.strand}",
                        chrom=row.chrom,
                        start=left,
                        end=right,
                        strand=row.strand,
                        seq=seq.replace("T", "U"),
                        peak_id=row.Index,
                        peak_start=row.start_interval,
                        peak_end=row.end_interval,
                        geo_score=row.score,
                    )
                )
            pd.DataFrame(windows).to_csv(directory / "windows.tsv", sep="\t", index=False)
            peaks[["id"] + LOCI + ["score"]].to_csv(
                directory / "unique_hg19_peaks.tsv", sep="\t", index=False
            )
            width = peaks.end - peaks.start
            summaries.append(
                dict(
                    cell=cell,
                    raw=len(raw),
                    qualifying_rows=len(qualified),
                    unique_peaks=len(peaks),
                    width_median=float(width.median()),
                    width_min=int(width.min()),
                    width_max=int(width.max()),
                    **peaked,
                    **anchored,
                    both_unique=len(combined),
                    center_interval_disagreement=int((~ok).sum()),
                    duplicate_center=len(kept) - len(unique),
                    absent_assembly_contig=len(unique) - len(represented),
                    unusable_101=len(represented) - len(windows),
                    usable=len(windows),
                    oriented=sum(bool(w["seq"]) for w in windows),
                    unspecified_strand=sum(not w["seq"] for w in windows),
                )
            )
    pd.DataFrame(summaries).to_csv(args.out / "summary.tsv", sep="\t", index=False)
    count = {
        key: count_overlapping(all_peaks["GM12878"], all_peaks["K562"], i)
        for key, i in (("stranded", True), ("unstranded", False))
    }
    (args.out / "overlap.json").write_text(
        json.dumps(
            dict(
                gm12878_intervals_touching_k562=count,
                published_shared=1465,
                definition="at least one shared hg19 base",
            ),
            indent=2,
        )
        + "\n"
    )
    print(pd.DataFrame(summaries).to_string(index=False), count, flush=True)


if __name__ == "__main__":
    main()
