"""Build 1:1 local-background panels for SUV3 (SUPV3L1) eCLIP, GSE301408 Ngn2/NK neurons.

Primary analysis: Ngn2 (iPSC-derived neurons, iPSC-diff.1). Secondary: NK
(transdifferentiated neurons, Tdiff.1). Author Skipper windows are hg38; every
window enters matching regardless of score. Positives are 101 nt centred on the
author window midpoint; negatives sit at +/-500/750/1000 nt on the same strand,
inside the same sole-active BASIC gene, with the same exonic status, outside
+/-300 nt of every author window (union of both conditions), and are used once.
chrM windows stay in the primary panel, flagged by is_chrm and mirrored into
separate chrM subset files; gene-match failures are recorded, never repaired.
Panel and matching audit only -- no scoring happens here.
"""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

from ecclip_ssb_windows import annotation, sequence
from ro60_iclip_background import interval_index, touches

FILES = {
    "SUV3_Ngn2_ecCLIP": (
        "GSE301408_SUV3_eCLIP_Ngn2-09-04-2025-14-53-49.reproducible_enriched_windows.tsv.gz",
        "primary",
    ),
    "SUV3_NK_ecCLIP": (
        "GSE301408_SUV3_eCLIP_NK-09-04-2025-14-53-49.reproducible_enriched_windows.tsv.gz",
        "secondary",
    ),
}
OFFSETS = [-1000, -750, -500, 500, 750, 1000]
SEED = 20261206
WIDTH = 101
EXCLUSION_NT = 300
ASSEMBLY = "hg38"


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_windows(path):
    raw = pd.read_csv(path, sep="\t")
    if raw.score.nunique() != 1 or raw.score.iloc[0] != 0:
        raise ValueError(f"{path}: expected the all-zero Skipper score column")
    if not raw.strand.isin(["+", "-"]).all():
        raise ValueError(f"{path}: unexpected strand values")
    if raw.duplicated(["chrom", "start", "end", "strand"]).any():
        raise ValueError(f"{path}: duplicate author windows")
    raw["center"] = (raw.start + raw.end) // 2
    raw["width"] = raw.end - raw.start
    if raw.duplicated(["chrom", "strand", "center"]).any():
        raise ValueError(f"{path}: duplicate author window centres")
    return raw


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("downloads", "ref", "fasta", "out"):
        p.add_argument("--" + key, type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    sources = {name: load_windows(args.downloads / fname) for name, (fname, _) in FILES.items()}
    # One exclusion set for both panels: no negative may sit near any author SUV3
    # window from either neuronal system (strand-specific, as in ro60_iclip_background).
    union = pd.concat(sources.values(), ignore_index=True)
    exclusion = interval_index(union)

    tx = pd.read_csv(args.ref / "transcripts.tsv", sep="\t").query("basic == 1")
    ids = sorted(tx.gene_id.unique())
    codes = {g: i for i, g in enumerate(ids)}
    names = tx.drop_duplicates("gene_id").set_index("gene_id").gene_name.to_dict()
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

    audits = {}
    with pysam.FastaFile(str(args.fasta)) as fasta:
        for experiment, (fname, role) in FILES.items():
            raw = sources[experiment]
            positive = raw.sort_values(["chrom", "strand", "center", "name"])
            rng = np.random.default_rng(SEED)
            excluded = {}
            paired_pos, paired_neg, used = [], [], set()
            offset_use, candidate_total = Counter(), 0
            for row in positive.itertuples():
                chrom, strand, center = row.chrom, row.strand, int(row.center)
                key = (chrom, strand)
                if chrom not in fasta.references:
                    excluded[row.name] = "contig_absent"
                    continue
                pos_seq = sequence(fasta, chrom, center, strand)
                if pos_seq is None:
                    excluded[row.name] = "positive_window_unusable"
                    continue
                if key not in genes:
                    excluded[row.name] = "no_unique_basic_gene"
                    continue
                boundaries, labels = genes[key]

                def gene(c):
                    return labels[boundaries.searchsorted(c, side="right") - 1]

                g = gene(center)
                if g < 0:
                    excluded[row.name] = "no_unique_basic_gene"
                    continue
                exonic = bool(touches(exon_index, key, center, center + 1))
                candidates = []
                for delta in OFFSETS:
                    c = center + delta
                    if c < 50 or (key, c) in used or g != gene(c):
                        continue
                    if bool(touches(exon_index, key, c, c + 1)) != exonic or touches(
                        exclusion, key, c - WIDTH // 2 - EXCLUSION_NT, c + WIDTH // 2 + 1 + EXCLUSION_NT
                    ):
                        continue
                    seq = sequence(fasta, chrom, c, strand)
                    if seq is not None:
                        candidates.append((c, seq, delta))
                if not candidates:
                    excluded[row.name] = "no_eligible_local_background"
                    continue
                candidate_total += len(candidates)
                c, neg_seq, delta = candidates[int(rng.integers(len(candidates)))]
                used.add((key, c))
                offset_use[delta] += 1
                shared = dict(
                    pair_id=len(paired_pos),
                    gene=ids[g],
                    gene_name=names[ids[g]],
                    exonic=exonic,
                    chrom=chrom,
                    strand=strand,
                    is_chrm=chrom == "chrM",
                )
                paired_pos.append(
                    dict(
                        **shared,
                        window_id=f"{experiment}|{chrom}|{center}|{strand}",
                        start=center - WIDTH // 2,
                        end=center + WIDTH // 2 + 1,
                        seq=pos_seq,
                        author_name=int(row.name),
                        author_start=int(row.start),
                        author_end=int(row.end),
                        author_width=int(row.width),
                        author_gene_name=row.gene_name,
                        author_feature_type_top=row.feature_type_top,
                    )
                )
                paired_neg.append(
                    dict(
                        **shared,
                        window_id=f"{experiment}|{chrom}|{c}|{strand}|local",
                        start=c - WIDTH // 2,
                        end=c + WIDTH // 2 + 1,
                        seq=neg_seq,
                        offset=delta,
                    )
                )
            pos, neg = pd.DataFrame(paired_pos), pd.DataFrame(paired_neg)
            counts = Counter(excluded.values())
            if len(pos) + sum(counts.values()) != len(positive):
                raise ValueError(f"{experiment}: inconsistent matching accounting")
            if not pos.empty and (not pos.window_id.is_unique or not neg.window_id.is_unique):
                raise ValueError(f"{experiment}: reused window ids")
            if not pos.empty and (pos.seq.str.len() != WIDTH).any():
                raise ValueError(f"{experiment}: non-101nt positive sequence")
            if not neg.empty and (neg.seq.str.len() != WIDTH).any():
                raise ValueError(f"{experiment}: non-101nt negative sequence")

            membership = positive[["name", "chrom", "start", "end", "strand", "center", "gene_name"]].copy()
            membership["reason"] = membership.name.map(excluded).fillna("matched")
            membership.to_csv(args.out / f"{experiment}.peak_matching.tsv", sep="\t", index=False)
            pos.to_csv(args.out / f"{experiment}.windows.tsv", sep="\t", index=False)
            neg.to_csv(args.out / f"{experiment}.negatives.tsv", sep="\t", index=False)
            for suffix, frame in (("windows", pos), ("negatives", neg)):
                subset = frame[frame.is_chrm] if not frame.empty else frame
                subset.to_csv(args.out / f"{experiment}.chrM.{suffix}.tsv", sep="\t", index=False)

            cm = membership[membership.chrom == "chrM"]
            concordant = (
                int(pos.apply(lambda r: r.gene_name in str(r.author_gene_name).split(":"), axis=1).sum())
                if not pos.empty
                else 0
            )
            audit = dict(
                experiment=experiment,
                role=role,
                source_file=fname,
                source_sha256=sha256(args.downloads / fname),
                assembly=ASSEMBLY,
                width=WIDTH,
                offsets=OFFSETS,
                exclusion_nt=EXCLUSION_NT,
                exclusion_scope="union of Ngn2 and NK author windows, strand-specific",
                seed=SEED,
                n_author_windows=len(positive),
                matched_pairs=len(pos),
                genes=int(pos.gene.nunique()) if not pos.empty else 0,
                exonic_pairs=int(pos.exonic.sum()) if not pos.empty else 0,
                author_gene_name_concordant=concordant,
                candidate_total=candidate_total,
                offset_use={str(k): v for k, v in sorted(offset_use.items())},
                loss=dict(counts),
                chrM=dict(
                    author_windows=len(cm),
                    matched_pairs=int(pos.is_chrm.sum()) if not pos.empty else 0,
                    excluded=int((cm.reason != "matched").sum()),
                    loss=dict(Counter(cm.reason[cm.reason != "matched"])),
                ),
            )
            (args.out / f"{experiment}.matching.json").write_text(json.dumps(audit, indent=2) + "\n")
            audits[experiment] = audit
            print(json.dumps(audit), flush=True)

    combined = dict(
        design="primary=SUV3_Ngn2_ecCLIP (iPSC-diff.1), secondary=SUV3_NK_ecCLIP (Tdiff.1); no scoring in this step",
        label_mapping={
            "Ngn2": "iPSC-derived neurons, rtTA-Ngn2 (GSM9082638/GSM9082639 IP replicates)",
            "NK": "transdifferentiated neurons cultured in NK medium (GSM9082618/GSM9082619 IP replicates)",
        },
        reference="GENCODE v42 BASIC, hg38.fa",
        inputs={name: sha256(args.downloads / fname) for name, (fname, _) in FILES.items()},
        experiments=audits,
    )
    (args.out / "matching.json").write_text(json.dumps(combined, indent=2) + "\n")


if __name__ == "__main__":
    main()