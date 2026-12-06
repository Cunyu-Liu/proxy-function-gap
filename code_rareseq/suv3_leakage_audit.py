"""Pre-scoring leakage gate (C5) for the SUV3 GSE301408 panels.

Source exposure = SUPV3L1_{K562,HepG2} windows that enter train or val in any
fold of the strict3train protocol (fold >= 0): positives plus neg1c-track
negatives (primary gate); neg2/neg1f negatives define a stricter sensitivity
gate reported separately. An external pair is excluded when EITHER member has
(i) an exactly identical 101 nt sequence or (ii) a same-chromosome same-strand
physical overlap (>= 1 bp; for equal 101 nt windows equivalent to centre
distance < 101 nt) with any source exposure window. Outputs per-pair flags and
source-exposure / chrM / novel-gene slices. Audit only -- no scoring.
"""

import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

from ecclip_ssb_windows import annotation
from suv3_ecclip_background import FILES

SOURCE_CELLS = ["K562", "HepG2"]
SOURCE_RBP = "SUPV3L1"
PRIMARY_TRACK = "neg1c"
WIDTH = 101
G1 = {"SUV3_Ngn2_ecCLIP": (400, 150), "SUV3_NK_ecCLIP": (120, 60)}


def load_source(e0):
    fold_map = pd.read_csv(e0 / "neg" / "window_fold_map.tsv", sep="\t", usecols=["window_id", "fold"])
    fold_by_wid = dict(zip(fold_map.window_id, fold_map.fold))
    parts = []
    universe = {}
    for cell in SOURCE_CELLS:
        exp = f"{SOURCE_RBP}_{cell}"
        pos = pd.read_csv(e0 / "windows" / f"{exp}.windows.tsv", sep="\t")
        pos["fold"] = pos.window_id.map(fold_by_wid.get)
        if pos.fold.isna().any():
            raise ValueError(f"{exp}: positive windows missing frozen fold assignment")
        pos["label"], pos["track"] = "pos", "pos"
        neg = pd.read_csv(e0 / "neg" / f"{exp}.negatives.tsv", sep="\t")
        neg["label"] = "neg"
        both = pd.concat([pos, neg], ignore_index=True)
        if (both.end - both.start != WIDTH).any() or (both.seq.str.len() != WIDTH).any():
            raise ValueError(f"{exp}: source windows are not 101 nt")
        if not both.strand.isin(["+", "-"]).all():
            raise ValueError(f"{exp}: source strand values")
        universe[exp] = dict(
            positives=len(pos),
            positives_fold_minus1=int((pos.fold == -1).sum()),
            negatives_by_track={t: int(((neg.track == t) & (neg.fold >= 0)).sum()) for t in sorted(neg.track.unique())},
            negatives_fold_minus1=int((neg.fold == -1).sum()),
        )
        parts.append(both.assign(source_cell=cell, experiment=exp))
    source = pd.concat(parts, ignore_index=True)
    exposed = source[source.fold >= 0].copy()
    return source, exposed, universe


def annotate_genes(frame, tx):
    ids = sorted(tx.gene_id.unique())
    codes = {g: i for i, g in enumerate(ids)}
    names = tx.drop_duplicates("gene_id").set_index("gene_id").gene_name.to_dict()
    groups = {key: annotation(part, codes) for key, part in tx.groupby(["chrom", "strand"])}
    genes, gene_names = [], []
    for row in frame.itertuples():
        key = (row.chrom, row.strand)
        g = -1
        if key in groups:
            boundaries, labels = groups[key]
            g = int(labels[boundaries.searchsorted(row.start + WIDTH // 2, side="right") - 1])
        genes.append(ids[g] if g >= 0 else "")
        gene_names.append(names[ids[g]] if g >= 0 else "")
    return genes, gene_names


class ExposureIndex:
    def __init__(self, frame):
        self.exact = defaultdict(list)
        self.intervals = {}
        for row in frame.itertuples():
            self.exact[row.seq].append(row.Index)
        for key, part in frame.groupby(["chrom", "strand"]):
            part = part.sort_values("start")
            self.intervals[key] = (part.start.to_numpy(), part.end.to_numpy(), part.index.to_numpy())
        self.frame = frame

    def hits(self, chrom, strand, start, end, seq):
        exact = self.exact.get(seq, [])
        overlap = []
        key = (chrom, strand)
        if key in self.intervals:
            starts, ends, idx = self.intervals[key]
            lo = np.searchsorted(starts, end, side="left")
            cand = np.arange(lo)
            cand = cand[ends[cand] > start]
            overlap = idx[cand].tolist()
        return exact, overlap


def member_hits(index, row):
    exact, overlap = index.hits(row.chrom, row.strand, row.start, row.end, row.seq)
    return exact, overlap


def describe(frame, idxs):
    if not idxs:
        return "", "", "", 0
    rows = frame.loc[sorted(set(idxs))]
    cells = ";".join(sorted(rows.source_cell.unique()))
    labels = ";".join(sorted(rows.label.unique()))
    tracks = ";".join(sorted(rows.track.unique()))
    return cells, labels, tracks, len(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("panel", "e0", "ref", "out"):
        p.add_argument("--" + key, type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    source, exposed, universe = load_source(args.e0)
    tx = pd.read_csv(args.ref / "transcripts.tsv", sep="\t").query("basic == 1")
    pos_exposed = exposed[exposed.label == "pos"]
    genes, gene_names = annotate_genes(pos_exposed, tx)
    pos_exposed = pos_exposed.assign(gene=genes, gene_name=gene_names)
    source_gene_set = set(g for g in genes if g)
    pos_exposed[["window_id", "experiment", "source_cell", "chrom", "start", "end", "strand", "fold", "gene", "gene_name"]].to_csv(
        args.out / "source_positive_genes.tsv", sep="\t", index=False)

    primary = exposed[(exposed.label == "pos") | (exposed.track == PRIMARY_TRACK)]
    primary_index = ExposureIndex(primary)
    strict_index = ExposureIndex(exposed)

    # chrM source exposure table (train/val rows, per cell x strand x label x track)
    chrm_src = exposed[exposed.chrom == "chrM"]
    chrm_table = (
        chrm_src.groupby(["source_cell", "strand", "label", "track"]).size()
        .rename("n_windows").reset_index()
    )
    chrm_table.to_csv(args.out / "source_chrM_exposure.tsv", sep="\t", index=False)

    exposure_rows, audits = [], {}
    for experiment in FILES:
        pos = pd.read_csv(args.panel / f"{experiment}.windows.tsv", sep="\t")
        neg = pd.read_csv(args.panel / f"{experiment}.negatives.tsv", sep="\t")
        merged = pos.merge(neg, on="pair_id", suffixes=("_p", "_n"))
        if len(merged) != len(pos) or len(pos) != len(neg):
            raise ValueError(f"{experiment}: panel is not 1:1")
        pos_by_pair = pos.set_index("pair_id")
        neg_by_pair = neg.set_index("pair_id")
        records = []
        for pair_id in pos_by_pair.index:
            prow, nrow = pos_by_pair.loc[pair_id], neg_by_pair.loc[pair_id]
            pe, po = member_hits(primary_index, prow)
            ne, no = member_hits(primary_index, nrow)
            se, so = member_hits(strict_index, prow)
            sne, sno = member_hits(strict_index, nrow)
            hit_idxs = pe + po + ne + no
            cells, labels, tracks, n_src = describe(primary, hit_idxs)
            exact_n, overlap_n = len(pe) + len(ne), len(po) + len(no)
            excluded = bool(hit_idxs)
            strict_excluded = bool(se + so + sne + sno)
            if excluded:
                kinds = []
                if exact_n:
                    kinds.append("exact101")
                if overlap_n:
                    kinds.append("overlap101")
                members = []
                if pe or po:
                    members.append("positive")
                if ne or no:
                    members.append("negative")
                reason = "+".join(kinds) + ":" + "+".join(members)
            else:
                reason = "clean"
            records.append(dict(
                experiment=experiment, pair_id=int(pair_id), gene=prow.gene, gene_name=prow.gene_name,
                is_chrm=bool(prow.is_chrm), exonic=bool(prow.exonic),
                pos_window_id=prow.window_id, neg_window_id=nrow.window_id,
                pos_exact_n=len(pe), pos_overlap_n=len(po), neg_exact_n=len(ne), neg_overlap_n=len(no),
                n_source_windows_hit=n_src, hit_source_cells=cells, hit_source_labels=labels,
                hit_source_tracks=tracks, excluded=excluded,
                excluded_strict_all_tracks=strict_excluded,
                novel_gene=prow.gene not in source_gene_set, reason=reason,
            ))
            for member, exact, overlap in (("positive", pe, po), ("negative", ne, no)):
                for hit_type, idxs in (("exact101", exact), ("overlap101", overlap)):
                    for s in primary.loc[sorted(set(idxs))].itertuples():
                        exposure_rows.append(dict(
                            experiment=experiment, member=member, hit_type=hit_type,
                            source_cell=s.source_cell, source_label=s.label, source_track=s.track,
                            source_window_id=s.window_id, pair_id=int(pair_id),
                        ))
        frame = pd.DataFrame(records)
        frame.to_csv(args.out / f"{experiment}.leakage.tsv", sep="\t", index=False)
        retained = frame[~frame.excluded]
        retained[["pair_id"]].to_csv(args.out / f"{experiment}.retained_pairs.tsv", sep="\t", index=False)

        def slice_stats(sub):
            return dict(
                n_pairs=len(sub), n_genes=int(sub.gene.nunique()) if len(sub) else 0,
                n_exonic=int(sub.exonic.sum()) if len(sub) else 0,
            )

        exact_only = int(((frame.pos_exact_n + frame.neg_exact_n > 0) & (frame.pos_overlap_n + frame.neg_overlap_n == 0)).sum())
        overlap_only = int(((frame.pos_exact_n + frame.neg_exact_n == 0) & (frame.pos_overlap_n + frame.neg_overlap_n > 0)).sum())
        both = int(((frame.pos_exact_n + frame.neg_exact_n > 0) & (frame.pos_overlap_n + frame.neg_overlap_n > 0)).sum())
        pos_hit = int(((frame.pos_exact_n + frame.pos_overlap_n) > 0).sum())
        neg_hit = int(((frame.neg_exact_n + frame.neg_overlap_n) > 0).sum())
        genes_all = set(frame.gene)
        genes_p = set(retained.gene)
        novel = frame[frame.novel_gene]
        novel_p = retained[retained.novel_gene]
        chrm = frame[frame.is_chrm]
        min_pairs, min_genes = G1[experiment]
        audit = dict(
            experiment=experiment,
            n_pairs_input=len(frame),
            excluded_primary=int(frame.excluded.sum()),
            exclusion_breakdown=dict(exact101_only=exact_only, overlap101_only=overlap_only, both=both,
                                     positive_member_hit=pos_hit, negative_member_hit=neg_hit),
            retained_P=slice_stats(retained),
            excluded_strict_all_tracks=int(frame.excluded_strict_all_tracks.sum()),
            retained_strict_all_tracks=int((~frame.excluded_strict_all_tracks).sum()),
            gene_overlap_descriptive=dict(
                source_positive_genes=len(source_gene_set),
                panel_genes=len(genes_all),
                panel_genes_in_source=len(genes_all & source_gene_set),
                retained_genes_in_source=len(genes_p & source_gene_set),
            ),
            slices=dict(
                chrM=dict(input=slice_stats(chrm), retained=slice_stats(chrm[~chrm.excluded]),
                          excluded=int(chrm.excluded.sum())),
                novel_gene=dict(input=slice_stats(novel), retained=slice_stats(novel_p),
                                excluded=int(novel.excluded.sum())),
            ),
            G1_gate=dict(min_pairs=min_pairs, min_genes=min_genes,
                         passed=bool(len(retained) >= min_pairs and retained.gene.nunique() >= min_genes)),
        )
        if len(frame) != len(retained) + int(frame.excluded.sum()):
            raise ValueError(f"{experiment}: leakage accounting inconsistent")
        (args.out / f"{experiment}.leakage.json").write_text(json.dumps(audit, indent=2) + "\n")
        audits[experiment] = audit
        print(json.dumps(audit), flush=True)

    exp_frame = pd.DataFrame(exposure_rows, columns=[
        "experiment", "member", "hit_type", "source_cell", "source_label", "source_track",
        "source_window_id", "pair_id"])
    exp_frame.to_csv(args.out / "source_exposure_hits.tsv", sep="\t", index=False)
    summary = (
        exp_frame.groupby(["experiment", "member", "hit_type", "source_cell", "source_label", "source_track"])
        .agg(n_hit_rows=("pair_id", "size"), n_pairs=("pair_id", "nunique"),
             n_source_windows=("source_window_id", "nunique"))
        .reset_index()
    )
    summary.to_csv(args.out / "source_exposure.tsv", sep="\t", index=False)
    combined = dict(
        design="C5 pre-scoring leakage gate; primary exposure = SUPV3L1_{K562,HepG2} fold>=0 positives + neg1c negatives "
               "(union of train+val over folds 0..4); strict sensitivity adds neg2/neg1f; whole-pair exclusion; no scoring",
        source_universe=universe,
        source_primary_windows=len(primary),
        source_strict_windows=len(exposed),
        source_positive_gene_set_size=len(source_gene_set),
        experiments=audits,
    )
    (args.out / "leakage.json").write_text(json.dumps(combined, indent=2) + "\n")


if __name__ == "__main__":
    main()