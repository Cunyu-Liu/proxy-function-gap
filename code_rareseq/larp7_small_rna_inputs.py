"""Map count-table C/D snoRNAs to a held-out midpoint for a whole-RNA enrichment test."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

EXPERIMENT = "LARP7_HEK293_snoRNA_RIP"


def counts(workbook, out):
    data = pd.read_excel(workbook, sheet_name="counts")
    if list(data.columns[1:]) != ["Input-HEK", "LARP7-IP-HEK"]:
        raise ValueError("Expected the deposited HEK input and endogenous LARP7 IP columns")
    data.columns = ["name", "input_reads", "ip_reads"]
    subset = data[data.name.str.startswith("SNORD", na=False)].copy()
    if subset.name.duplicated().any() or subset[["input_reads", "ip_reads"]].isna().any().any():
        raise ValueError("The measured snoRNAs require unique names and both counts")
    subset["log_enrichment"] = np.log2((subset.ip_reads + 0.5) / (subset.input_reads + 0.5))
    subset.to_csv(out / "counts.tsv", sep="\t", index=False)


def inputs(root, out, e0, ref, rbp="LARP7", experiment=EXPERIMENT, accession="GSE126592", quarter=2):
    import pyBigWig
    import pysam
    from e1_long_context_overlap import nearest_training_center
    from e1_multiresbind_data import TileMap, features
    from e5_multiresbind_external_data import source_rows
    from ecclip_ssb_windows import sequence

    work = root / "e1_multiresbind_cross_cell_20261204"
    data = pd.read_csv(out / "counts.tsv", sep="\t")
    data["reason"] = np.where(data.input_reads >= 10, "unmapped_name", "low_input")
    annotation = pd.read_csv(ref / "gencode_v42_parsed/transcripts.tsv", sep="\t")
    spans = annotation.query("transcript_type == 'snoRNA'")[
        ["gene_name", "gene_id", "chrom", "strand", "start", "end"]
    ].drop_duplicates()
    multiple = spans.gene_name.duplicated(keep=False)
    data.loc[data.name.isin(spans.loc[multiple, "gene_name"]) & (data.input_reads >= 10), "reason"] = (
        "multiple_loci_or_spans"
    )
    loci = data[data.input_reads >= 10].merge(
        spans[~multiple], left_on="name", right_on="gene_name", validate="one_to_one"
    )
    loci["length"] = loci.end - loci.start
    loci["center"] = loci.start + (loci.length - 1) * quarter // 4
    mapper = TileMap(e0 / "splits/region_fold_map.id90.tsv")
    keys = mapper.keys(loci)
    data.loc[data.name.isin(loci.name), "reason"] = "outside_heldout_grid"
    loci = loci[keys >= 0].reset_index(drop=True)
    tile = mapper.describe(keys[keys >= 0])
    held = tile.fold >= 0
    loci, tile = [f.loc[held].reset_index(drop=True) for f in (loci, tile)]
    loci["fold"], loci["tile_start"] = tile.fold, tile.tile_start
    anno = root / "external_benchmarks/multiresbind"
    with pysam.FastaFile(str(ref / "genome/hg38.fa")) as genome, pyBigWig.open(
        str(anno / "rareseq-multi-resbind-plus.bw")
    ) as plus, pyBigWig.open(str(anno / "rareseq-multi-resbind-minus.bw")) as minus:
        raw, valid = features(tile, genome, plus, minus)
        loci["seq"] = [sequence(genome, r.chrom, r.center, r.strand) for r in loci.itertuples()]
    offset = (loci.center - loci.tile_start).to_numpy()
    offset = np.where(loci.strand == "+", offset, 49 - offset)
    bases = np.frombuffer(b"ACUGN", dtype="S1")[
        raw[np.arange(len(raw))[:, None], offset[:, None] + np.arange(101), 0]
    ]
    np.testing.assert_array_equal(
        np.ascontiguousarray(bases[valid]).view("S101").ravel(),
        loci.loc[valid, "seq"].to_numpy(dtype="S101"),
    )
    loci["tile"] = np.arange(len(loci))
    loci["window_id"] = [
        f"{experiment}|{r.chrom}|{r.center}|{r.strand}|{r.name}" for r in loci.itertuples()
    ]
    corpus = source_rows(e0, rbp)
    allt = pd.read_csv(work / "tiles.tsv.gz", sep="\t", usecols=["chrom", "strand", "tile_start"]).rename(
        columns={"tile_start": "center"}
    )
    allseq = np.ascontiguousarray(np.load(work / "inputs.npy", mmap_mode="r")[:, :, 0]).view("V150").ravel()
    testseq = np.ascontiguousarray(raw[:, :, 0]).view("V150").ravel()
    loci["ambiguous_input"] = ~valid | loci.seq.isna()
    for f, group in loci.groupby("fold"):
        tiles, windows = [], []
        for cell in ("HepG2", "K562"):
            with np.load(work / f"{cell}.f{f}.splits.npz") as sp:
                tiles.extend([sp["train"], sp["val"]])
            with np.load(
                root / f"e1_tail_cross_cell_strict_20261204/rnafm/{rbp}_{cell}.f{f}/retrieval.npz"
            ) as lib:
                windows.extend([lib["train_id"], lib["val_id"]])
        ix = np.unique(np.concatenate(tiles))
        lib = corpus.loc[np.unique(np.concatenate(windows))]
        loci.loc[group.index, "overlap150"] = (
            nearest_training_center(group.assign(center=group.tile_start), allt.iloc[ix]) < 150
        )
        loci.loc[group.index, "exact150"] = np.isin(testseq[group.index], allseq[ix])
        loci.loc[group.index, "overlap101"] = nearest_training_center(group, lib) < 101
        loci.loc[group.index, "exact101"] = group.seq.isin(lib.seq)
    flags = ["ambiguous_input", "overlap150", "exact150", "overlap101", "exact101"]
    loci["reason"] = [";".join(k for k in flags if row[k]) or "retained" for _, row in loci.iterrows()]
    listed = loci.set_index("name")
    data = data.set_index("name")
    data.loc[listed.index, "reason"] = listed.reason
    for col in ("chrom", "strand", "start", "end", "center", "length", "fold", "tile_start"):
        data[col] = listed[col]
    data.to_csv(out / "coverage.tsv", sep="\t")
    keep = loci[loci.reason == "retained"].reset_index(drop=True)
    if keep.empty:
        raise ValueError("No eligible external RNA on the held-out grid")
    np.save(out / "inputs.npy", raw[keep.tile])
    keep["tile"] = np.arange(len(keep))
    keep.to_csv(out / "candidates.tsv", sep="\t", index=False)
    keep[["window_id", "seq"]].to_csv(out / f"{experiment}.windows.tsv", sep="\t", index=False)
    sentinel = (
        pd.read_csv(e0 / f"neg/{rbp}_K562.negatives.tsv", sep="\t", usecols=["window_id", "seq", "track"])
        .query("track=='neg2'")
        .drop_duplicates("window_id")
    )
    sentinel.iloc[np.linspace(0, len(sentinel) - 1, 12, dtype=int)][["window_id", "seq"]].to_csv(
        out / f"{experiment}.negatives.tsv", sep="\t", index=False
    )
    (out / "embed_experiments.txt").write_text(experiment + "\n")
    receipt = dict(
        status="passed",
        source=accession,
        named=len(data),
        eligible=len(keep),
        folds=keep.fold.value_counts().sort_index().to_dict(),
        reasons=data.reason.value_counts().to_dict(),
    )
    (out / "inputs.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(receipt)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage", choices=["counts", "inputs"], required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--workbook", type=Path)
    p.add_argument("--root", type=Path)
    p.add_argument("--e0", type=Path)
    p.add_argument("--ref", type=Path)
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    if args.stage == "counts":
        counts(args.workbook, args.out)
    else:
        inputs(args.root, args.out, args.e0, args.ref)


if __name__ == "__main__":
    main()
