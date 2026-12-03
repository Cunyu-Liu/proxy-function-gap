"""Match HeLa FASTKD4 HITS-CLIP counts to source-unseen human mitochondrial assay tiles."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

EXPERIMENT = "TBRG4_HeLa_mito"
LIBRARIES = ["HA_1", "HA_2", "HA_3", "FASTKD4_1", "FASTKD4_2", "FASTKD4_3"]
MT_LENGTH = 16569
# NCBI Gene 4556, NC_012920.1:14674..14742 complement (1-based inclusive).
MT_TE = (14673, 14742)


def counts(workbook, out):
    from openpyxl import load_workbook

    book = load_workbook(workbook, read_only=True, data_only=True)
    frames = []
    for sheet, strand in (("fwd counts", "-"), ("rev counts", "+")):
        rows = iter(book[sheet].values)
        if list(next(rows)) != ["position", *LIBRARIES]:
            raise ValueError("Unexpected library order")
        tab = pd.DataFrame(rows, columns=["position", *LIBRARIES])
        outside = tab.position > MT_LENGTH
        if len(tab[outside]) and (
            tab.loc[outside, "position"].tolist() != [MT_LENGTH + 1]
            or not tab.loc[outside, LIBRARIES].isna().all().all()
        ):
            raise ValueError("A measured position lies outside NC_012920.1")
        tab = tab.loc[~outside].copy()
        np.testing.assert_array_equal(tab.position, np.arange(1, MT_LENGTH + 1))
        numeric = tab[LIBRARIES].fillna(0).to_numpy()
        assert np.all(numeric >= 0) and np.array_equal(numeric, numeric.astype(np.int64))
        frame = pd.DataFrame(numeric.astype(np.int64), columns=LIBRARIES)
        frame.insert(0, "pos0", tab.position.to_numpy() - 1)
        frame.insert(0, "strand", strand)
        frames.append(frame)
    book.close()
    table = pd.concat(frames, ignore_index=True)
    # In Fig. 5A the upper (MT-TE, complement) signal peaks near 350/480/250 in the IPs.
    peak = table[table.pos0.between(MT_TE[0], MT_TE[1] - 1)].groupby("strand")[LIBRARIES[3:]].max()
    if not (peak.loc["-"] > peak.loc["+"]).all():
        raise ValueError("Count-sheet orientation disagrees with Fig. 5A")
    table.to_csv(out / "coverage.tsv.gz", sep="\t", index=False)
    print(peak.to_string(), flush=True)


def inputs(root, e0, genome_path, out):
    import pysam
    import pyBigWig
    from e1_long_context_overlap import nearest_training_center
    from e1_multiresbind_data import TileMap, STRIDE, features
    from e5_multiresbind_external_data import source_rows

    work = root / "e1_multiresbind_cross_cell_20261204"
    mapper = TileMap(e0 / "splits/region_fold_map.id90.tsv")
    regs = mapper.regions.query("chrom=='chrM' and fold>=0")
    keys = np.concatenate([i * STRIDE + np.arange((r.end - r.start - 1) // 50) for i, r in regs.iterrows()])
    t = mapper.describe(keys)
    t["center"] = t.tile_start + 24
    np.testing.assert_array_equal(mapper.keys(t), keys)
    anno = root / "external_benchmarks/multiresbind"
    with pysam.FastaFile(str(genome_path)) as genome, pyBigWig.open(
        str(anno / "rareseq-multi-resbind-plus.bw")
    ) as plus, pyBigWig.open(str(anno / "rareseq-multi-resbind-minus.bw")) as minus:
        assert genome.get_reference_length("chrM") == MT_LENGTH
        raw, valid = features(t, genome, plus, minus)
        direct = []
        for r in t.itertuples():
            s = genome.fetch("chrM", r.center - 50, r.center + 51).upper()
            if r.strand == "-":
                s = s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            direct.append(s.replace("T", "U"))
    t["ambiguous150"] = ~valid
    decoded = np.frombuffer(b"ACUGN", dtype="S1")[raw[:, :, 0]]
    offsets = np.where(t.strand == "+", 24, 25)
    seqs = (
        np.ascontiguousarray(decoded[np.arange(len(t))[:, None], offsets[:, None] + np.arange(101)])
        .view("S101")
        .ravel()
    )
    np.testing.assert_array_equal(seqs, np.asarray(direct, dtype="S101"))
    t["seq"] = direct
    t["tile"] = np.arange(len(t))
    t["mt_te"] = (t.strand == "-") & (t.tile_start < MT_TE[1]) & (t.tile_start + 50 > MT_TE[0])
    t["mt_te_bases"] = np.where(
        t.mt_te, np.minimum(t.tile_start + 50, MT_TE[1]) - np.maximum(t.tile_start, MT_TE[0]), 0
    )
    t["window_id"] = [f"{EXPERIMENT}|chrM|{r.center}|{r.strand}" for r in t.itertuples()]
    cov = pd.read_csv(out / "coverage.tsv.gz", sep="\t")
    totals = cov[LIBRARIES].sum().to_numpy()
    data = np.empty((len(t), 6), dtype=np.int64)
    for strand, g in t.groupby("strand"):
        counts = cov[cov.strand == strand].sort_values("pos0")[LIBRARIES].to_numpy()
        pos = g.tile_start.to_numpy()[:, None] + np.arange(50)
        data[g.index] = counts[pos].sum(axis=1)
    t[LIBRARIES] = data
    cpm = 1e6 * data / totals / 50
    t["ip_minus_ha_cpm_per_base"] = cpm[:, 3:].mean(1) - cpm[:, :3].mean(1)
    refseq = np.ascontiguousarray(np.load(work / "inputs.npy", mmap_mode="r")[:, :, 0]).view("V150").ravel()
    testseq = np.ascontiguousarray(raw[:, :, 0]).view("V150").ravel()
    all_tiles = pd.read_csv(
        work / "tiles.tsv.gz", sep="\t", usecols=["chrom", "strand", "tile_start"]
    ).rename(columns={"tile_start": "center"})
    corpus = source_rows(e0, "TBRG4")
    flags = ["overlap150", "exact150", "overlap101", "exact101"]
    for field in flags:
        t[field] = False
    for f, g in t.groupby("fold"):
        pools, windows = [], []
        for cell in ("HepG2", "K562"):
            with np.load(work / f"{cell}.f{f}.splits.npz") as sp:
                pools.extend([sp["train"], sp["val"]])
            with np.load(
                root / "e1_tail_cross_cell_strict_20261204/rnafm" / f"TBRG4_{cell}.f{f}" / "retrieval.npz"
            ) as h:
                windows.extend([h["train_id"], h["val_id"]])
        refs = np.unique(np.concatenate(pools))
        old = corpus.loc[np.unique(np.concatenate(windows))]
        t.loc[g.index, "overlap150"] = (
            nearest_training_center(
                g.assign(center=g.tile_start), all_tiles.iloc[refs].query("chrom=='chrM'")
            )
            < 150
        )
        t.loc[g.index, "exact150"] = np.isin(testseq[g.index], refseq[refs])
        t.loc[g.index, "overlap101"] = nearest_training_center(g, old[old.chrom == "chrM"]) < 101
        t.loc[g.index, "exact101"] = g.seq.isin(old.seq)
    t["retained"] = valid & ~t[flags].any(axis=1)
    t.to_csv(out / "tiles.tsv.gz", sep="\t", index=False)
    np.save(out / "inputs.npy", raw)
    kept = t[t.retained]
    kept[["window_id", "seq"]].to_csv(out / f"{EXPERIMENT}.windows.tsv", sep="\t", index=False)
    # The negative input file contains known source sequences only for encoder replay.
    sentinel = (
        pd.read_csv(e0 / "neg/TBRG4_K562.negatives.tsv", sep="\t", usecols=["window_id", "seq", "track"])
        .query("track=='neg2'")
        .drop_duplicates("window_id")
    )
    sentinel.iloc[np.linspace(0, len(sentinel) - 1, 12, dtype=int)][["window_id", "seq"]].to_csv(
        out / f"{EXPERIMENT}.negatives.tsv", sep="\t", index=False
    )
    (out / "embed_experiments.txt").write_text(EXPERIMENT + "\n")
    summary = (
        t.groupby(["fold", "strand"])
        .agg(tiles=("tile", "size"), retained=("retained", "sum"), mt_te=("mt_te", "sum"))
        .reset_index()
    )
    summary.to_csv(out / "fold_coverage.tsv", sep="\t", index=False)
    receipt = dict(
        status="passed",
        grid_tiles=len(t),
        retained=len(kept),
        ambiguous150=int((~valid).sum()),
        overlap_losses={k: int(t[k].sum()) for k in flags},
        mt_te_grid=int(t.mt_te.sum()),
        mt_te_kept=int(kept.mt_te.sum()),
        mt_te_covered_nt=int(kept.mt_te_bases.sum()),
        mt_te_length=MT_TE[1] - MT_TE[0],
        region_channels=np.unique(raw[:, :, 1]).tolist(),
        library_coverage_sums=dict(zip(LIBRARIES, totals.tolist())),
    )
    (out / "inputs.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(receipt, summary.to_string(index=False), flush=True)


def overlap_count(coords, starts, width):
    if not len(starts):
        return None
    return int((np.abs(coords[:, None] - starts) < width).any(axis=1).sum())


def source_exposure(root):
    out = root / "e5/fastkd4_hela_20261204"
    multi = root / "e1_multiresbind_cross_cell_20261204"
    heads = root / "e1_tail_cross_cell_strict_20261204/rnafm"
    strata = pd.read_csv(out / "fold_coverage.tsv", sep="\t")
    sites = pd.read_csv(multi / "tiles.tsv.gz", sep="\t", usecols=["chrom", "strand", "tile_start"])
    locus = pd.read_csv(out / "tiles.tsv.gz", sep="\t").query("mt_te and retained")
    target = (multi / "rbps.txt").read_text().split().index("TBRG4")
    rows = []
    for cell in ("HepG2", "K562"):
        labels = np.load(multi / f"{cell}.labels.npy", mmap_mode="r")
        for fold in sorted(strata.fold.unique()):
            with np.load(heads / f"TBRG4_{cell}.f{fold}/retrieval.npz") as head, np.load(
                multi / f"{cell}.f{fold}.splits.npz"
            ) as split:
                for part in ("train", "val"):
                    ids = pd.Series(head[part + "_id"]).str.split("|", regex=False, expand=True)
                    y = head[part + "_y"].astype(bool)
                    indices = split[part]
                    source_sites = sites.iloc[indices]
                    for strand in ("+", "-"):
                        head_mito = (ids[1].eq("chrM") & ids[3].eq(strand)).to_numpy()
                        multi_mito = (
                            source_sites.chrom.eq("chrM") & source_sites.strand.eq(strand)
                        ).to_numpy()
                        locus_tiles = locus.loc[locus.fold.eq(fold), "tile_start"].to_numpy()
                        for model, totals, occupied, overlaps in (
                            (
                                "frozen_head",
                                int(head_mito.sum()),
                                int(y[head_mito].sum()),
                                overlap_count(
                                    ids.loc[head_mito, 2].to_numpy(dtype=int), locus_tiles + 24, 101
                                ),
                            ),
                            (
                                "Multi-resBind",
                                int(multi_mito.sum()),
                                int(labels[indices[multi_mito], target].sum()),
                                overlap_count(
                                    source_sites.loc[multi_mito, "tile_start"].to_numpy(), locus_tiles, 150
                                ),
                            ),
                        ):
                            rows.append(
                                dict(
                                    source=cell,
                                    fold=fold,
                                    split=part,
                                    strand=strand,
                                    model=model,
                                    mitochondrial_rows=totals,
                                    tbrg4_positive=occupied,
                                    other_reference=totals - occupied,
                                    overlap_with_scored_locus_input=overlaps,
                                )
                            )
    table = pd.DataFrame(rows)
    table.to_csv(out / "source_mitochondrial_exposure.tsv", sep="\t", index=False)
    print(table.query("fold==0 and split=='train'").to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="stage", required=True)
    conv = sub.add_parser("counts")
    conv.add_argument("--workbook", required=True, type=Path)
    conv.add_argument("--out", required=True, type=Path)
    init = sub.add_parser("inputs")
    for key in ("root", "e0", "genome"):
        init.add_argument("--" + key, required=True, type=Path)
    exp = sub.add_parser("source-exposure")
    exp.add_argument("--root", required=True, type=Path)
    a = p.parse_args()
    if a.stage == "counts":
        a.out.mkdir(parents=True, exist_ok=True)
        counts(a.workbook, a.out)
    elif a.stage == "source-exposure":
        source_exposure(a.root)
    else:
        out = a.root / "e5/fastkd4_hela_20261204"
        inputs(a.root, a.e0, a.genome, out)
