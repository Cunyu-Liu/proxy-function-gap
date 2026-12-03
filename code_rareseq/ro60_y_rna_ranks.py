"""Rank the four named Y RNA loci among independently detected GM12878 Ro60 peaks in their source-unseen fold."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
import pysam
import torch
from scipy.stats import rankdata

from e1_cross_cell_checkpoints import score_checkpoint
from e1_frozen_baselines import embedding_rows, require_cuda
from e1_long_context_overlap import nearest_training_center
from e1_multiresbind_data import TileMap, features
from e5_multiresbind_external import multitask_scores
from e5_multiresbind_external_data import source_rows
from ecclip_ssb_evaluate import external_vectors

EXPERIMENT = "TROVE2_GM12878_detected_peaks"
CELLS = ("HepG2", "K562")
FOLD = 3


def inputs(root, e0, gm, out, genome):
    study = root / "e1_multiresbind_cross_cell_20261204"
    src = source_rows(e0, "TROVE2")
    x = pd.read_csv(gm / "strand_audit/peak_centers/GM12878/windows.tsv", sep="\t")
    x = x[x.strand.isin(("+", "-"))].copy()
    known = pd.read_csv(gm / "alu_coverage/canonical_y_rna.tsv", sep="\t")[["peak_id", "gene"]]
    x = x.merge(known, on="peak_id", how="left", validate="one_to_one")
    x["center"] = x.start + 50
    mapper = TileMap(e0 / "splits/region_fold_map.id90.tsv")
    keys = mapper.keys(x)
    x = x.loc[keys >= 0].reset_index(drop=True)
    tile = mapper.describe(keys[keys >= 0])
    x["tile_start"] = tile.tile_start
    x["fold"] = tile.fold
    if not x.loc[x.gene.notna(), "fold"].eq(FOLD).all() or x.gene.count() != 4:
        raise ValueError("Canonical loci do not share the specified complete held-out grid")
    keep = x.fold.eq(FOLD)
    tile = tile.loc[keep].reset_index(drop=True)
    x = x.loc[keep].reset_index(drop=True)
    anno = root / "external_benchmarks/multiresbind"
    with pysam.FastaFile(str(genome)) as fa, pyBigWig.open(
        str(anno / "rareseq-multi-resbind-plus.bw")
    ) as plus, pyBigWig.open(str(anno / "rareseq-multi-resbind-minus.bw")) as minus:
        raw, valid = features(tile, fa, plus, minus)
    offset = x.center.to_numpy() - x.tile_start.to_numpy()
    offset = np.where(x.strand == "+", offset, 49 - offset)
    bases = np.frombuffer(b"ACUGN", dtype="S1")[
        raw[np.arange(len(x))[:, None], offset[:, None] + np.arange(101), 0]
    ]
    np.testing.assert_array_equal(
        np.ascontiguousarray(bases).view("S101").ravel(), x.seq.to_numpy(dtype="S101")
    )
    tile_ref = pd.read_csv(
        study / "tiles.tsv.gz", sep="\t", usecols=["chrom", "strand", "tile_start"]
    ).rename(columns={"tile_start": "center"})
    tiles, windows, proximity = [], [], []
    loci = x[x.gene.notna()]
    for cell in CELLS:
        with np.load(study / f"{cell}.f{FOLD}.splits.npz") as a:
            tiles.extend([a["train"], a["val"]])
        with np.load(
            root / f"e1_tail_cross_cell_strict_20261204/rnafm/TROVE2_{cell}.f{FOLD}/retrieval.npz"
        ) as a:
            windows.extend([a["train_id"], a["val_id"]])
        cell_tiles = tile_ref.iloc[np.concatenate(tiles[-2:])]
        cell_windows = src.loc[np.concatenate(windows[-2:])]
        for strand in ("+", "-"):
            head_dist = nearest_training_center(loci.assign(strand=strand), cell_windows)
            tile_dist = nearest_training_center(
                loci.assign(strand=strand, center=loci.tile_start), cell_tiles
            )
            for gene, head, multi in zip(loci.gene, head_dist, tile_dist):
                proximity.append(
                    dict(
                        gene=gene,
                        source=cell,
                        reference_strand=strand,
                        nearest_head_center_bp=int(head),
                        nearest_multi_tile_bp=int(multi),
                    )
                )
    pd.DataFrame(proximity).to_csv(out / "source_proximity.tsv", sep="\t", index=False)
    idx = np.unique(np.concatenate(tiles))
    library = src.loc[np.unique(np.concatenate(windows))]
    seq150 = (
        np.ascontiguousarray(np.load(study / "inputs.npy", mmap_mode="r")[idx, :, 0])
        .view("V150")
        .ravel()
    )
    x["ambiguous150"] = ~valid
    x["overlap150"] = (
        nearest_training_center(tile.assign(center=tile.tile_start), tile_ref.iloc[idx]) < 150
    )
    x["exact150"] = np.isin(np.ascontiguousarray(raw[:, :, 0]).view("V150").ravel(), seq150)
    x["overlap101"] = nearest_training_center(x, library) < 101
    x["exact101"] = x.seq.isin(library.seq)
    x["retained"] = ~x[["ambiguous150", "overlap150", "exact150", "overlap101", "exact101"]].any(axis=1)
    x.to_csv(out / "candidate_coverage.tsv.gz", sep="\t", index=False)
    selected = x[x.retained]
    if not selected.gene.notna().any():
        raise ValueError("No independent published locus on this grid")
    # Physical rows can share an encoder sequence or a 50-nt tile; preserve peak identities and tied ranks.
    np.save(out / "inputs.npy", raw[x.retained.to_numpy()])
    selected[["window_id", "seq"]].to_csv(out / f"{EXPERIMENT}.windows.tsv", sep="\t", index=False)
    sent = (
        pd.read_csv(e0 / "neg/TROVE2_K562.negatives.tsv", sep="\t")
        .query("track=='neg2'")
        .drop_duplicates("window_id")
    )
    sent.iloc[np.linspace(0, len(sent) - 1, 12, dtype=int)][["window_id", "seq"]].to_csv(
        out / f"{EXPERIMENT}.negatives.tsv", sep="\t", index=False
    )
    (out / "embed_experiments.txt").write_text(EXPERIMENT + "\n")
    print("Eligible peaks and loci:", len(selected), selected.gene.notna().sum(), flush=True)


def score(root, out):
    device, hw = require_cuda()
    study = root / "e1_multiresbind_cross_cell_20261204"
    strict = root / "e1_tail_cross_cell_strict_20261204"
    peaks = (
        pd.read_csv(out / "candidate_coverage.tsv.gz", sep="\t").query("retained").reset_index(drop=True)
    )
    measured = rankdata(-peaks.geo_score, method="average")
    positive = pd.read_csv(out / f"{EXPERIMENT}.windows.tsv", sep="\t")
    source_check = pd.read_csv(out / f"{EXPERIMENT}.negatives.tsv", sep="\t")
    np.testing.assert_array_equal(peaks.window_id, positive.window_id)
    table = []
    loci = []

    def record(cell, model, seed, scores):
        if not np.isfinite(scores).all():
            raise ValueError("Non-finite candidate scores")
        ranks = rankdata(-scores, method="average")
        table.append(
            pd.DataFrame(
                dict(
                    peak_id=peaks.peak_id, source=cell, model=model, seed=seed, score=scores, rank=ranks
                )
            )
        )
        for i in np.flatnonzero(peaks.gene.notna()):
            expected = 1 + (scores > scores[i]).sum() + ((scores == scores[i]).sum() - 1) / 2
            np.testing.assert_equal(expected, ranks[i])
            loci.append(
                dict(
                    gene=peaks.gene[i],
                    source=cell,
                    model=model,
                    seed=seed,
                    rank=ranks[i],
                    candidates=len(scores),
                    deposited_score=peaks.geo_score[i],
                    deposited_score_rank=measured[i],
                )
            )

    seeds = range(3)
    codes = torch.cat([torch.eye(4, device=device), torch.full((1, 4), 0.25, device=device)])
    raw = torch.as_tensor(np.load(out / "inputs.npy"), device=device)
    labels = (study / "rbps.txt").read_text().split()
    for cell in CELLS:
        values = multitask_scores(
            study, raw, np.arange(len(raw)), cell, FOLD, seeds, labels.index("TROVE2"), codes
        )
        for seed, s in enumerate(values):
            record(cell, "Multi-resBind", seed, s)
    checks = {}
    for enc in ("rnafm", "rinalmo"):
        c = json.loads((strict / f"{enc}_full_config.json").read_text())
        bank = out / f"emb_{enc}"
        x = external_vectors(bank, positive, EXPERIMENT, "pos", c["model"])
        sentinel = external_vectors(bank, source_check, EXPERIMENT, "neg", c["model"])
        archived = embedding_rows(c["emb_dir"], c["model"], "TROVE2_K562", source_check.window_id)
        checks[enc] = float(
            np.min(
                (sentinel * archived).sum(1)
                / np.linalg.norm(sentinel, axis=1)
                / np.linalg.norm(archived, axis=1)
            )
        )
        if checks[enc] < 0.999:
            raise ValueError(f"Source encoder mismatch for {enc}")
        for cell in CELLS:
            name = "TROVE2_" + cell
            folder = strict / enc / f"{name}.f{FOLD}"
            with np.load(folder / "retrieval.npz") as r:
                val = embedding_rows(c["emb_dir"], c["model"], name, r["val_id"])
            task = dict(track="neg2", experiment=name, fold=FOLD, val_fold=4, train_folds=[0, 1, 2])
            for seed in seeds:
                replay, s = score_checkpoint(folder / f"s{seed}.pt", task, seed, val, x, device)
                with np.load(folder / f"s{seed}.npz") as old:
                    np.testing.assert_array_equal(replay, old["val"])
                record(cell, enc, seed, s)
    df = pd.DataFrame(loci)
    scores = pd.concat(table, ignore_index=True)
    if len(df) != peaks.gene.notna().sum() * 18 or len(scores) != len(peaks) * 18:
        raise ValueError("Incomplete score panel")
    df.to_csv(out / "locus_ranks.tsv", sep="\t", index=False)
    scores.to_csv(out / "scores.tsv.gz", sep="\t", index=False)
    archive = root / "e5/external_multiresbind_20261204/TROVE2"
    paired = (
        pd.read_csv(archive / "pairs.tsv.gz", sep="\t")
        .query("retained and fold==@FOLD")
        .set_index("pair_id")
    )
    lookup = peaks.set_index("window_id").peak_id
    concordance = []
    for cell in CELLS:
        for model in ("rnafm", "rinalmo", "Multi-resBind"):
            enc = "rnafm" if model == "Multi-resBind" else model
            tag = "multi" if model == "Multi-resBind" else "head"
            with np.load(archive / f"{enc}_TROVE2_{cell}.f{FOLD}.full.npz") as previous:
                ids = lookup.loc[paired.loc[previous["pair_id"], "positive_id"]].to_numpy()
                for seed in seeds:
                    current = (
                        scores.query("source==@cell and model==@model and seed==@seed")
                        .set_index("peak_id")
                        .loc[ids, "score"]
                        .to_numpy()
                    )
                    original = previous[tag][seed, : len(ids)]
                    concordance.append(
                        dict(
                            source=cell,
                            model=model,
                            seed=seed,
                            common_peaks=len(ids),
                            max_raw_difference=float(np.max(np.abs(current - original))),
                            pearson=float(np.corrcoef(current, original)[0, 1]),
                        )
                    )
    pd.DataFrame(concordance).to_csv(out / "shared_peak_replay.tsv", sep="\t", index=False)
    (out / "full.json").write_text(
        json.dumps(
            dict(
                status="passed",
                fold=FOLD,
                candidates=len(peaks),
                loci=int(peaks.gene.notna().sum()),
                encoder_cosines=checks,
                cuda=hw,
            ),
            indent=2,
        )
        + "\n"
    )
    print(df.groupby(["gene", "model"])["rank"].agg(["min", "median", "max"]).to_string(), flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--stage", choices=["inputs", "score"], required=True)
    p.add_argument("--e0", type=Path)
    p.add_argument("--genome", type=Path)
    a = p.parse_args()
    gm = a.root / "e5/ro60_iclip_2015"
    out = gm / "y_rna_ranks"
    out.mkdir(exist_ok=True)
    if a.stage == "inputs":
        inputs(a.root, a.e0, gm, out, a.genome)
    else:
        score(a.root, out)


if __name__ == "__main__":
    main()
