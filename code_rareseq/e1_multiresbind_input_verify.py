"""Cross-check sampled Multi-resBind tiles against bedtools peak overlaps and direct track reads."""

import argparse
import json
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
import pysam


def verify_sequence_disjointness(out, inputs):
    # Compare nucleotide bytes directly so that equal sequences at distinct loci count.
    raw = np.ascontiguousarray(inputs[:, :, 0])
    _, sequence = np.unique(raw.view("V150").ravel(), return_inverse=True)
    sequence = sequence.ravel()
    records = []
    for cell in ("HepG2", "K562"):
        for fold in range(5):
            with np.load(out / f"{cell}.f{fold}.splits.npz") as split:
                train = np.unique(sequence[split["train"]])
                val = sequence[split["val"]]
            source_seen = np.union1d(train, val)
            val_seen = int(np.isin(val, train).sum())
            for path in sorted(out.glob(f"*_{cell}.f{fold}.target.npz")):
                with np.load(path) as target:
                    test = sequence[target["indices"]]
                records.append(
                    dict(
                        source=path.name.split(".")[0],
                        source_cell=cell,
                        fold=fold,
                        val_rows=len(val),
                        val_seen=val_seen,
                        test_rows=len(test),
                        test_seen=int(np.isin(test, source_seen).sum()),
                    )
                )
    frame = pd.DataFrame(records)
    frame.to_csv(out / "exact_input_overlap.tsv", sep="\t", index=False)
    if len(frame) != 90 or frame[["val_seen", "test_seen"]].to_numpy().any():
        raise ValueError("Incomplete or overlapping source/target sequence panel")
    return dict(
        source_validation_rows=int(frame.drop_duplicates(["source_cell", "fold"]).val_rows.sum()),
        target_test_rows=int(frame.test_rows.sum()),
    )


def describe_supervision(root, out, names):
    strict = pd.read_csv(root / "e1_tail_cross_cell_strict_20261204/tasks.tsv", sep="\t")
    tasks = strict[["source", "rbp", "fold", "n_train_pos", "n_train_neg"]].drop_duplicates()
    records = []
    for cell in ("HepG2", "K562"):
        labels = np.load(out / f"{cell}.labels.npy", mmap_mode="r")
        for fold in range(5):
            with np.load(out / f"{cell}.f{fold}.splits.npz") as parts:
                train = parts["train"]
            counts = labels[train].sum(0)
            for row in tasks[(tasks.fold == fold) & tasks.source.str.endswith("_" + cell)].itertuples():
                positives = int(counts[names.index(row.rbp)])
                records.append(
                    dict(
                        source=row.source,
                        fold=fold,
                        head_positive_windows=row.n_train_pos,
                        head_negative_windows=row.n_train_neg,
                        multi_positive_tiles=positives,
                        multi_other_occupied_tiles=len(train) - positives,
                        other_72_target_positive_labels=int(counts.sum()) - positives,
                    )
                )
    frame = pd.DataFrame(records)
    if len(frame) != 90:
        raise ValueError("Incomplete training supervision comparison")
    frame.to_csv(out / "source_supervision.tsv", sep="\t", index=False)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("root", "e0", "genome", "annotations"):
        p.add_argument("--" + k, type=Path, required=True)
    a = p.parse_args()
    out = a.root / "e1_multiresbind_cross_cell_20261204"
    receipt = json.loads((out / "inputs.json").read_text())
    names = receipt["rbps"]
    tiles = pd.read_csv(out / "tiles.tsv.gz", sep="\t")
    x = np.load(out / "inputs.npy", mmap_mode="r")
    rng = np.random.default_rng(20261204)
    sampled = {}
    with tempfile.TemporaryDirectory() as tmp, pysam.FastaFile(str(a.genome)) as genome, pyBigWig.open(
        str(a.annotations / "rareseq-multi-resbind-plus.bw")
    ) as plus, pyBigWig.open(str(a.annotations / "rareseq-multi-resbind-minus.bw")) as minus:
        tmp = Path(tmp)
        with (tmp / "peaks.bed").open("w") as peaks:
            for cell in ("HepG2", "K562"):
                labels = np.load(out / f"{cell}.labels.npy", mmap_mode="r")
                picks = []
                for j, rbp in enumerate(names):
                    idx = np.flatnonzero(labels[:, j] & tiles.valid.to_numpy())
                    picks.extend(rng.choice(idx, size=2, replace=False))
                    pts = pd.read_csv(
                        a.e0 / f"windows/{rbp}_{cell}.windows.tsv",
                        sep="\t",
                        usecols=["chrom", "start", "strand"],
                    )
                    # Input verification uses interval intersection for all 73 labels independently.
                    for row in pts.itertuples():
                        center = row.start + 50
                        peaks.write(f"{row.chrom}\t{center}\t{center+1}\t{rbp}_{cell}\t0\t{row.strand}\n")
                sampled[cell] = np.unique(picks)
        indices = np.unique(np.concatenate(list(sampled.values())))
        with (tmp / "tiles.bed").open("w") as beds:
            for i in indices:
                row = tiles.iloc[i]
                l = int(row.tile_start)
                beds.write(f"{row.chrom}\t{l}\t{l+50}\t{i}\t0\t{row.strand}\n")
                seq = genome.fetch(row.chrom, l - 50, l + 100).upper()
                if row.strand == "-":
                    seq = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
                observed = "".join("ACTG"[k] for k in x[i, :, 0])
                if seq != observed:
                    raise ValueError(f"Stranded DNA mismatch at tile {i}")
                track = plus if row.strand == "+" else minus
                raw = (
                    track.values(row.chrom, l - 50, l + 100)
                    if row.chrom in track.chroms()
                    else np.full(150, np.nan)
                )
                reg = np.nan_to_num(raw, nan=4).astype(np.uint8)
                np.testing.assert_array_equal(x[i, :, 1], reg if row.strand == "+" else reg[::-1])
        links = subprocess.check_output(
            [
                "bedtools",
                "intersect",
                "-s",
                "-wa",
                "-wb",
                "-a",
                str(tmp / "tiles.bed"),
                "-b",
                str(tmp / "peaks.bed"),
            ],
            text=True,
        )
        truth = {}
        for line in links.splitlines():
            f = line.split("\t")
            protein, cell = f[9].rsplit("_", 1)
            truth.setdefault((int(f[3]), cell), set()).add(protein)
        counts = {}
        for cell, ids in sampled.items():
            labels = np.load(out / f"{cell}.labels.npy", mmap_mode="r")
            for i in ids:
                called = {r for r, v in zip(names, labels[i]) if v}
                if called != truth.get((i, cell), set()):
                    raise ValueError(
                        f"Published tile intersection disagrees with the label matrix: {cell} row {i}"
                    )
            counts[cell] = len(ids)
    describe_supervision(a.root, out, names)
    result = dict(
        status="passed",
        sources=counts,
        exact_sequence_disjointness=verify_sequence_disjointness(out, x),
        paired_bases_per_feature=len(indices) * 150,
        expected_membership_calls=sum(counts.values()) * len(names),
    )
    (out / "input_verification.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result, flush=True)


if __name__ == "__main__":
    main()
