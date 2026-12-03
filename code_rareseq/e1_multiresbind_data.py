"""Build source-cell multi-label tiles and match them to the frozen cross-cell E1 rows."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
import pysam


STRIDE = 2**32
NUCLEOTIDES = np.full(256, 4, dtype=np.uint8)
for channel, base in enumerate(b"ACTG"):
    NUCLEOTIDES[base] = channel
COMPLEMENT = np.array([2, 3, 0, 1, 4], dtype=np.uint8)
CELLS = ("HepG2", "K562")


class TileMap:
    def __init__(self, region_file):
        self.regions = pd.read_csv(
            region_file, sep="\t", usecols=["region_id", "chrom", "start", "end", "strand", "fold"]
        )
        self.by_strand = {}
        for key, group in self.regions.groupby(["chrom", "strand"]):
            group = group.sort_values("start")
            self.by_strand[key] = (group.start.to_numpy(), group.end.to_numpy(), group.index.to_numpy())
            if (group.start.to_numpy()[1:] < group.end.to_numpy()[:-1]).any():
                raise ValueError(f"Overlapping BASIC regions: {key}")

    def keys(self, points):
        result = np.full(len(points), -1, dtype=np.int64)
        for key, positions in points.reset_index(drop=True).groupby(["chrom", "strand"]).groups.items():
            if key not in self.by_strand:
                continue
            positions = np.asarray(positions)
            centers = points.center.to_numpy()[positions]
            starts, ends, regions = self.by_strand[key]
            index = np.searchsorted(starts, centers, side="right") - 1
            offset = (centers - starts[index]) // 50
            keep = (index >= 0) & (offset >= 0) & (starts[index] + (offset + 1) * 50 < ends[index])
            result[positions[keep]] = regions[index[keep]] * STRIDE + offset[keep]
        return result

    def describe(self, keys):
        table = self.regions.iloc[keys // STRIDE].reset_index(drop=True)
        table["tile_start"] = table.start + 50 * (keys % STRIDE)
        return table[["chrom", "strand", "tile_start", "region_id", "fold"]]


def read_labels(e0, mapper, rbps, cell, fold_by_id):
    coords, factors, counts = [], [], []
    for k, rbp in enumerate(rbps):
        name = rbp + "_" + cell
        points = pd.read_csv(
            e0 / f"windows/{name}.windows.tsv",
            sep="\t",
            usecols=["window_id", "chrom", "start", "strand"],
        )
        points["center"] = points.start + 50
        keys = mapper.keys(points)
        folds = fold_by_id.reindex(points.window_id)
        if folds.isna().any():
            raise ValueError(f"{name}: positive without frozen fold map")
        folds = folds.to_numpy()
        keep = (keys >= 0) & (folds >= 0)
        np.testing.assert_array_equal(mapper.regions.fold.to_numpy()[keys[keep] // STRIDE], folds[keep])
        accepted = np.unique(keys[keep])
        coords.append(accepted)
        factors.append(np.full(len(accepted), k, dtype=np.int16))
        counts.append(
            dict(
                source=name,
                raw=len(keys),
                unassigned_fold=int((folds < 0).sum()),
                outside_complete_tile=int(((keys < 0) & (folds >= 0)).sum()),
                usable_sites=int(keep.sum()),
                occupied_tiles=len(accepted),
            )
        )
    return np.concatenate(coords), np.concatenate(factors), counts


def test_rows(root, mapper):
    strict = root / "e1_tail_cross_cell_strict_20261204"
    sources = sorted(pd.read_csv(strict / "tasks.tsv", sep="\t").source.unique())
    rows = {}
    for source in sources:
        for fold in range(5):
            with np.load(strict / "rnafm" / f"{source}.f{fold}/retrieval.npz") as a:
                ids, y = a["test_id"], a["test_y"]
            with np.load(strict / "rinalmo" / f"{source}.f{fold}/retrieval.npz") as b:
                np.testing.assert_array_equal(ids, b["test_id"])
                np.testing.assert_array_equal(y, b["test_y"])
            chunks = pd.Series(ids).str.split("|", regex=False, expand=True)
            pts = pd.DataFrame(dict(chrom=chunks[1], center=chunks[2].astype(int), strand=chunks[3]))
            keys = mapper.keys(pts)
            kept = keys >= 0
            np.testing.assert_array_equal(
                mapper.regions.fold.to_numpy()[keys[kept] // STRIDE], np.full(kept.sum(), fold)
            )
            rows[source, fold] = (ids, y, keys)
    return rows


def features(table, genome, plus, minus):
    x = np.full((len(table), 150, 2), 4, dtype=np.uint8)
    spans = np.arange(150)
    valid = np.zeros(len(table), bool)
    for (chrom, strand), group in table.groupby(["chrom", "strand"]):
        if chrom not in genome.references:
            continue
        chrom_size = genome.get_reference_length(chrom)
        bw = plus if strand == "+" else minus
        intervals = bw.intervals(chrom) if chrom in bw.chroms() else None
        if intervals:
            starts, ends, values = map(np.asarray, zip(*intervals))
            if not np.isin(values, [0, 1, 2, 3, 4]).all():
                raise ValueError(f"Unexpected region codes in {chrom}")
            if bw.chroms(chrom) != chrom_size:
                raise ValueError(f"Annotation and GRCh38 lengths disagree: {chrom}")
        for i in range(0, len(group), 1024):
            batch = group.iloc[i : i + 1024]
            left = batch.tile_start.to_numpy() - 50
            keep = (left >= 0) & (left + 150 <= chrom_size)
            locs = batch.index.to_numpy()[keep]
            left = left[keep]
            if not len(left):
                continue
            dna = "".join(genome.fetch(chrom, int(j), int(j) + 150).upper() for j in left)
            nuc = NUCLEOTIDES[np.frombuffer(dna.encode("ascii"), dtype=np.uint8)].reshape(-1, 150)
            x[locs, :, 0] = nuc if strand == "+" else COMPLEMENT[nuc[:, ::-1]]
            valid[locs] = (nuc < 4).all(axis=1)
            if intervals:
                coords = left[:, None] + spans
                at = starts.searchsorted(coords, side="right") - 1
                annotate = np.where((at >= 0) & (coords < ends[at]), values[at], 4).astype(np.uint8)
                x[locs, :, 1] = annotate if strand == "+" else annotate[:, ::-1]
    return x, valid


def separated(table, reference, candidates):
    keep = np.ones(len(table), bool)
    for key, group in table.groupby(["chrom", "strand"]):
        idx = group.index.to_numpy()
        coords = group.tile_start.to_numpy()
        refs = np.sort(coords[reference[idx]])
        local = candidates[idx]
        if not local.any() or not len(refs):
            continue
        pts = coords[local]
        p = refs.searchsorted(pts)
        distance = np.minimum(
            np.abs(pts - refs[np.maximum(p - 1, 0)]), np.abs(pts - refs[np.minimum(p, len(refs) - 1)])
        )
        keep[idx[local]] = distance >= 150
    return keep


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("root", "e0", "genome", "annotations"):
        p.add_argument("--" + k, type=Path, required=True)
    args = p.parse_args()
    out = args.root / "e1_multiresbind_cross_cell_20261204"
    out.mkdir(exist_ok=True)
    mapper = TileMap(args.e0 / "splits/region_fold_map.id90.tsv")
    source_names = (args.e0 / "main_exps.txt").read_text().split()
    rbps = sorted({n.rsplit("_", 1)[0] for n in source_names})
    if len(rbps) != 73 or set(source_names) != {r + "_" + c for r in rbps for c in CELLS}:
        raise ValueError("Incomplete common RBP panel")
    (out / "rbps.txt").write_text("\n".join(rbps) + "\n")
    folds = (
        pd.read_csv(args.e0 / "neg/window_fold_map.tsv", sep="\t", usecols=["window_id", "fold"])
        .set_index("window_id", verify_integrity=True)
        .fold
    )
    slots, counts = {}, []
    for c in CELLS:
        coords, labels, cell_counts = read_labels(args.e0, mapper, rbps, c, folds)
        slots[c] = coords, labels
        counts.extend(cell_counts)
    del folds
    targets = test_rows(args.root, mapper)
    keys = np.unique(
        np.concatenate([v[0] for v in slots.values()] + [k[k >= 0] for _, _, k in targets.values()])
    )
    table = mapper.describe(keys)
    with pysam.FastaFile(str(args.genome)) as genome, pyBigWig.open(
        str(args.annotations / "rareseq-multi-resbind-plus.bw")
    ) as plus, pyBigWig.open(str(args.annotations / "rareseq-multi-resbind-minus.bw")) as minus:
        x, valid = features(table, genome, plus, minus)
    np.save(out / "inputs.npy", x)
    table.insert(0, "tile_key", keys)
    table["valid"] = valid
    table.to_csv(out / "tiles.tsv.gz", sep="\t", index=False)
    pd.DataFrame(counts).to_csv(out / "source_coverage.tsv", sep="\t", index=False)
    splits, overlap = [], []
    minus = (table.strand == "-").to_numpy()
    row_count = {
        "all": len(keys),
        "canonical": int(valid.sum()),
        "minus_canonical": int((minus & valid).sum()),
        "minus_annotation_reversed_changes": int(
            (minus & valid & (x[:, :, 1] != x[:, ::-1, 1]).any(axis=1)).sum()
        ),
    }
    for cell in CELLS:
        coords, labels = slots[cell]
        y = np.zeros((len(keys), len(rbps)), np.uint8)
        y[keys.searchsorted(coords), labels] = 1
        np.save(out / f"{cell}.labels.npy", y)
        active = valid & y.any(axis=1)
        for fold in range(5):
            va = (fold + 1) % 5
            train = active & ~table.fold.isin([fold, va]).to_numpy()
            raw_val = active & (table.fold.to_numpy() == va)
            val = raw_val & separated(table, train, raw_val)
            eval_ok = valid & (table.fold.to_numpy() == fold)
            eval_ok &= separated(table, train | val, eval_ok)
            np.savez(
                out / f"{cell}.f{fold}.splits.npz", train=np.flatnonzero(train), val=np.flatnonzero(val)
            )
            splits.append(
                dict(
                    source_cell=cell,
                    fold=fold,
                    train=int(train.sum()),
                    val=int(val.sum()),
                    val_overlap=int((raw_val & ~val).sum()),
                    multilabel_train=int((y[train].sum(1) > 1).sum()),
                    min_train_label=int(y[train].sum(0).min()),
                )
            )
            for (source, f), (ids, labels_test, target_keys) in targets.items():
                if f != fold or not source.endswith("_" + cell):
                    continue
                has = target_keys >= 0
                indices = np.zeros(len(ids), np.int64)
                indices[has] = keys.searchsorted(target_keys[has])
                use = has & eval_ok[indices]
                selected = np.flatnonzero(use)
                if len(np.unique(labels_test[use])) < 2:
                    raise ValueError(f"{source} f{f}: no evaluable contrast")
                np.savez_compressed(
                    out / f"{source}.f{f}.target.npz",
                    indices=indices[use],
                    rows=selected,
                    ids=ids[use],
                    y=labels_test[use],
                )
                pos = set(indices[use & (labels_test == 1)])
                neg = set(indices[use & (labels_test == 0)])
                overlap.append(
                    dict(
                        source=source,
                        fold=f,
                        original=len(ids),
                        outside_complete_tile=int((~has).sum()),
                        ambiguous=int((has & ~valid[indices]).sum()),
                        overlap=int((has & valid[indices] & ~use).sum()),
                        retained=len(selected),
                        positives=int(labels_test[use].sum()),
                        unique_tiles=len(pos | neg),
                        mixed_label_tiles=len(pos & neg),
                    )
                )
    pd.DataFrame(splits).to_csv(out / "source_splits.tsv", sep="\t", index=False)
    pd.DataFrame(overlap).to_csv(out / "target_coverage.tsv", sep="\t", index=False)
    if len(splits) != 10 or len(overlap) != 90:
        raise ValueError("Incomplete cross-cell panel")
    (out / "inputs.json").write_text(
        json.dumps(
            dict(
                status="passed",
                rbps=rbps,
                tiles=row_count,
                source_splits=len(splits),
                target_panels=len(overlap),
            ),
            indent=2,
        )
        + "\n"
    )
    print(row_count, flush=True)


if __name__ == "__main__":
    main()
