"""Assign external pairs (SSB, TROVE2, SUPV3L1) to unseen, common source-model folds.

--rbps selects a subset of ASSAYS; the default (SSB TROVE2) reproduces the legacy
run exactly. Non-default selections write suffixed receipts (inputs_<rbps>.json,
fold_coverage_<rbps>.tsv) so the legacy receipts are never rewritten.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
import pysam

from e1_long_context_overlap import nearest_training_center
from e1_multiresbind_data import CELLS, TileMap, features

ASSAYS = {
    "SSB": ("ecclip_panel/ssb_matched", "SSB_HEK293T_ecCLIP"),
    "TROVE2": ("ro60_iclip_2015/gm_matched", "TROVE2_GM12878_iCLIP"),
    "SUPV3L1": ("suv3_gse301408/multiresbind_ngn2", "SUV3_Ngn2_ecCLIP"),
}
DEFAULT_RBPS = ("SSB", "TROVE2")


def source_rows(e0, rbp):
    tables = []
    for cell in CELLS:
        name = rbp + "_" + cell
        for sub, suffix in (("windows", "windows"), ("neg", "negatives")):
            frame = pd.read_csv(
                e0 / sub / f"{name}.{suffix}.tsv",
                sep="\t",
                usecols=["window_id", "chrom", "start", "strand", "seq"],
            )
            tables.append(frame)
    table = pd.concat(tables, ignore_index=True).drop_duplicates("window_id").set_index("window_id")
    table["center"] = table.start + 50
    return table


def assay_inputs(root, e0, work, out, mapper, genome, plus, minus, tile_table, source_sequences, rbp):
    path, external = ASSAYS[rbp]
    atlas = root / "e5" / path
    if json.loads((atlas / "verification.json").read_text())["status"] != "passed":
        raise ValueError(f"Unverified original atlas: {atlas}")
    arms = [pd.read_csv(atlas / f"{external}.{role}.tsv", sep="\t") for role in ("windows", "negatives")]
    np.testing.assert_array_equal(arms[0][["pair_id", "gene"]], arms[1][["pair_id", "gene"]])
    pairs = len(arms[0])
    rows = pd.concat(arms, ignore_index=True)
    rows["center"] = rows.start + 50
    keys = mapper.keys(rows)
    found = keys >= 0
    unique = np.unique(keys[found])
    table = mapper.describe(unique)
    data, canonical = features(table, genome, plus, minus)
    ix = unique.searchsorted(keys)
    fold = np.where(found, table.fold.to_numpy()[ix], -1)
    valid = found & canonical[ix]
    offsets = rows.center.to_numpy() - table.tile_start.to_numpy()[ix]
    offsets = np.where(rows.strand == "+", offsets, 49 - offsets)
    bases = np.frombuffer(b"ACUG", dtype="S1")
    from_tiles = bases[
        data[ix[valid], :, 0][np.arange(valid.sum())[:, None], offsets[valid, None] + np.arange(101)]
    ]
    observed = np.ascontiguousarray(from_tiles).view("S101").ravel()
    np.testing.assert_array_equal(observed, rows.seq[valid].to_numpy(dtype="S101"))
    # One equality class per complete 150-base sequence on all source and external loci.
    ext = np.ascontiguousarray(data[:, :, 0]).view("V150").ravel()
    _, seq_codes = np.unique(np.concatenate((source_sequences, ext)), return_inverse=True)
    src_codes, ext_codes = np.split(seq_codes.ravel(), [len(source_sequences)])
    src_windows = source_rows(e0, rbp)
    strict = root / "e1_tail_cross_cell_strict_20261204"
    eligible = np.zeros(pairs, bool)
    reasons = np.full(pairs, "retained", dtype=object)
    both = lambda v: v[:pairs] & v[pairs:]
    same_fold = (fold[:pairs] == fold[pairs:]) & (fold[:pairs] >= 0)
    reasons[~both(found)] = "outside_complete_grid"
    reasons[both(found) & ~both(valid)] = "ambiguous_or_boundary"
    reasons[both(valid) & ~same_fold] = "different_or_unassigned_fold"
    table = table.assign(center=table.tile_start)
    stats = []
    for f in range(5):
        pairs_f = np.flatnonzero(both(valid) & same_fold & (fold[:pairs] == f))
        if not len(pairs_f):
            raise ValueError(f"Empty assigned external fold: {rbp} {f}")
        sel = np.r_[pairs_f, pairs_f + pairs]
        ref_tiles, ref_ids = [], []
        for cell in CELLS:
            with np.load(work / f"{cell}.f{f}.splits.npz") as sp:
                ref_tiles.extend((sp["train"], sp["val"]))
            with np.load(strict / "rnafm" / f"{rbp}_{cell}.f{f}/retrieval.npz") as h:
                ref_ids.extend((h["train_id"], h["val_id"]))
        pool = np.unique(np.concatenate(ref_tiles))
        library = src_windows.loc[np.unique(np.concatenate(ref_ids))]
        flags = {
            "multitask_overlap150": nearest_training_center(table.iloc[ix[sel]], tile_table.iloc[pool])
            < 150,
            "multitask_exact150": np.isin(ext_codes[ix[sel]], src_codes[pool]),
            "single_overlap101": nearest_training_center(rows.iloc[sel], library) < 101,
            "single_exact101": rows.iloc[sel].seq.isin(library.seq).to_numpy(),
        }
        counts = {}
        okay = np.ones(len(pairs_f), bool)
        for reason, mask in flags.items():
            seen = mask[: len(pairs_f)] | mask[len(pairs_f) :]
            counts[reason] = int(seen.sum())
            reasons[pairs_f[okay & seen]] = reason
            okay &= ~seen
        eligible[pairs_f[okay]] = True
        kept = pairs_f[okay]
        stats.append(
            dict(
                rbp=rbp,
                fold=f,
                assigned=len(pairs_f),
                retained=len(kept),
                genes=rows.iloc[kept].gene.nunique(),
                same_tile=int((ix[kept] == ix[kept + pairs]).sum()),
                **counts,
            )
        )
    dest = out / rbp
    dest.mkdir(parents=True, exist_ok=True)
    result = pd.DataFrame(
        dict(
            pair_id=arms[0].pair_id,
            gene=arms[0].gene,
            fold=fold[:pairs],
            positive_id=arms[0].window_id,
            negative_id=arms[1].window_id,
            pos_tile=ix[:pairs],
            neg_tile=ix[pairs:],
            retained=eligible,
            reason=reasons,
        )
    )
    if not np.array_equal(eligible, reasons == "retained") or not result.pair_id.is_unique:
        raise ValueError("Incomplete external retention accounting")
    result.to_csv(dest / "pairs.tsv.gz", sep="\t", index=False)
    np.save(dest / "inputs.npy", data)
    table.assign(tile_key=unique).to_csv(dest / "tiles.tsv.gz", sep="\t", index=False)
    return stats, dict(
        rbp=rbp,
        pairs=pairs,
        genes=arms[0].gene.nunique(),
        retained=int(eligible.sum()),
        retained_genes=result.loc[eligible, "gene"].nunique(),
        checked_101nt_cores=int(valid.sum()),
        losses=result.reason.value_counts().to_dict(),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("root", "e0", "genome"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument(
        "--rbps", nargs="+", choices=sorted(ASSAYS), default=None,
        help="assays to process (default: SSB TROVE2)",
    )
    a = parser.parse_args()
    rbps = tuple(a.rbps) if a.rbps else DEFAULT_RBPS
    suffix = "" if rbps == DEFAULT_RBPS else "_" + "_".join(rbps).lower()
    work = a.root / "e1_multiresbind_cross_cell_20261204"
    out = a.root / "e5" / "external_multiresbind_20261204"
    mapper = TileMap(a.e0 / "splits/region_fold_map.id90.tsv")
    annotations = a.root / "external_benchmarks/multiresbind"
    tile_table = pd.read_csv(
        work / "tiles.tsv.gz", sep="\t", usecols=["chrom", "strand", "tile_start"]
    ).rename(columns={"tile_start": "center"})
    source_sequences = (
        np.ascontiguousarray(np.load(work / "inputs.npy", mmap_mode="r")[:, :, 0]).view("V150").ravel()
    )
    summaries, by_fold = [], []
    with pysam.FastaFile(str(a.genome)) as genome, pyBigWig.open(
        str(annotations / "rareseq-multi-resbind-plus.bw")
    ) as plus, pyBigWig.open(str(annotations / "rareseq-multi-resbind-minus.bw")) as minus:
        for rbp in rbps:
            rows, report = assay_inputs(
                a.root, a.e0, work, out, mapper, genome, plus, minus, tile_table, source_sequences, rbp
            )
            summaries.append(report)
            by_fold.extend(rows)
            print(report, flush=True)
    pd.DataFrame(by_fold).to_csv(out / f"fold_coverage{suffix}.tsv", sep="\t", index=False)
    (out / f"inputs{suffix}.json").write_text(json.dumps(dict(status="passed", assays=summaries), indent=2) + "\n")


if __name__ == "__main__":
    main()
