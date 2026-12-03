"""Check the stranded 400-nt Pysster inputs and their overlap on accepted E1 donor splits."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pysam


RC = str.maketrans("ACGTN", "TGCAN")


def read_windows(e0, name, ids, genome):
    columns = ["window_id", "chrom", "start", "end", "strand", "seq"]
    pos = pd.read_csv(e0 / f"windows/{name}.windows.tsv", sep="\t", usecols=columns)
    neg = pd.read_csv(e0 / f"neg/{name}.negatives.tsv", sep="\t", usecols=columns + ["track"])
    frame = pd.concat([pos, neg.query("track == 'neg2'")[columns]], ignore_index=True)
    frame = (
        frame[frame.window_id.isin(ids)].drop_duplicates().set_index("window_id", verify_integrity=True)
    )
    if set(frame.index) != set(ids) or not (frame.end - frame.start == 101).all():
        raise ValueError(f"Unresolved 101-nt source windows in {name}")
    frame["center"] = frame.start + 50
    canonical = []
    expanded = []
    for row in frame.itertuples():
        left, right = row.center - 199, row.center + 201
        seq = genome.fetch(row.chrom, max(0, left), right).upper()
        if row.strand == "-":
            seq = seq.translate(RC)[::-1]
        if len(seq) == 400:
            offset = 149 if row.strand == "+" else 150
            if seq[offset : offset + 101] != row.seq.replace("U", "T"):
                raise ValueError(f"400-nt sequence failed stranded core check: {row.Index}")
        expanded.append(seq)
        canonical.append((len(seq) == 400, len(seq) == 400 and set(seq) <= set("ACGT")))
    frame["seq400"] = expanded
    frame[["length400", "canonical400"]] = canonical
    return frame


def nearest_training_center(query, reference):
    # All windows in a comparison have the same length. For the same chromosome
    # and strand, overlap is length minus the distance to the nearest center.
    distances = np.full(len(query), np.inf)
    keys = ["chrom", "strand"]
    ref_groups = {k: np.sort(g.center.unique()) for k, g in reference.groupby(keys)}
    query = query.reset_index(drop=True)
    for key, group in query.groupby(keys):
        if key not in ref_groups:
            continue
        centers, points = ref_groups[key], group.center.to_numpy()
        i = centers.searchsorted(points)
        left = np.abs(points - centers[np.maximum(i - 1, 0)])
        right = np.abs(points - centers[np.minimum(i, len(centers) - 1)])
        distances[group.index] = np.minimum(left, right)
    return distances


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("root", "e0", "genome"):
        p.add_argument("--" + k, type=Path, required=True)
    args = p.parse_args()
    strict = args.root / "e1_tail_cross_cell_strict_20261204"
    names = sorted(pd.read_csv(strict / "tasks.tsv", sep="\t").source.unique())
    out = args.root / "e1_tail_pysster400_inputs_20261204"
    out.mkdir(exist_ok=True)
    panels = {}
    for name in names:
        folds = []
        for fold in range(5):
            with np.load(strict / "rnafm" / f"{name}.f{fold}/retrieval.npz") as d:
                folds.append({k: d[k] for k in ("train_id", "val_id", "val_y", "test_id", "test_y")})
        panels[name] = folds
    tables, counts = {}, []
    with pysam.FastaFile(str(args.genome)) as genome:
        for name, folds in panels.items():
            opposite = name.rsplit("_", 1)[0] + ("_K562" if name.endswith("_HepG2") else "_HepG2")
            ids = set(np.concatenate([arr for d in folds for arr in (d["train_id"], d["val_id"])]))
            ids.update(np.concatenate([d["test_id"] for d in panels[opposite]]))
            t = read_windows(args.e0, name, ids, genome)
            tables[name] = t
            counts.append(
                dict(
                    experiment=name,
                    unique_ids=len(t),
                    full_length=int(t.length400.sum()),
                    canonical=int(t.canonical400.sum()),
                )
            )
    pd.DataFrame(counts).to_csv(out / "sequence_checks.tsv", sep="\t", index=False)
    rows = []
    for name, folds in panels.items():
        opposite = name.rsplit("_", 1)[0] + ("_K562" if name.endswith("_HepG2") else "_HepG2")
        for fold, d in enumerate(folds):
            train = tables[name].loc[d["train_id"]]
            val = tables[name].loc[d["val_id"]]
            test = tables[opposite].loc[d["test_id"]]
            for split, query, reference in (
                ("val", val, train),
                ("test", test, pd.concat([train, val])),
            ):
                distance = nearest_training_center(query, reference)
                for label in (0, 1):
                    select = d[split + "_y"] == label
                    nearest = distance[select]
                    clean = (nearest >= 400) & query.canonical400.to_numpy()[select]
                    rows.append(
                        dict(
                            source=name,
                            target=name if split == "val" else opposite,
                            fold=fold,
                            split=split,
                            label=label,
                            rows=int(select.sum()),
                            overlap101=int((nearest < 101).sum()),
                            overlap400=int((nearest < 400).sum()),
                            shared101_in_400=int((nearest <= 299).sum()),
                            clean400=int(clean.sum()),
                        )
                    )
    frame = pd.DataFrame(rows)
    frame.to_csv(out / "tasks.tsv", sep="\t", index=False)
    cols = ["rows", "overlap101", "overlap400", "shared101_in_400", "clean400"]
    summary = frame.groupby(["split", "label"])[cols].sum()
    summary.to_csv(out / "summary.tsv", sep="\t")
    receipt = dict(
        status="passed",
        source_experiments=len(names),
        unique_ids=sum(x["unique_ids"] for x in counts),
        full_length=sum(x["full_length"] for x in counts),
        canonical=sum(x["canonical"] for x in counts),
        min_clean_per_source_fold_split_label=int(frame.clean400.min()),
    )
    (out / "input_audit.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(receipt, flush=True)
    print(summary, flush=True)


if __name__ == "__main__":
    main()
