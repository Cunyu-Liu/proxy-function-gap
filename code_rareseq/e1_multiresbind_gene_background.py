"""Match the gene distribution of positive and other-RBP sites on existing cross-cell predictions."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def gene_mapping(work, out, transcripts):
    from ecclip_ssb_windows import annotation

    cols = ["basic", "chrom", "strand", "start", "end", "gene_id"]
    tx = pd.read_csv(transcripts, sep="\t", usecols=cols).query("basic == 1")
    genes = sorted(tx.gene_id.unique())
    codes = {g: i for i, g in enumerate(genes)}
    segments = {k: annotation(gr, codes) for k, gr in tx.groupby(["chrom", "strand"])}
    sources = pd.read_csv(work / "target_coverage.tsv", sep="\t").source.unique()
    coverage, counts = [], []
    for source in sources:
        for fold in range(5):
            stem = f"{source}.f{fold}"
            with np.load(work / f"{stem}.target.npz") as data:
                ids, y = data["ids"], data["y"]
            pos = pd.Series(ids).str.split("|", regex=False, expand=True).iloc[:, 1:4]
            pos.columns = ["chrom", "center", "strand"]
            if not pos.strand.isin(["+", "-"]).all():
                raise ValueError(f"Unstranded centre in {stem}")
            labels = np.full(len(y), -1, dtype=np.int64)
            for key, grp in pos.groupby(["chrom", "strand"]):
                if key in segments:
                    edges, idx = segments[key]
                    labels[grp.index] = idx[
                        np.searchsorted(edges, grp.center.astype(int), side="right") - 1
                    ]
            assigned = labels >= 0
            nneg, npos = [np.bincount(labels[assigned & (y == k)], minlength=len(genes)) for k in (0, 1)]
            mass = np.minimum(nneg, npos)
            keep = assigned & (mass[labels] > 0)
            code, yy = labels[keep], y[keep]
            w = mass[code] / np.where(yy == 1, npos[code], nneg[code])
            for k in (0, 1):
                np.testing.assert_allclose(
                    np.bincount(code[yy == k], weights=w[yy == k], minlength=len(genes)),
                    mass,
                    atol=1e-9,
                    rtol=1e-12,
                )
            np.savez_compressed(
                out / f"{stem}.genes.npz",
                ids=ids,
                y=y,
                assigned_gene=labels,
                rows=np.flatnonzero(keep),
                weights=w,
            )
            observed = np.flatnonzero(npos + nneg)
            counts.extend(
                dict(
                    source=source,
                    fold=fold,
                    gene=genes[g],
                    code=g,
                    positive=npos[g],
                    negative=nneg[g],
                    matched_mass_per_class=mass[g],
                )
                for g in observed
            )
            coverage.append(
                dict(
                    source=source,
                    fold=fold,
                    positives=int(y.sum()),
                    negatives=int((y == 0).sum()),
                    assigned_positives=int(y[assigned].sum()),
                    assigned_negatives=int((y[assigned] == 0).sum()),
                    support_positives=int(yy.sum()),
                    support_negatives=int((yy == 0).sum()),
                    observed_genes=len(observed),
                    support_genes=int(np.count_nonzero(mass)),
                    matched_mass_per_class=int(mass.sum()),
                )
            )
    pd.DataFrame(coverage).to_csv(out / "coverage.tsv", sep="\t", index=False)
    pd.DataFrame(counts).to_csv(out / "gene_counts.tsv.gz", sep="\t", index=False)


def summarize_sources(by_cell, cols, out, prefix=""):
    from e1_pysster_verify import interval

    by_cell.to_csv(out / f"{prefix}sources.tsv", sep="\t", index=False)
    protein = by_cell.groupby(["encoder", "rbp"], as_index=False)[cols].mean()
    protein.to_csv(out / f"{prefix}per_rbp.tsv", sep="\t", index=False)
    output = []
    for enc, group in protein.groupby("encoder"):
        for col in cols:
            lo, hi = interval(group[col].to_numpy())
            output.append(
                dict(
                    encoder=enc,
                    comparison=col,
                    proteins=len(group),
                    delta=group[col].mean(),
                    lo=lo,
                    hi=hi,
                    positive=int((group[col] > 0).sum()),
                )
            )
    pd.DataFrame(output).to_csv(out / f"{prefix}summary.tsv", sep="\t", index=False)


def score(root, work, out):
    from e1_context_region_weight import metrics
    from e1_frozen_baselines import require_cuda

    device, hardware = require_cuda()
    strict = root / "e1_tail_cross_cell_strict_20261204"
    full = pd.read_csv(work / "full_tasks.tsv", sep="\t").set_index(["source", "fold", "seed", "baseline"])
    coverage = pd.read_csv(out / "coverage.tsv", sep="\t")
    records = []
    for r in coverage.itertuples():
        rbp, cell = r.source.rsplit("_", 1)
        key = f"{r.source}.f{r.fold}"
        with np.load(work / f"{key}.target.npz") as target, np.load(out / f"{key}.genes.npz") as mapping:
            ids, y, test_rows = target["ids"], target["y"], target["rows"]
            np.testing.assert_array_equal(ids, mapping["ids"])
            np.testing.assert_array_equal(y, mapping["y"])
            rows, w = mapping["rows"], mapping["weights"]
        if not len(rows):
            continue
        yy = y[rows]
        weights = [1.0 / np.bincount(yy)[yy], w]
        for seed in range(3):
            folder = work / "models" / f"{cell}.f{r.fold}.s{seed}"
            with np.load(folder / f"{r.source}.target.npz") as pred:
                np.testing.assert_array_equal(pred["ids"], ids)
                np.testing.assert_array_equal(pred["labels"], y)
                multi = metrics(yy, pred["logits"][rows], weights, device)
            for encoder in ("rnafm", "rinalmo"):
                src = strict / encoder / key
                if seed == 0:
                    with np.load(src / "retrieval.npz") as source:
                        np.testing.assert_array_equal(source["test_id"][test_rows], ids)
                        np.testing.assert_array_equal(source["test_y"][test_rows], y)
                with np.load(src / f"s{seed}.npz") as head:
                    head_ap = metrics(yy, head["test"][test_rows[rows]], weights, device)
                ref = full.loc[(r.source, r.fold, seed, "head_" + encoder)]
                common, matched = multi - head_ap
                records.append(
                    dict(
                        source=r.source,
                        rbp=rbp,
                        encoder=encoder,
                        fold=r.fold,
                        seed=seed,
                        full_multi=ref.multi_ap50,
                        full_head=ref.baseline_ap50,
                        support_multi=multi[0],
                        support_head=head_ap[0],
                        matched_multi=multi[1],
                        matched_head=head_ap[1],
                        full_delta=ref.delta_ap50,
                        support_delta=common,
                        matched_delta=matched,
                        support_minus_full=common - ref.delta_ap50,
                        matched_minus_support=matched - common,
                    )
                )
    tasks = pd.DataFrame(records)
    if len(tasks) != 6 * (coverage.support_genes > 0).sum():
        raise ValueError("Missing paired scores on supported folds")
    tasks.to_csv(out / "tasks.tsv", sep="\t", index=False)
    cols = ["full_delta", "support_delta", "matched_delta", "support_minus_full", "matched_minus_support"]
    source_keys = ["encoder", "rbp", "source"]
    by_cell = tasks.groupby(source_keys, as_index=False)[cols].mean()
    summarize_sources(by_cell, cols, out)
    paired_mass = tasks.merge(
        coverage[["source", "fold", "matched_mass_per_class"]],
        on=["source", "fold"],
        validate="many_to_one",
    )
    mass = paired_mass.matched_mass_per_class
    weighted = paired_mass.copy()
    weighted[cols] = weighted[cols].mul(mass, axis=0)
    grouped = weighted.groupby(source_keys)
    by_mass = grouped[cols].sum().div(grouped.matched_mass_per_class.sum(), axis=0).reset_index()
    summarize_sources(by_mass, cols, out, "mass_weighted_")
    external = pd.read_csv(
        root / "e5/external_multiresbind_20261204/full_internal_external_by_source.tsv", sep="\t"
    )
    paired = external.merge(by_cell, on=["rbp", "source", "encoder"], validate="one_to_one")
    if (coverage.support_genes > 0).all():
        np.testing.assert_allclose(
            paired.full_delta, paired.internal_multi_minus_head_ap50, atol=1e-12, rtol=0
        )
    paired.to_csv(out / "external_comparison.tsv", sep="\t", index=False)
    (out / "verified.json").write_text(
        json.dumps(
            dict(
                status="passed",
                source_folds=len(coverage),
                supported_folds=int((coverage.support_genes > 0).sum()),
                fits=len(tasks),
                cuda=hardware,
            ),
            indent=2,
        )
        + "\n"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--stage", choices=["map", "score"], required=True)
    parser.add_argument("--transcripts", type=Path)
    args = parser.parse_args()
    work = args.root / "e1_multiresbind_cross_cell_20261204"
    if json.loads((work / "full.json").read_text())["status"] != "passed":
        raise ValueError("Full model comparison is incomplete")
    out = work / "gene_background"
    out.mkdir(exist_ok=True)
    if args.stage == "map":
        if not args.transcripts:
            parser.error("--transcripts is required for gene mapping")
        gene_mapping(work, out, args.transcripts)
    else:
        score(args.root, work, out)


if __name__ == "__main__":
    main()
