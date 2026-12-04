"""Compare equally weighted quarter, middle and three-quarter scores with the original midpoint."""

import argparse
import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from larp7_small_rna_inputs import inputs


def assays(root):
    e5 = root / "e5"
    yield "LARP7_RIP", "LARP7", "GSE126592", e5 / "larp7_small_rna_hek_20261204"
    for rbp in ("LARP7", "WDR43", "UTP18"):
        yield rbp + "_chimeric", rbp, "GSE277414", e5 / "chimeric_snorna_20261204/reconciled" / rbp


def prepare_or_score(args):
    bank = args.out / "embeddings"
    bank.mkdir(exist_ok=True, parents=True)
    experiments = []
    if args.stage == "score":
        import torch
        from larp7_small_rna_score import score

        # Full-precision convolution keeps the independent float64 forward check meaningful.
        torch.backends.cudnn.allow_tf32 = False
    for assay, rbp, accession, original in assays(args.root):
        if args.stage == "score":
            center = args.out / assay / "center"
            center.mkdir(parents=True, exist_ok=True)
            midpoint_exp = (original / "embed_experiments.txt").read_text().strip()
            for filename in (
                "inputs.json",
                "candidates.tsv",
                "inputs.npy",
                f"{midpoint_exp}.windows.tsv",
                f"{midpoint_exp}.negatives.tsv",
            ):
                target = center / filename
                shutil.copyfile(original / filename, target)
            midpoint_bank = original if accession == "GSE126592" else original.parent / "embeddings"
            score(args.root, center, rbp, midpoint_exp, midpoint_bank)
        for q in (1, 3):
            folder = args.out / assay / f"q{q}"
            experiment = f"{assay}_q{q}"
            experiments.append(experiment)
            if args.stage == "inputs":
                folder.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(original / "counts.tsv", folder / "counts.tsv")
                inputs(args.root, folder, args.e0, args.ref, rbp, experiment, accession, quarter=q)
                for kind in ("windows", "negatives"):
                    name = f"{experiment}.{kind}.tsv"
                    shutil.copyfile(folder / name, bank / name)
            else:
                score(args.root, folder, rbp, experiment, bank)
    if args.stage == "inputs":
        (bank / "embed_experiments.txt").write_text("\n".join(experiments) + "\n")


def compare(args):
    from e1_frozen_baselines import require_cuda
    from larp7_sno_family_intervals import resampled_correlations
    from larp7_small_rna_score import statistics

    device, hw = require_cuda()
    summaries, coverages, by_fold = [], [], []
    key = ["name", "fold", "model", "cell", "seed"]
    for assay, _, _, original in assays(args.root):
        base = pd.read_csv(original / "candidates.tsv", sep="\t")
        coverage = base[["name", "fold", "length", "tile_start"]].copy()
        mid = pd.read_csv(args.out / assay / "center/scores.tsv.gz", sep="\t")
        archived = pd.read_csv(original / "scores.tsv.gz", sep="\t")
        paired = mid[key + ["score"]].merge(archived[key + ["score"]], on=key, validate="one_to_one")
        if len(paired) != len(mid) or len(mid) != len(archived):
            raise ValueError("Full-precision midpoint replay did not cover every original score")
        paired["absolute_score_difference"] = (paired.score_x - paired.score_y).abs()
        paired.groupby("model").absolute_score_difference.agg(["count", "mean", "max"]).to_csv(
            args.out / assay / "midpoint_precision.tsv", sep="\t"
        )
        combined = mid.rename(columns={"score": "middle"})
        for q in (1, 3):
            folder = args.out / assay / f"q{q}"
            outer = pd.read_csv(folder / "coverage.tsv", sep="\t").set_index("name")
            coverage[f"reason_q{q}"] = coverage.name.map(outer.reason)
            coverage[f"fold_q{q}"] = coverage.name.map(outer.fold)
            coverage[f"tile_q{q}"] = coverage.name.map(outer.tile_start)
            scored = pd.read_csv(folder / "scores.tsv.gz", sep="\t")[key + ["score"]]
            combined = combined.merge(
                scored.rename(columns={"score": f"q{q}"}), on=key, validate="one_to_one"
            )
        coverage["kept"] = coverage.name.isin(combined.name)
        coverage["assay"] = assay
        coverages.append(coverage)
        observed = coverage.kept
        eligible = np.logical_and.reduce(
            [
                coverage[f"reason_q{q}"].eq("retained") & coverage[f"fold_q{q}"].eq(coverage.fold)
                for q in (1, 3)
            ]
        )
        np.testing.assert_array_equal(observed, eligible)
        for q in (1, 3):
            names = coverage[observed & coverage[f"tile_q{q}"].eq(coverage.tile_start)].name
            same = combined[combined.name.isin(names) & combined.model.eq("Multi-resBind")]
            np.testing.assert_allclose(same.middle, same[f"q{q}"], atol=3e-5, rtol=2e-6)
        combined["three"] = combined[["q1", "middle", "q3"]].mean(axis=1)
        combined.to_csv(args.out / assay / "position_scores.tsv.gz", sep="\t", index=False)
        frame = combined.melt(
            id_vars=key + ["input_reads", "log_enrichment"],
            value_vars=["middle", "three"],
            var_name="sampling",
            value_name="score",
        )
        _, draws, values = resampled_correlations(frame, ["cell", "model", "sampling", "seed"], device)
        direct = []
        for group, part in frame.groupby(["cell", "model", "sampling", "seed", "fold"]):
            if len(part) >= 3:
                direct.append(
                    dict(
                        zip(["cell", "model", "sampling", "seed", "fold"], group),
                        rnas=len(part),
                        rho=statistics(part, device)["rho"],
                        assay=assay,
                    )
                )
        by_fold.extend(direct)
        per_seed = pd.DataFrame(direct).groupby(["cell", "model", "sampling", "seed"])
        mean = (
            per_seed[["rho", "rnas"]]
            .apply(lambda g: np.average(g.rho, weights=g.rnas))
            .groupby(level=[0, 1, 2])
            .mean()
        )
        for (cell, model), g in values.T.groupby(level=["cell", "model"]):
            middle, three = (g.droplevel(["cell", "model"]).loc[k] for k in ("middle", "three"))
            np.testing.assert_allclose(
                [middle.iloc[0], three.iloc[0]],
                [mean[cell, model, k] for k in ("middle", "three")],
                atol=1e-12,
            )
            delta = three - middle
            lo, hi = np.quantile(delta.iloc[1 : len(draws) + 1], [0.025, 0.975])
            summaries.append(
                dict(
                    assay=assay,
                    cell=cell,
                    model=model,
                    original=len(base),
                    retained=int(observed.sum()),
                    midpoint=middle.iloc[0],
                    three=three.iloc[0],
                    difference=delta.iloc[0],
                    lo=lo,
                    hi=hi,
                )
            )
    pd.concat(coverages).to_csv(args.out / "coverage.tsv", sep="\t", index=False)
    pd.DataFrame(by_fold).to_csv(args.out / "folds.tsv", sep="\t", index=False)
    pd.DataFrame(summaries).to_csv(args.out / "paired_summary.tsv", sep="\t", index=False)
    (args.out / "comparison.json").write_text(
        json.dumps(dict(assay_source_models=len(summaries), cuda=hw)) + "\n"
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage", choices=["inputs", "score", "compare"], required=True)
    for arg in ("root", "out", "e0", "ref"):
        p.add_argument("--" + arg, type=Path, required=arg in ("root", "out"))
    args = p.parse_args()
    if args.stage == "compare":
        compare(args)
    else:
        prepare_or_score(args)


if __name__ == "__main__":
    main()
