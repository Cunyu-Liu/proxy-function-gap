"""Stratify the frozen four-fold auxiliary-gradient comparison by target-cell eCLIP annotations."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from e1_frozen_baselines import require_cuda
from e1_multiresbind_evaluate import checked_metrics, representative_rows
from e1_pysster_verify import interval


def evaluate(root):
    device, hardware = require_cuda()
    work = root / "e1_multiresbind_cross_cell_20261204"
    blocked = work / "auxiliary_gradient"
    receipt = json.loads((blocked / "confirmation.json").read_text())
    if receipt["status"] != "passed" or receipt["source_models"] != 24:
        raise ValueError("Four-fold confirmation incomplete")
    proteins = json.loads((blocked / "gradient_probe.json").read_text())["targets"]
    names = (work / "rbps.txt").read_text().split()
    auxiliary = np.asarray([i for i, name in enumerate(names) if name not in proteins])
    if len(auxiliary) != 64 or len(proteins) != 9:
        raise ValueError("Unexpected auxiliary or target protein panel")
    out = blocked / "site_occupancy"
    out.mkdir(exist_ok=True)
    starts = pd.read_csv(work / "tiles.tsv.gz", sep="\t", usecols=["tile_start"]).tile_start.to_numpy()
    fits = []
    for source_cell, target_cell in [("HepG2", "K562"), ("K562", "HepG2")]:
        labels = np.load(work / f"{target_cell}.labels.npy", mmap_mode="r")
        for fold in range(1, 5):
            for rbp in proteins:
                source = rbp + "_" + source_cell
                with np.load(work / f"{source}.f{fold}.target.npz") as target:
                    ids, idx, y = target["ids"], target["indices"], target["y"]
                select = representative_rows(ids, idx, y, starts)
                observed = labels[idx[select]]
                if not observed[y[select] == 1, names.index(rbp)].all():
                    raise ValueError(
                        f"Target-positive tiles lack target-cell annotation: {source}, fold {fold}"
                    )
                occupied = observed[:, auxiliary].any(axis=1)
                for seed in range(3):
                    rel = Path("models") / f"{source_cell}.f{fold}.s{seed}" / (source + ".target.npz")
                    scores = []
                    for folder in [work, blocked]:
                        with np.load(folder / rel) as pred:
                            for name, ref in [("ids", ids), ("tile", idx), ("labels", y)]:
                                np.testing.assert_array_equal(pred[name], ref)
                            scores.append(pred["logits"][select])
                    for group, take in [("unmarked", ~occupied), ("marked", occupied)]:
                        obs = y[select][take]
                        pos, neg = int(obs.sum()), len(obs) - int(obs.sum())
                        values = (
                            [checked_metrics(obs, score[take], device)[1] for score in scores]
                            if pos and neg
                            else [np.nan] * 2
                        )
                        fits.append(
                            dict(
                                rbp=rbp,
                                source_cell=source_cell,
                                target_cell=target_cell,
                                fold=fold,
                                seed=seed,
                                group=group,
                                positive=pos,
                                negative=neg,
                                shared=values[0],
                                blocked=values[1],
                                delta=values[0] - values[1],
                            )
                        )
    fits = pd.DataFrame(fits)
    if len(fits) != 2 * 4 * 9 * 3 * 2:
        raise ValueError("Incomplete stratum enumeration")
    fits.to_csv(out / "fits.tsv", sep="\t", index=False)
    counts = fits[fits.seed == 0].groupby("group")[["positive", "negative"]].sum()
    counts.to_csv(out / "tile_counts.tsv", sep="\t")
    per = fits.groupby(["rbp", "group"]).delta.agg(["count", "mean"])
    per.loc[per["count"] != 24, "mean"] = np.nan
    per.to_csv(out / "per_protein.tsv", sep="\t")
    values = per["mean"].unstack("group")
    values["marked_minus_unmarked"] = values.marked - values.unmarked
    summaries = []
    for name, column in values.items():
        complete = column.dropna()
        lo, hi = interval(complete.to_numpy())
        summaries.append(
            dict(
                group=name,
                complete_proteins=len(complete),
                mean=complete.mean(),
                lo=lo,
                hi=hi,
                positive_proteins=int((complete > 0).sum()),
            )
        )
    pd.DataFrame(summaries).to_csv(out / "summary.tsv", sep="\t", index=False)
    report = dict(
        status="passed",
        source_fits=24,
        proteins=len(proteins),
        auxiliary=len(auxiliary),
        strata_rows=len(fits),
        undefined_rows=int(fits.delta.isna().sum()),
        cuda=hardware,
    )
    (out / "occupancy.json").write_text(json.dumps(report, indent=2) + "\n")
    print(counts.to_string(), pd.DataFrame(summaries).to_string(index=False), sep="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    evaluate(parser.parse_args().root)
