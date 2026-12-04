"""Summarize the F-definition correction for the 16 CAFA3 combinations finished at discovery."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def summarize(root):
    reports = root / "protein_centric_f"
    # The running fold1/id30/BPO job had no completed metrics when the error was found.
    runs = [Path("fold0") / t / o for t in ("main", "id30", "id50", "id90") for o in ("MFO", "BPO", "CCO")]
    runs += [Path("fold1/main") / o for o in ("MFO", "BPO", "CCO")] + [Path("fold1/id30/MFO")]
    values, cutoffs = [], []
    for rel in runs:
        original, new = root / "runs" / rel, reports / rel
        if json.loads((new / "corrected.json").read_text())["status"] != "passed":
            raise ValueError(f"Missing corrected values for {rel}")
        saved = pd.read_csv(original / "metrics.tsv.gz", sep="\t", dtype={"seed": str})
        saved = saved.query("split == 't1' and slice_type == 'role' and frequency_bucket == 'overall'")
        revised = pd.read_csv(new / "selected_f.tsv", sep="\t", dtype={"seed": str})
        revised = revised.query("split == 't1' and slice_type == 'role'")
        keys = ["model", "seed", "role"]
        joined = saved[keys + ["fmax_at_val_threshold", "fmax_threshold", "n_proteins"]].merge(
            revised[keys + ["f", "threshold", "f_evaluable"]], on=keys, validate="one_to_one"
        )
        if len(joined) != 8:
            raise ValueError(f"Incomplete NK/LK model pairs for {rel}")
        np.testing.assert_array_equal(joined.n_proteins, joined.f_evaluable)
        values.append(joined.assign(run=str(rel), change=joined.f - joined.fmax_at_val_threshold))
        cuts = joined[["model", "seed", "fmax_threshold", "threshold"]].drop_duplicates()
        if len(cuts) != 4:
            raise ValueError(f"Test roles did not use the same source-validation threshold for {rel}")
        cutoffs.append(cuts.assign(run=str(rel)))
    rows = pd.concat(values, ignore_index=True)
    cuts = pd.concat(cutoffs, ignore_index=True)
    means = rows.groupby(["run", "role", "model"])[["fmax_at_val_threshold", "f"]].mean().unstack("model")
    differences = means.xs("frozen_bce_la", axis=1, level="model") - means.xs(
        "deep_knn", axis=1, level="model"
    )
    differences["rank_changed"] = np.sign(differences.f) != np.sign(differences.fmax_at_val_threshold)
    dest = reports / "first_16"
    dest.mkdir(exist_ok=True)
    rows.to_csv(dest / "role_values.tsv", sep="\t", index=False)
    cuts.to_csv(dest / "thresholds.tsv", sep="\t", index=False)
    differences.to_csv(dest / "bce_minus_knn.tsv", sep="\t")
    result = dict(
        runs=len(runs),
        thresholds=len(cuts),
        changed_thresholds=int((cuts.threshold != cuts.fmax_threshold).sum()),
        compared_roles=len(differences),
        changed_rankings=int(differences.rank_changed.sum()),
        role_scores=len(rows),
        smallest_change=rows.change.min(),
        largest_change=rows.change.max(),
        median_change=rows.change.median(),
    )
    (dest / "impact.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    summarize(parser.parse_args().root)
