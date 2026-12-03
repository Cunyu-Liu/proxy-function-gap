"""Replay held-out P0 scores and verify shared physical windows across encoders."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score


def physical_ids(ids):
    # E0 uses exp|chrom|centre|strand, followed by track/fold for negatives.
    return {"|".join(i.split("|")[:4]) for i in ids}


def verify(left, right):
    summaries = [json.loads((d / "residual_summary.json").read_text()) for d in (left, right)]
    tables = [pd.read_csv(d / "residual_probe.tsv", sep="\t").set_index("experiment") for d in (left, right)]
    left_rows, right_rows = tables
    if len(left_rows) != 12 or not left_rows.index.is_unique or not left_rows.index.equals(right_rows.index):
        raise ValueError("Expected the same twelve experiments on both encoders")
    if not left_rows.tier.equals(right_rows.tier) or left_rows.tier.value_counts().to_dict() != {"head": 6, "tail": 6}:
        raise ValueError("The selected frequency groups differ from the contracted six head and six tail RBPs")
    max_gradient = 0.0
    for table, summary in zip(tables, summaries):
        gradients = table[[f"{tag}_{track}_grad" for tag in ("orig", "resid")
                           for track in ("neg1c", "neg2")]].to_numpy()
        if not np.isfinite(gradients).all() or np.max(gradients) > 1e-5:
            raise ValueError("A reported CUDA probe failed the fixed convergence criterion")
        max_gradient = max(max_gradient, float(np.max(gradients)))
        if summary["protocol"] != "p0_residual_v2_window_holdout" or summary["seed"] != 20261129:
            raise ValueError("Unexpected split protocol")
        fractions = ((table.orig_neg1c - table.resid_neg1c) / (table.orig_neg1c - .5)).where(table.orig_neg1c > .5)
        np.testing.assert_allclose(fractions, table.comp_frac_neg1c, equal_nan=True)
        np.testing.assert_allclose(fractions.mean(), summary["comp_frac_neg1c_mean"])
        for tier, values in fractions.groupby(table.tier):
            np.testing.assert_allclose(values.mean(), summary["by_tier"][tier]["comp_frac"])
    for exp in left_rows.index:
        train_loci, test_loci = set(), set()
        for track in ("neg1c", "neg2"):
            name = f"{exp}.{track}.npz"
            with np.load(left / name) as a, np.load(right / name) as b:
                for key in ("train_ids", "test_ids", "label"):
                    np.testing.assert_array_equal(a[key], b[key])
                train_loci.update(physical_ids(a["train_ids"]))
                test_loci.update(physical_ids(a["test_ids"]))
                for table, scores in zip(tables, (a, b)):
                    y = scores["label"]
                    for tag in ("orig", "resid"):
                        values = [roc_auc_score(y, scores[tag]), average_precision_score(y, scores[tag])]
                        recorded = table.loc[exp, [f"{tag}_{track}", f"{tag}_{track}_auprc"]].astype(float)
                        np.testing.assert_allclose(values, recorded, rtol=0, atol=1e-12)
        if train_loci & test_loci:
            raise ValueError(f"{exp}: physical windows shared across train and test")
    return {"status": "passed", "experiments": len(left_rows), "encoder_track_comparisons": 48,
            "metric_values_replayed": 192, "train_test_locus_overlap": 0,
            "converged_fits": 96, "max_gradient": max_gradient,
            "models": [s["model"] for s in summaries], "inputs": [str(left), str(right)]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("rnafm", type=Path)
    parser.add_argument("rinalmo", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    report = verify(args.rnafm, args.rinalmo)
    args.out.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report), flush=True)
