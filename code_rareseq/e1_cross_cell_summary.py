"""Recompute cross-cell results against the original saved target test rows."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score


def summarize(root, reference):
    rows, coverage = [], []
    experiments = set((reference / "tail_experiments.txt").read_text().splitlines())
    if len(experiments) != 18:
        raise ValueError("Expected 18 source experiments")
    for fold in range(5):
        base = pd.read_csv(reference / "rnafm" / f"f{fold}/knn_test_predictions.tsv.gz",
                           sep="\t", usecols=["experiment", "track", "window_id", "label"])
        targets = base.groupby(["experiment", "track"])
        for name in sorted(experiments):
            rbp, cell = name.rsplit("_", 1)
            target = rbp + ("_K562" if cell == "HepG2" else "_HepG2")
            for track in ("neg1c", "neg2"):
                truth = targets.get_group((target, track))
                previous_mask = None
                for enc in ("rnafm", "rinalmo"):
                    file = root / enc / f"{name}.f{fold}.{track}.npz"
                    with np.load(file) as data:
                        if data["target"].item() != target:
                            raise ValueError(f"{file}: wrong target cell")
                        y, novel, nn, head = (data[key] for key in ("label", "novel", "knn", "head"))
                        np.testing.assert_array_equal(data["ids"], truth.window_id.to_numpy())
                        np.testing.assert_array_equal(y, truth.label.to_numpy())
                        if head.shape != (3, len(y)) or not np.isfinite(head).all() or not np.isfinite(nn).all():
                            raise ValueError(f"{file}: incomplete predictions")
                    if previous_mask is None:
                        previous_mask = novel
                        for label in (0, 1):
                            subgroup = (y == label)
                            coverage.append((name, target, fold, track, label, int(subgroup.sum()),
                                             int((~novel & subgroup).sum())))
                    else:
                        np.testing.assert_array_equal(previous_mask, novel)
                    for subset, mask in (("all", np.ones(len(y), dtype=bool)), ("novel", novel)):
                        labels = y[mask]
                        nn_roc = roc_auc_score(labels, nn[mask])
                        nn_ap = average_precision_score(labels, nn[mask])
                        for seed, prediction in enumerate(head):
                            rows.append((enc, name, target, cell, rbp, fold, track, seed, subset,
                                         nn_roc, nn_ap, roc_auc_score(labels, prediction[mask]),
                                         average_precision_score(labels, prediction[mask])))
    data = pd.DataFrame(rows, columns=["encoder", "source", "target", "source_cell", "rbp", "fold",
                                       "track", "seed", "subset", "knn_auroc", "knn_ap", "head_auroc", "head_ap"])
    coverage = pd.DataFrame(coverage, columns=["source", "target", "fold", "track", "label", "n", "removed"])
    for metric in ["auroc", "ap"]:
        data["delta_" + metric] = data["head_" + metric] - data["knn_" + metric]
    indexes = ["encoder", "track", "subset", "rbp"]
    measures = ["knn_auroc", "knn_ap", "head_auroc", "head_ap", "delta_auroc", "delta_ap"]
    units = data.groupby(indexes)[measures].mean().reset_index()
    directional = data.groupby(indexes + ["source_cell"])[measures].mean().reset_index()
    summary = []
    for (enc, track, subset), group in units.groupby(["encoder", "track", "subset"]):
        if len(group) != 9:
            raise ValueError("Incomplete protein panel")
        draws = np.random.default_rng(20261203).integers(9, size=(10000, 9))
        for metric in ["auroc", "ap"]:
            values = group.sort_values("rbp")["delta_" + metric].to_numpy()
            lo, hi = np.quantile(values[draws].mean(axis=1), [.025, .975])
            summary.append((enc, track, subset, metric, values.mean(), lo, hi, int((values > 0).sum())))
    result = pd.DataFrame(summary, columns=["encoder", "track", "subset", "metric", "delta", "lower", "upper", "n_positive"])
    for name, frame in [("tasks", data), ("coverage", coverage), ("per_rbp", units),
                        ("per_direction_rbp", directional), ("summary", result)]:
        frame.to_csv(root / (name + ".tsv"), sep="\t", index=False)
    print(result.to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("accepted_target_rows", type=Path)
    args = p.parse_args()
    summarize(args.results, args.accepted_target_rows)
