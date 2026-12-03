"""Replay all-row tail kNN scores and pair its performance with the accepted BCE heads."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score


PAIR = ["experiment", "track"]


def read_table(path, **kwargs):
    return pd.read_csv(path, sep="\t", **kwargs)


def replay_fold(new, old, fold, expected_experiments):
    config = json.loads((new / "knn_config.json").read_text())
    assert config["cuda"]["device"] == "cuda:0" and config["strict_train_folds"]
    assert config["knn_positives"] == "all" and config["dedup"] == "all training rows retained"
    audit = read_table(new / "split_audit.tsv").sort_values(PAIR).reset_index(drop=True)
    reference = read_table(old / "split_audit.tsv").query("tier == 'tail'").sort_values(PAIR)
    pd.testing.assert_frame_equal(audit, reference.reset_index(drop=True))
    assert set(audit.experiment) == expected_experiments and len(audit) == 36
    grid = read_table(new / "knn_validation.tsv")
    sizes = grid.merge(audit[PAIR + ["n_train_pos", "n_train_neg"]], on=PAIR, validate="many_to_one")
    assert (sizes.n_train == sizes.n_train_pos + sizes.n_train_neg).all()
    assert len(grid) == 108 and set(grid.k) == {5, 10, 20} and set(grid.split) == {"val"}
    chosen = grid.groupby(["track", "k"]).auprc.mean().groupby("track").idxmax()
    assert config["selected_k_by_track"] == {t: int(k) for t, k in chosen}

    columns = [*PAIR, "window_id", "label"]
    scores = read_table(new / "knn_test_predictions.tsv.gz", usecols=[*columns, "score"])
    reference_chunks = read_table(old / "knn_test_predictions.tsv.gz", usecols=columns, chunksize=150000)
    rows = pd.concat([c[c.experiment.isin(expected_experiments)] for c in reference_chunks], ignore_index=True)
    # Stable sorting on the pair keeps duplicate target rows in their original order.
    def ordered(frame):
        return frame.sort_values(PAIR, kind="stable").reset_index(drop=True)
    pd.testing.assert_frame_equal(ordered(scores[columns]), ordered(rows))
    logged = read_table(new / "knn_results.tsv").query("split == 'test'").set_index(PAIR)
    replayed = []
    for (experiment, track), g in scores.groupby(PAIR):
        auroc = roc_auc_score(g.label, g.score)
        auprc = average_precision_score(g.label, g.score)
        row = logged.loc[(experiment, track)]
        assert int(row.n_eval) == len(g) and int(row.k) == config["selected_k_by_track"][track]
        np.testing.assert_allclose([auroc, auprc], [row.auroc, row.auprc], atol=1e-12, rtol=0)
        replayed.append(dict(experiment=experiment, track=track, fold=fold, n=len(g),
                             auroc_full_knn=auroc, auprc_full_knn=auprc))
    assert len(replayed) == 36
    return pd.DataFrame(replayed)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", type=Path, required=True)
    ap.add_argument("--rnafm-baseline", type=Path, required=True)
    ap.add_argument("--rinalmo-baseline", type=Path, required=True)
    args = ap.parse_args()
    experiments = set((args.results / "tail_experiments.txt").read_text().splitlines())
    assert len(experiments) == 18
    per_protein, summaries = [], []
    for enc, old in [("rnafm", args.rnafm_baseline), ("rinalmo", args.rinalmo_baseline)]:
        folds = [replay_fold(args.results / enc / f"f{f}", old / f"f{f}_knn", f, experiments) for f in range(5)]
        new = pd.concat(folds, ignore_index=True)
        bce = read_table(old / "cv_summary/cv_paired_experiments.tsv").query("tier == 'tail' and split == 'test'")
        keys = ["experiment", "fold", "track"]
        assert len(bce) == 540 and not bce.duplicated([*keys, "seed"]).any()
        merged = bce.merge(new, on=keys, validate="many_to_one")
        assert len(merged) == 540 and (merged.n == merged.n_eval_modern).all()
        for metric in ["auroc", "auprc"]:
            merged[metric + "_difference"] = merged[metric + "_modern"] - merged[metric + "_full_knn"]
        unit = merged.groupby(["rbp", "track"])[["auroc_difference", "auprc_difference"]].mean().reset_index()
        unit["encoder"] = enc
        per_protein.append(unit)
        for track, g in unit.groupby("track"):
            g = g.sort_values("rbp")
            assert len(g) == 9
            draws = np.random.default_rng(20261203).integers(9, size=(10000, 9))
            for metric in ["auroc", "auprc"]:
                values = g[metric + "_difference"].to_numpy()
                lo, hi = np.percentile(values[draws].mean(axis=1), [2.5, 97.5])
                summaries.append(dict(encoder=enc, track=track, metric=metric, n_rbp=9,
                                      n_positive=int((values > 0).sum()), delta=values.mean(), lo=lo, hi=hi))
    pd.concat(per_protein).to_csv(args.results / "per_rbp.tsv", sep="\t", index=False)
    table = pd.DataFrame(summaries)
    table.to_csv(args.results / "summary.tsv", sep="\t", index=False)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
