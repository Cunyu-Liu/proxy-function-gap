"""Describe E1 held-out fold differences using RBP as the paired resampling unit."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def read_encoder(path, encoder):
    table = pd.read_csv(path, sep="\t")
    test = table.loc[table.split == "test"].copy()
    key = ["rbp", "experiment", "track", "fold", "seed"]
    if test.duplicated(key).any() or not (test.n_eval_modern == test.n_eval_knn).all():
        raise ValueError(f"{path}: test pairs do not align")
    if set(test.fold) != set(range(5)) or set(test.seed) != {0, 1, 2} or set(test.track) != {"neg1c", "neg2"}:
        raise ValueError(f"{path}: expected five folds, three seeds and two negative tracks")
    if test.rbp.nunique() != 73 or not test.groupby("rbp").experiment.nunique().eq(2).all():
        raise ValueError(f"{path}: expected 73 RBPs measured in both cell lines")
    if not test.groupby(["rbp", "track"]).size().eq(30).all() or len(test) != 73 * 2 * 30:
        raise ValueError(f"{path}: incomplete paired grid")
    for metric in ["auprc", "auroc"]:
        diff = test[f"{metric}_modern"] - test[f"{metric}_knn"]
        np.testing.assert_allclose(diff, test[f"d_{metric}"], rtol=0, atol=1e-12)
    if not test.groupby("rbp").tier.nunique().eq(1).all():
        raise ValueError(f"{path}: inconsistent tier within RBP")
    unit = test.groupby(["tier", "track", "rbp"])[["d_auprc", "d_auroc"]].mean().reset_index()
    return unit.assign(encoder=encoder)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--rnafm", type=Path, required=True)
    parser.add_argument("--rinalmo", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    unit = pd.concat([read_encoder(args.rnafm, "RNA-FM"), read_encoder(args.rinalmo, "RiNALMo")])
    paired = unit.pivot(index=["tier", "rbp", "track"], columns="encoder", values="d_auprc")
    if paired.isna().any().any():
        raise ValueError("Encoder RBP identities or tiers differ")
    rows = []
    for (encoder, tier, track), g in unit.groupby(["encoder", "tier", "track"]):
        g = g.sort_values("rbp")
        indices = np.random.default_rng(20261203).integers(len(g), size=(10000, len(g)))
        for metric in ("auprc", "auroc"):
            values = g["d_" + metric].to_numpy()
            low, high = np.percentile(values[indices].mean(axis=1), [2.5, 97.5])
            rows.append(dict(encoder=encoder, tier=tier, track=track, metric=metric, n_rbp=len(g),
                             n_positive=int((values > 0).sum()), delta=values.mean(), lo=low, hi=high))
    args.out.mkdir(parents=True, exist_ok=True)
    unit.to_csv(args.out / "per_rbp.tsv", sep="\t", index=False)
    pd.DataFrame(rows).to_csv(args.out / "summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
