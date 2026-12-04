"""Resample named SNORD families jointly across folds and all source fits."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import torch

from e1_frozen_baselines import require_cuda


def ranks(values, w):
    values = torch.as_tensor(values, device=w.device)
    v, order = values.sort()
    _, group = torch.unique_consecutive(v, return_inverse=True)
    mass = torch.zeros((len(w), int(group[-1]) + 1), dtype=w.dtype, device=w.device)
    mass.index_add_(1, group, w[:, order])
    mid = (mass.cumsum(1) - mass / 2)[:, group]
    return mid[:, order.argsort()] - w.sum(1, keepdim=True) / 2


def resampled_correlations(frame, cols, device):
    meta = frame.drop_duplicates("name").set_index("name")[["fold", "log_enrichment"]]
    family = meta.index.str.extract(r"^(SNORD\d+)", expand=False)
    if family.isna().any():
        raise ValueError("Cannot assign a measured RNA to its SNORD number")
    names, group = np.unique(family, return_inverse=True)
    rng = np.random.default_rng(20261204)
    draws = rng.multinomial(len(names), np.full(len(names), 1 / len(names)), size=1000)
    w = torch.as_tensor(
        np.vstack([np.ones(len(names)), draws, 1 - np.eye(len(names))])[:, group],
        device=device,
        dtype=torch.float64,
    )
    scores = frame.pivot(index="name", columns=cols, values="score").loc[meta.index]
    totals = torch.zeros((len(w), len(scores.columns)), dtype=torch.float64, device=device)
    denom = torch.zeros_like(totals)
    for _, idx in meta.groupby("fold").indices.items():
        ww = w[:, idx]
        mass = ww.sum(1)
        valid = (ww > 0).sum(1) >= 3
        y = ranks(meta.log_enrichment.to_numpy()[idx], ww)
        for j, x in enumerate(scores.to_numpy()[idx].T):
            xx = ranks(x, ww)
            norm = ((xx.square() * ww).sum(1) * (y.square() * ww).sum(1)).sqrt()
            keep = valid & (norm > 0)
            totals[keep, j] += (xx * y * ww).sum(1)[keep] / norm[keep] * mass[keep]
            denom[keep, j] += mass[keep]
    values = (
        pd.DataFrame((totals / denom).cpu().numpy(), columns=scores.columns)
        .T.groupby(level=[c for c in cols if c != "seed"])
        .mean()
        .T
    )
    return names, draws, values


def intervals(out):
    frame = pd.read_csv(out / "scores.tsv.gz", sep="\t")
    summary = pd.read_csv(out / "summary.tsv", sep="\t").set_index(["cell", "model"])
    device, hw = require_cuda()
    names, draws, values = resampled_correlations(frame, ["cell", "model", "seed"], device)
    omissions = values.iloc[1 + len(draws) :].copy()
    omissions.index = pd.Index(names, name="omitted")
    omissions.T.rename_axis(columns="omitted").stack().rename("rho").to_csv(
        out / "leave_one_family_out.tsv", sep="\t"
    )
    records = []

    def report(cell, measure, series):
        lo, hi = np.quantile(series.iloc[1 : 1 + len(draws)], [0.025, 0.975])
        records.append(
            dict(
                cell=cell,
                measure=measure,
                rho=series.iloc[0],
                lo=lo,
                hi=hi,
                families=len(names),
                rnas=frame.name.nunique(),
                draws=len(draws),
            )
        )

    for cell in ("HepG2", "K562"):
        for model in ("rnafm", "rinalmo", "Multi-resBind"):
            series = values[cell, model]
            np.testing.assert_allclose(
                series.iloc[0], summary.loc[(cell, model), "rho_mean"], atol=1e-12, rtol=0
            )
            report(cell, model, series)
        for a, b in (("rnafm", "Multi-resBind"), ("rinalmo", "Multi-resBind"), ("rnafm", "rinalmo")):
            report(cell, a + " minus " + b, values[cell, a] - values[cell, b])
    pd.DataFrame(records).to_csv(out / "family_intervals.tsv", sep="\t", index=False)
    print("RNA group intervals", len(names), frame.name.nunique(), hw)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    intervals(parser.parse_args().out)
