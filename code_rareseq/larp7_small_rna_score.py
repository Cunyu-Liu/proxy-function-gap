"""Compare held-out LARP7 midpoint scores with HEK293 snoRNA immunoprecipitation enrichment."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy.stats import rankdata, spearmanr

from e1_cross_cell_checkpoints import score_checkpoint
from e1_frozen_baselines import embedding_rows, require_cuda
from e5_multiresbind_external import multitask_scores
from ecclip_ssb_evaluate import external_vectors
from larp7_small_rna_inputs import EXPERIMENT


def centered_ranks(values, device):
    v = torch.as_tensor(np.asarray(values), dtype=torch.float64, device=device)
    sorted_v, order = torch.sort(v)
    _, groups, counts = torch.unique_consecutive(sorted_v, return_inverse=True, return_counts=True)
    mid = counts.cumsum(0) - (counts - 1) / 2.0
    ranks = torch.empty_like(v)
    ranks[order] = mid[groups].double()
    return ranks - ranks.mean()


def correlation(x, y):
    norm = x.norm() * y.norm()
    return (x.dot(y) / norm).item() if norm > 0 else np.nan


def statistics(rows, device):
    x, y, z = [centered_ranks(rows[k], device) for k in ("score", "log_enrichment", "input_reads")]
    rho = correlation(x, y)
    np.testing.assert_allclose(rho, spearmanr(rows.score, rows.log_enrichment).statistic, atol=1e-12)
    partial = np.nan
    if len(rows) >= 4 and z.dot(z) > 0:
        rx = x - z * (x.dot(z) / z.dot(z))
        ry = y - z * (y.dot(z) / z.dot(z))
        partial = correlation(rx, ry)
        ranked = np.column_stack([rankdata(rows[k]) for k in ("score", "log_enrichment")])
        design = np.column_stack([np.ones(len(rows)), rankdata(rows.input_reads)])
        residual = ranked - design @ np.linalg.lstsq(design, ranked, rcond=None)[0]
        np.testing.assert_allclose(partial, np.corrcoef(residual.T)[0, 1], atol=1e-12)
    return dict(rho=rho, partial_rho=partial, input_vs_enrichment=correlation(z, y))


def summarize_scores(scores, out, device):
    folds = []
    for (cell, model, seed, f), g in scores.groupby(["cell", "model", "seed", "fold"]):
        values = (
            statistics(g, device)
            if len(g) >= 3
            else dict(rho=np.nan, partial_rho=np.nan, input_vs_enrichment=np.nan)
        )
        folds.append(dict(cell=cell, model=model, seed=seed, fold=f, rnas=len(g), **values))
    by_fold = pd.DataFrame(folds)
    by_fold.to_csv(out / "folds.tsv", sep="\t", index=False)
    effects = []
    for (cell, model, seed), g in by_fold.groupby(["cell", "model", "seed"]):
        row = dict(cell=cell, model=model, seed=seed)
        for met in ("rho", "partial_rho", "input_vs_enrichment"):
            valid = g[g[met].notna()]
            row[met] = np.average(valid[met], weights=valid.rnas) if len(valid) else np.nan
            row[met + "_rnas"] = valid.rnas.sum()
        effects.append(row)
    result = pd.DataFrame(effects)
    result.to_csv(out / "by_seed.tsv", sep="\t", index=False)
    summary = result.groupby(["cell", "model"])[["rho", "partial_rho", "input_vs_enrichment"]].agg(
        ["mean", "min", "max"]
    )
    summary.columns = ["_".join(key) for key in summary.columns]
    summary.to_csv(out / "summary.tsv", sep="\t")


def score(root, out, rbp, experiment, bank_dir):
    work = root / "e1_multiresbind_cross_cell_20261204"
    strict = root / "e1_tail_cross_cell_strict_20261204"
    accepted = json.loads((out / "inputs.json").read_text())
    if accepted["status"] != "passed" or json.loads((work / "full.json").read_text())["status"] != "passed":
        raise ValueError("Missing external inputs or converged source fits")
    rows = pd.read_csv(out / "candidates.tsv", sep="\t")
    positive = pd.read_csv(out / f"{experiment}.windows.tsv", sep="\t")
    sentinel = pd.read_csv(out / f"{experiment}.negatives.tsv", sep="\t")
    np.testing.assert_array_equal(rows[["window_id", "seq"]], positive)
    device, hw = require_cuda()
    codes = torch.cat([torch.eye(4, device=device), torch.full((1, 4), 0.25, device=device)])
    data = torch.as_tensor(np.load(out / "inputs.npy"), device=device)
    col = (work / "rbps.txt").read_text().split().index(rbp)
    frames = []

    def record(group, cell, model, seed, pred):
        frame = group[["name", "fold", "input_reads", "ip_reads", "log_enrichment"]].copy()
        frame = frame.assign(cell=cell, model=model, seed=seed, score=pred)
        frame["model_rank"] = frame.score.rank(method="average", ascending=False)
        frame["measured_rank"] = frame.log_enrichment.rank(method="average", ascending=False)
        frames.append(frame)

    for f, g in rows.groupby("fold"):
        for cell in ("HepG2", "K562"):
            for seed, pred in enumerate(
                multitask_scores(work, data, g.tile.to_numpy(), cell, f, range(3), col, codes)
            ):
                record(g, cell, "Multi-resBind", seed, pred)
    checks = {}
    for enc in ("rnafm", "rinalmo"):
        c = json.loads((strict / f"{enc}_full_config.json").read_text())
        bank = bank_dir / f"emb_{enc}"
        x = external_vectors(bank, positive, experiment, "pos", c["model"])
        chk = external_vectors(bank, sentinel, experiment, "neg", c["model"])
        old = embedding_rows(c["emb_dir"], c["model"], f"{rbp}_K562", sentinel.window_id)
        checks[enc] = float(
            np.min((chk * old).sum(1) / (np.linalg.norm(chk, axis=1) * np.linalg.norm(old, axis=1)))
        )
        if checks[enc] < 0.999:
            raise ValueError(f"Encoder sentinel mismatch for {enc}")
        for f, g in rows.groupby("fold"):
            val_fold = (f + 1) % 5
            for cell in ("HepG2", "K562"):
                source = f"{rbp}_{cell}"
                folder = strict / enc / f"{source}.f{f}"
                with np.load(folder / "retrieval.npz") as lib:
                    val_x = embedding_rows(c["emb_dir"], c["model"], source, lib["val_id"])
                task = dict(
                    experiment=source,
                    fold=f,
                    val_fold=val_fold,
                    train_folds=sorted(set(range(5)) - {f, val_fold}),
                    track="neg2",
                )
                for seed in range(3):
                    val, pred = score_checkpoint(
                        folder / f"s{seed}.pt", task, seed, val_x, x[g.index], device
                    )
                    with np.load(folder / f"s{seed}.npz") as stored:
                        np.testing.assert_array_equal(val, stored["val"])
                    record(g, cell, enc, seed, pred)
    scores = pd.concat(frames, ignore_index=True)
    if (
        len(scores) != accepted["eligible"] * 18
        or scores.duplicated(["name", "cell", "model", "seed"]).any()
    ):
        raise ValueError("Missing or duplicated candidate predictions")
    scores.to_csv(out / "scores.tsv.gz", sep="\t", index=False)
    summarize_scores(scores, out, device)
    (out / "evaluation.json").write_text(
        json.dumps(
            dict(
                status="passed",
                rnas=len(rows),
                model_scores=len(scores),
                source_fits=len(by_fold),
                source_sentinels_min_cosine=checks,
                cuda=hw,
            ),
            indent=2,
        )
        + "\n"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    root = parser.parse_args().root
    out = root / "e5/larp7_small_rna_hek_20261204"
    score(root, out, "LARP7", EXPERIMENT, out)


if __name__ == "__main__":
    main()
