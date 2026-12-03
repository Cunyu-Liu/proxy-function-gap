"""Rank the previously validated MT-TE locus and compare mitochondrial coverage within fold and strand."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy.stats import rankdata, spearmanr

from e1_cross_cell_checkpoints import score_checkpoint
from e1_frozen_baselines import embedding_rows, require_cuda
from e5_fastkd4_mito_data import EXPERIMENT
from e5_multiresbind_external import multitask_scores
from ecclip_ssb_evaluate import external_vectors


def measured_ranks(group):
    signal = group.ip_minus_ha_cpm_per_base.to_numpy()
    prediction = group.score.to_numpy()
    ranks = rankdata(-prediction, method="average")
    observed = rankdata(-signal, method="average")
    target = group.mt_te.to_numpy()
    locus = []
    for i in np.flatnonzero(target):
        independent = (
            1 + (prediction > prediction[i]).sum() + ((prediction == prediction[i]).sum() - 1) / 2
        )
        np.testing.assert_equal(ranks[i], independent)
        locus.append(
            dict(
                tile_start=int(group.tile_start.iloc[i]),
                rank=ranks[i],
                candidates=len(group),
                covered_mt_te_bases=int(group.mt_te_bases.iloc[i]),
                signal_rank=observed[i],
                score=prediction[i],
                signal=signal[i],
            )
        )
    rho = (
        spearmanr(prediction, signal).statistic
        if len(group) >= 3 and np.unique(prediction).size > 1 and np.unique(signal).size > 1
        else np.nan
    )
    return locus, rho


def run(args):
    root = args.root
    work = root / "e1_multiresbind_cross_cell_20261204"
    strict = root / "e1_tail_cross_cell_strict_20261204"
    out = root / "e5/fastkd4_hela_20261204"
    pilot = args.phase == "pilot"
    base_stage = "full" if args.phase == "full" else "pilot"
    if json.loads((work / f"{base_stage}.json").read_text())["status"] != "passed":
        raise ValueError("Source model evaluation incomplete")
    if not pilot and json.loads((out / "pilot.json").read_text())["status"] != "passed":
        raise ValueError("The seed-zero external replay must pass before additional seeds")
    if json.loads((out / "inputs.json").read_text())["status"] != "passed":
        raise ValueError("Unverified inputs")
    device, hardware = require_cuda()
    codes = torch.cat([torch.eye(4, device=device), torch.full((1, 4), 0.25, device=device)])
    data = torch.as_tensor(np.load(out / "inputs.npy"), device=device)
    table = pd.read_csv(out / "tiles.tsv.gz", sep="\t").query("retained").reset_index(drop=True)
    external = pd.read_csv(out / f"{EXPERIMENT}.windows.tsv", sep="\t")
    sentinel = pd.read_csv(out / f"{EXPERIMENT}.negatives.tsv", sep="\t")
    np.testing.assert_array_equal(table.window_id, external.window_id)
    np.testing.assert_array_equal(table.seq, external.seq)
    if not table.window_id.is_unique:
        raise ValueError("Duplicate grid candidates")
    names = (work / "rbps.txt").read_text().split()
    seeds = [0] if pilot else range(3)
    groups = table if args.phase == "full" else table[table.fold == 0]
    scores = []

    def append(frame, source, method, seed, values):
        if not np.isfinite(values).all():
            raise ValueError("Nonfinite target scores")
        cols = [
            "window_id",
            "fold",
            "strand",
            "tile_start",
            "mt_te",
            "mt_te_bases",
            "ip_minus_ha_cpm_per_base",
        ]
        scores.append(frame[cols].assign(source=source, model=method, seed=seed, score=values))

    for f, g in groups.groupby("fold"):
        for cell in ("HepG2", "K562"):
            multi = multitask_scores(
                work, data, g.tile.to_numpy(), cell, f, seeds, names.index("TBRG4"), codes
            )
            for seed, prediction in zip(seeds, multi):
                append(g, cell, "Multi-resBind", seed, prediction)
    sentinels = {}
    for enc in ("rnafm", "rinalmo"):
        config = json.loads((strict / f"{enc}_full_config.json").read_text())
        source_vectors = lambda name, ids: embedding_rows(config["emb_dir"], config["model"], name, ids)
        bank = out / ("emb_" + enc)
        x = external_vectors(bank, external, EXPERIMENT, "pos", config["model"])
        replay = external_vectors(bank, sentinel, EXPERIMENT, "neg", config["model"])
        archived = source_vectors("TBRG4_K562", sentinel.window_id.to_numpy())
        cosine = (
            (replay * archived).sum(1) / np.linalg.norm(replay, axis=1) / np.linalg.norm(archived, axis=1)
        )
        if cosine.min() < 0.999:
            raise ValueError(f"Encoder disagrees with archived source representations: {enc}")
        sentinels[enc] = dict(n=len(replay), minimum_cosine=float(cosine.min()))
        for f, g in groups.groupby("fold"):
            for cell in ("HepG2", "K562"):
                source = "TBRG4_" + cell
                folder = strict / enc / f"{source}.f{f}"
                with np.load(folder / "retrieval.npz") as r:
                    validation = source_vectors(source, r["val_id"])
                task = dict(
                    track="neg2",
                    experiment=source,
                    fold=f,
                    val_fold=(f + 1) % 5,
                    train_folds=sorted(set(range(5)) - {f, (f + 1) % 5}),
                )
                for seed in seeds:
                    val, pred = score_checkpoint(
                        folder / f"s{seed}.pt", task, seed, validation, x[g.index], device
                    )
                    with np.load(folder / f"s{seed}.npz") as original:
                        np.testing.assert_array_equal(val, original["val"])
                    append(g, cell, enc, seed, pred)
    df = pd.concat(scores, ignore_index=True)
    if len(df) != len(groups) * 6 * len(seeds):
        raise ValueError("Incomplete assay scores")
    df.to_csv(out / f"{args.phase}_scores.tsv.gz", sep="\t", index=False)
    loci, correlations = [], []
    for key, g in df.groupby(["source", "model", "seed", "fold", "strand"]):
        meta = dict(zip(["source", "model", "seed", "fold", "strand"], key))
        hits, rho = measured_ranks(g)
        loci.extend(dict(**meta, **r) for r in hits)
        correlations.append(dict(**meta, n=len(g), coverage_spearman=rho))
    loc = pd.DataFrame(loci)
    loc.to_csv(out / f"{args.phase}_locus.tsv", sep="\t", index=False)
    pd.DataFrame(correlations).to_csv(out / f"{args.phase}_coverage.tsv", sep="\t", index=False)
    if len(loc) != int(groups.mt_te.sum()) * 6 * len(seeds):
        raise ValueError("Lost an eligible MT-TE tile")
    receipt = dict(
        status="passed",
        phase=args.phase,
        genomes=1,
        independent_loci=int(groups.mt_te.any()),
        eligible_tiles=len(groups),
        scored_rows=len(df),
        folds=sorted(int(v) for v in groups.fold.unique()),
        encoder_checks=sentinels,
        cuda=hardware,
    )
    (out / f"{args.phase}.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(
        loc[["source", "model", "seed", "candidates", "rank", "signal_rank"]].to_string(index=False),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--phase", choices=("pilot", "locus", "full"), required=True)
    run(p.parse_args())
