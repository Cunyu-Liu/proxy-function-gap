"""Evaluate archived E1 heads and same-row retrieval on the other cell line."""
import argparse
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import torch

from e1_cross_cell import CrossCellLoader
from e1_frozen_baselines import knn_scores, metrics, predict_torch, read_exps, require_cuda, stable_seed


def validation_choices(root, folds, experiments):
    selected = []
    for fold in folds:
        grid = pd.read_csv(root / f"f{fold}/knn_validation.tsv", sep="\t")
        if set(grid.experiment) != experiments or set(grid.split) != {"val"}:
            raise ValueError(f"Unexpected validation panel in fold {fold}")
        grid["source_cell"] = grid.experiment.str.rsplit("_", n=1).str[-1]
        by_k = grid.groupby(["source_cell", "track", "k"]).auprc.agg(["mean", "count"])
        if set(by_k["count"]) != {9} or len(by_k) != 12 or set(grid.k) != {5, 10, 20}:
            raise ValueError(f"Incomplete source validation grid in fold {fold}")
        for cell, track, k in by_k["mean"].groupby(level=[0, 1]).idxmax():
            selected.append((fold, cell, track, k, by_k.loc[(cell, track, k), "mean"]))
    return pd.DataFrame(selected, columns=["fold", "source_cell", "track", "k", "source_val_ap"])


def source_metrics(root, folds):
    values = {}
    for fold in folds:
        for seed in range(3):
            table = pd.read_csv(root / f"f{fold}_modern_bce_s{seed}/modern_results.tsv", sep="\t")
            for row in table.query("split == 'test'").itertuples():
                values[fold, seed, row.experiment, row.track] = (row.auroc, row.auprc)
    return values


@lru_cache(maxsize=2)
def sequences(windows_dir, neg_dir, experiment):
    parts = [pd.read_csv(Path(folder) / f"{experiment}.{ending}.tsv", sep="\t",
                         usecols=["window_id", "seq"])
             for folder, ending in [(windows_dir, "windows"), (neg_dir, "negatives")]]
    table = pd.concat(parts)
    return dict(zip(table.window_id, table.seq))


def score_checkpoint(path, task, seed, source_x, target_x, device):
    ckpt = torch.load(path, map_location="cpu", weights_only=False)
    if (ckpt["task"] != {key: task[key] for key in ckpt["task"]} or
            ckpt["seed"] != stable_seed(seed, task) or not ckpt["early_stopped"]):
        raise ValueError(f"Wrong source checkpoint or convergence record: {path}")
    state = ckpt["model_state"]
    hidden, dim = state["0.weight"].shape
    model = torch.nn.Sequential(torch.nn.Linear(dim, hidden), torch.nn.GELU(), torch.nn.Dropout(),
                                torch.nn.Linear(hidden, 1)).to(device)
    model.load_state_dict(state)
    model.eval()
    mean, std = ckpt["mean"].numpy(), ckpt["std"].numpy()
    return [predict_torch(model, torch.from_numpy((x - mean) / std).to(device), 512)
            for x in (source_x, target_x)]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("windows-dir", "neg-dir", "emb-dir", "positives-audit", "exps-file", "model"):
        p.add_argument("--" + name, required=True)
    for name in ("checkpoints", "retrieval", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--folds", default="0,1,2,3,4")
    args = p.parse_args()
    args.tracks = "neg1c,neg2"
    folds = [int(f) for f in args.folds.split(",")]
    experiments = set(read_exps(args.exps_file))
    if len(experiments) != 18:
        raise ValueError("Expected nine tail proteins in two cell lines")
    args.out.mkdir(parents=True, exist_ok=True)
    selection = validation_choices(args.retrieval, folds, experiments)
    selection.to_csv(args.out / "source_validation.tsv", sep="\t", index=False)
    choices = selection.set_index(["fold", "source_cell", "track"]).k
    expected = source_metrics(args.checkpoints, folds)
    loader = CrossCellLoader(args)
    device, device_info = require_cuda()
    for src, dst in loader.cell_pairs():
        name, target = src["experiment"], dst["experiment"]
        fold, track = src["fold"], src["track"]
        stem = f"{name}.f{fold}.{track}"
        file = args.out / (stem + ".npz")
        if file.exists():
            continue
        (train_ids, ytr), (val_ids, _), (own_ids, own_y) = src["splits"]
        target_ids, target_y = dst["splits"][2]
        source_seq = sequences(args.windows_dir, args.neg_dir, name)
        target_seq = sequences(args.windows_dir, args.neg_dir, target)
        taken = {source_seq[i] for ids in (train_ids, val_ids) for i in ids}
        novel = np.array([target_seq[i] not in taken for i in target_ids])
        if len(np.unique(target_y[novel])) != 2:
            raise ValueError(f"{stem}: novel slice lacks a class")
        xtr, own_x = (loader.embeddings(name, ids) for ids in (train_ids, own_ids))
        target_x = loader.embeddings(target, target_ids)
        k = int(choices.loc[(fold, name.rsplit("_", 1)[1], track)])
        nearest = knn_scores(xtr, ytr, target_x, [k], device)[k]
        head = []
        for seed in range(3):
            path = args.checkpoints / f"f{fold}_modern_bce_s{seed}/checkpoints/{stem}.best.pt"
            own_score, target_score = score_checkpoint(path, src, seed, own_x, target_x, device)
            np.testing.assert_allclose(metrics(own_y, own_score), expected[fold, seed, name, track],
                                       rtol=0, atol=2e-7, err_msg=str(path))
            head.append(target_score)
        # Atomic publication permits a failed encoder job to resume at its next source task.
        partial = args.out / (stem + ".partial.npz")
        np.savez_compressed(partial, target=target, ids=np.asarray(target_ids), label=target_y,
                            novel=novel, knn=nearest, head=np.stack(head), k=k,
                            device=device_info["name"])
        partial.replace(file)
        print("SCORED", stem, target, len(target_ids), int(novel.sum()), flush=True)


if __name__ == "__main__":
    main()
