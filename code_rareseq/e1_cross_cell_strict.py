"""Fit a head and retrieval library using source-cell donors and test on target-cell donors."""

import argparse
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import average_precision_score

from e1_cross_cell import CrossCellLoader
from e1_cross_cell_checkpoints import score_checkpoint
from e1_cross_cell_donors import rank_metrics
from e1_frozen_baselines import knn_scores, require_cuda, stable_seed, train_modern


ENCODERS = {
    "rnafm": "e1_main_strict3train_p20_v2",
    "rinalmo": "e1_rinalmo_main_strict3train_p20_v1/main",
}
KS = [5, 10, 20]


def local_rows(task, part, groups):
    ids, labels = task["splits"][part]
    folds = [task["train_folds"], [task["val_fold"]], [task["fold"]]][part]
    draws = groups.get_group(task["experiment"])
    draws = draws[draws.fold.isin(folds)]
    ids = np.asarray(ids)
    np.testing.assert_array_equal(draws.window_id, ids[labels == 0])
    keep = labels == 1
    keep[labels == 0] = draws.target_donor.to_numpy()
    return ids[keep], labels[keep]


def run_task(folder, loader, source, target, groups, seeds, cfg, device, info):
    folder.mkdir(parents=True, exist_ok=True)
    if all((folder / f"s{s}.npz").exists() for s in seeds) and (folder / "retrieval.npz").exists():
        return
    arrays = []
    for task, part in [(source, 0), (source, 1), (target, 2)]:
        ids, y = local_rows(task, part, groups)
        arrays.append((ids, loader.embeddings(task["experiment"], ids), y))
    (train_ids, x_train, y_train), (val_ids, x_val, y_val), (test_ids, x_test, y_test) = arrays
    if not (folder / "retrieval.npz").exists():
        knn_val = knn_scores(x_train, y_train, x_val, KS, device, batch=512)
        knn_test = knn_scores(x_train, y_train, x_test, KS, device, batch=512)
        tmp = folder / "retrieval.partial.npz"
        np.savez_compressed(
            tmp,
            ks=KS,
            train_id=train_ids,
            train_y=y_train,
            val_id=val_ids,
            val_y=y_val,
            test_id=test_ids,
            test_y=y_test,
            val=np.stack(list(knn_val.values())),
            test=np.stack(list(knn_test.values())),
        )
        tmp.replace(folder / "retrieval.npz")
    for seed in seeds:
        fit_and_verify_head(folder, source, arrays, seed, cfg, device, info)


def fit_and_verify_head(folder, source, arrays, seed, cfg, device, info):
    (_, x_val, _), (_, x_test, _) = arrays[1:]
    final = folder / f"s{seed}.npz"
    if final.exists():
        return
    cfg.seed = seed
    fit = train_modern(source, arrays, cfg, device)
    hist = pd.DataFrame(fit["val_history"])
    hist.to_csv(folder / f"s{seed}.history.tsv", sep="\t", index=False)
    best = fit["info"]
    if (
        best["stopped_epoch"] - best["best_epoch"] != cfg.patience
        or not np.isfinite(hist[["val_auprc", "val_auroc", "train_loss"]]).all().all()
    ):
        raise RuntimeError(f"Incomplete convergence in {folder}, seed {seed}")
    pt = folder / f"s{seed}.pt"
    torch.save(
        dict(
            model_state=fit["best_state"],
            mean=torch.from_numpy(fit["mean"]),
            std=torch.from_numpy(fit["std"]),
            task={k: source[k] for k in ("experiment", "fold", "val_fold", "train_folds", "track")},
            seed=stable_seed(seed, source),
            training_device=info,
            **best,
        ),
        pt,
    )
    replay = score_checkpoint(pt, source, seed, x_val, x_test, device)
    for actual, split in zip(replay, ["val", "test"]):
        np.testing.assert_array_equal(actual, fit[split + "_score"])
    tmp = folder / f"s{seed}.partial.npz"
    np.savez_compressed(
        tmp,
        val=fit["val_score"],
        test=fit["test_score"],
        best_epoch=best["best_epoch"],
        stopped_epoch=best["stopped_epoch"],
    )
    tmp.replace(final)
    print("ACCEPTED_FIT", folder.name, seed, best["stopped_epoch"], flush=True)


def aggregate(out, sources, folds, seeds, device):
    grid, rows = [], []
    for enc in ENCODERS:
        for fold in folds:
            for source in sources:
                directory = out / enc / f"{source}.f{fold}"
                with np.load(directory / "retrieval.npz") as data:
                    for k, score in zip(data["ks"], data["val"]):
                        grid.append(
                            (
                                enc,
                                fold,
                                source,
                                source.rsplit("_", 1)[1],
                                k,
                                average_precision_score(data["val_y"], score),
                            )
                        )
    grid = pd.DataFrame(grid, columns=["encoder", "fold", "source", "source_cell", "k", "val_ap"])
    by_k = grid.groupby(["encoder", "fold", "source_cell", "k"]).val_ap.agg(["count", "mean"])
    if not (by_k["count"] == 9).all():
        raise RuntimeError("k selection needs all nine source validation proteins")
    choices = by_k["mean"].groupby(level=[0, 1, 2]).idxmax().map(lambda x: int(x[-1]))
    grid["selected_k"] = [choices.loc[(r.encoder, r.fold, r.source_cell)] for r in grid.itertuples()]
    grid.to_csv(out / "source_validation.tsv", sep="\t", index=False)
    for r in grid.query("k == selected_k").itertuples():
        directory = out / r.encoder / f"{r.source}.f{r.fold}"
        with np.load(directory / "retrieval.npz") as data:
            y = data["test_y"]
            nn = rank_metrics(y, data["test"][KS.index(r.k)], device)
            for seed in seeds:
                with np.load(directory / f"s{seed}.npz") as trained:
                    head = rank_metrics(y, trained["test"], device)
                    key = dict(
                        encoder=r.encoder,
                        source=r.source,
                        rbp=r.source.rsplit("_", 1)[0],
                        fold=r.fold,
                        seed=seed,
                        k=r.k,
                        n_train_pos=int(data["train_y"].sum()),
                        n_train_neg=int((data["train_y"] == 0).sum()),
                        n_test_pos=int(y.sum()),
                        n_test_neg=int((y == 0).sum()),
                        best_epoch=int(trained["best_epoch"]),
                        stopped_epoch=int(trained["stopped_epoch"]),
                    )
                for name, metric in [("head", head), ("knn", nn), ("delta", head - nn)]:
                    key.update({f"{name}_{m}": v for m, v in zip(["ap", "ap50", "auroc"], metric)})
                rows.append(key)
    frame = pd.DataFrame(rows)
    frame.to_csv(out / "tasks.tsv", sep="\t", index=False)
    metrics = [c for c in frame if c.startswith(("head_", "knn_", "delta_"))]
    unit = frame.groupby(["encoder", "rbp"])[metrics].mean().reset_index()
    unit.to_csv(out / "per_rbp.tsv", sep="\t", index=False)
    result = []
    for enc, group in unit.groupby("encoder"):
        record = dict(encoder=enc, n_rbp=len(group), **group[metrics].mean().to_dict())
        draws = np.random.default_rng(20261203).integers(0, len(group), (10000, len(group)))
        for name in ["delta_ap", "delta_ap50", "delta_auroc"]:
            lo, hi = np.quantile(group[name].to_numpy()[draws].mean(axis=1), [0.025, 0.975])
            record.update(
                {name + "_lo": lo, name + "_hi": hi, name + "_positive": int((group[name] > 0).sum())}
            )
        result.append(record)
    pd.DataFrame(result).to_csv(out / "summary.tsv", sep="\t", index=False)
    return len(frame)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", required=True, type=Path)
    p.add_argument("--phase", choices=["pilot", "full"], required=True)
    args = p.parse_args()
    donors = args.root / "e1_tail_cross_cell_donors_20261204"
    receipt = json.loads((donors / "verification.json").read_text())
    if receipt["status"] != "passed":
        raise ValueError("Donor provenance replay is incomplete")
    out = args.root / "e1_tail_cross_cell_strict_20261204"
    out.mkdir(exist_ok=True)
    pilot = args.phase == "pilot"
    if not pilot and json.loads((out / "pilot.json").read_text())["fits"] != 2:
        raise ValueError("Two encoder pilots are required")
    source_file = args.root / "e1_tail_same_library_20261204/tail_experiments.txt"
    sources = source_file.read_text().split()
    groups = pd.read_csv(donors / "drawn_donors.tsv.gz", sep="\t").groupby("experiment", sort=False)
    folds, seeds = ([0], [0]) if pilot else (list(range(5)), list(range(3)))
    device, info = require_cuda()
    for enc, path in ENCODERS.items():
        cfg = json.loads((args.root / path / "f0_modern_bce_s0/modern_config.json").read_text())
        cfg.update(
            folds=",".join(map(str, folds)),
            tracks="neg2",
            exps_file=str(source_file),
            epochs=sys.maxsize,
        )
        (out / f"{enc}_{args.phase}_config.json").write_text(json.dumps(cfg, indent=2) + "\n")
        cfg = SimpleNamespace(**cfg)
        loader = CrossCellLoader(cfg)
        for source, target in loader.cell_pairs():
            name = source["experiment"]
            if not pilot or name == "SSB_K562":
                run_task(
                    out / enc / f"{name}.f{source['fold']}",
                    loader,
                    source,
                    target,
                    groups,
                    seeds,
                    cfg,
                    device,
                    info,
                )
        del loader
    if pilot:
        for enc in ENCODERS:
            with np.load(out / enc / "SSB_K562.f0/s0.npz") as result:
                if int(result["stopped_epoch"]) - int(result["best_epoch"]) != 20:
                    raise RuntimeError("Pilot did not reach patience")
        fits = 2
    else:
        fits = aggregate(out, sources, folds, seeds, device)
        if fits != len(sources) * len(folds) * len(seeds) * len(ENCODERS):
            raise ValueError("Incomplete encoder panel")
    (out / (args.phase + ".json")).write_text(
        json.dumps(
            dict(
                status="passed",
                fits=fits,
                folds=folds,
                seeds=seeds,
                cuda=info,
                checkpoint_replay="all_validation_and_test_logits",
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
