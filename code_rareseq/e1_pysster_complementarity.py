"""Evaluate source-validation rank blending and the preregistered negative-set interaction."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import average_precision_score, roc_auc_score

from e1_frozen_baselines import require_cuda


def percentiles(reference, values, device):
    """Use midranks for ties, including at the edges of the validation range."""
    ref = torch.as_tensor(reference, dtype=torch.float64, device=device).sort().values
    query = torch.as_tensor(values, dtype=torch.float64, device=device).contiguous()
    left = torch.searchsorted(ref, query)
    right = torch.searchsorted(ref, query, right=True)
    return (left + right).double() / (2 * len(ref))


def frozen_rows(folder, split, sources):
    chunks = pd.read_csv(
        folder / f"modern_{split}_predictions.tsv.gz",
        sep="\t",
        usecols=["experiment", "track", "window_id", "label", "score"],
        dtype={"score": np.float32},
        chunksize=100_000,
    )
    rows = pd.concat([chunk[chunk.experiment.isin(sources)] for chunk in chunks])
    return rows.groupby(["experiment", "track"], sort=False)


def paired_head(cnn, split, ids, labels, logits):
    np.testing.assert_array_equal(cnn[split + "_id"], ids)
    np.testing.assert_array_equal(cnn[split + "_y"], labels)
    if not np.isfinite(logits).all():
        raise ValueError(f"Invalid archived head scores in {split}")
    return logits


def measures(y, score):
    return np.array([average_precision_score(y, score), roc_auc_score(y, score)])


def compare_split(cnn, split, head, validation_head, selected, device):
    labels = cnn[split + "_y"]
    cnn_scores = cnn[split + "_p"]
    q_head = percentiles(validation_head, head, device)
    q_cnn = percentiles(cnn["val_p"], cnn_scores, device)
    blend = ((q_head + q_cnn) / 2).cpu().numpy()
    values = {
        "head": measures(labels, head),
        "cnn": measures(labels, cnn_scores),
        "blend": measures(labels, blend),
    }
    values["selected"] = values[selected]
    for name in ("selected", "head", "cnn"):
        values["blend_minus_" + name] = values["blend"] - values[name]
    return {
        f"{name}_{metric}": value
        for name, pair in values.items()
        for metric, value in zip(("ap", "auroc"), pair)
    }


def interval(values):
    # The same resampling schedule is used for every nine-protein comparison.
    if len(values) < 2:
        return np.nan, np.nan
    rng = np.random.default_rng(20261203)
    draws = rng.choice(np.asarray(values), size=(10_000, len(values)), replace=True)
    return np.quantile(draws.mean(axis=1), [0.025, 0.975])


def summarize(rows, accepted, out):
    keys = ["split", "track", "encoder"]
    metrics = [col for col in rows if col.endswith(("_ap", "_auroc"))]
    units = rows.groupby(keys + ["rbp"])[metrics].mean().reset_index()
    units.to_csv(out / "per_rbp.tsv", sep="\t", index=False)
    summary = []
    for key, group in units.groupby(keys):
        result = dict(zip(keys, key), n_rbp=len(group))
        for metric in metrics:
            values = group[metric]
            result[metric] = values.mean()
            if metric.startswith("blend_minus_"):
                result[metric + "_lo"], result[metric + "_hi"] = interval(values)
                result[metric + "_positive"] = int((values > 0).sum())
        summary.append(result)
    pd.DataFrame(summary).to_csv(out / "summary.tsv", sep="\t", index=False)
    interaction = accepted.query("split in ('test','cross')").pivot(
        index=["split", "encoder", "rbp", "source", "fold", "seed"], columns="track", values="delta_ap"
    )
    per_rbp = (
        (interaction.neg2 - interaction.neg1c)
        .groupby(["split", "encoder", "rbp"])
        .mean()
        .rename("interaction_ap")
        .reset_index()
    )
    per_rbp.to_csv(out / "interaction_per_rbp.tsv", sep="\t", index=False)
    stats = []
    for (split, encoder), group in per_rbp.groupby(["split", "encoder"]):
        values = group.interaction_ap
        lo, hi = interval(values)
        stats.append((split, encoder, len(group), values.mean(), lo, hi, (values > 0).sum()))
    pd.DataFrame(
        stats, columns=["split", "encoder", "n_rbp", "interaction_ap", "lo", "hi", "n_positive"]
    ).to_csv(out / "interaction.tsv", sep="\t", index=False)


def evaluate(args):
    root = args.root
    base = root / "e1_tail_pysster101_20261204"
    if args.panel == "screen":
        acceptance, folds, seeds = "fold0_seed0", [0], [0]
    else:
        acceptance, folds, seeds = "five_fold_three_seed", [1, 2, 3, 4], [0, 1, 2]
    receipt = json.loads((base / acceptance / "verification.json").read_text())
    if (
        receipt["status"] != "passed"
        or not set(folds) <= set(receipt["folds"])
        or not set(seeds) <= set(receipt["seeds"])
    ):
        raise ValueError("Source CNN panel has not passed the independent checks")
    out = base / ("blend_" + args.panel)
    out.mkdir(exist_ok=True)
    sources = (root / "e1_tail_same_library_20261204/tail_experiments.txt").read_text().split()
    accepted = pd.read_csv(base / acceptance / "tasks.tsv", sep="\t")
    accepted = accepted[accepted.fold.isin(folds) & accepted.seed.isin(seeds)]
    indices = ["source", "fold", "track", "seed", "split", "encoder"]
    expected = accepted.set_index(indices, verify_integrity=True)
    bases = {
        "rnafm": root / "e1_main_strict3train_p20_v2",
        "rinalmo": root / "e1_rinalmo_main_strict3train_p20_v1/main",
    }
    ext = root / "e5/ecclip_panel/ssb_matched"
    validation, results = [], []
    device, info = require_cuda()
    for encoder, folder in bases.items():
        for fold in folds:
            for seed in seeds:
                run = folder / f"f{fold}_modern_bce_s{seed}"
                val = frozen_rows(run, "val", sources)
                own = frozen_rows(run, "test", sources)
                for source in sources:
                    rbp = source.rsplit("_", 1)[0]
                    for track in ("neg1c", "neg2"):
                        key = dict(
                            rbp=rbp, source=source, fold=fold, seed=seed, encoder=encoder, track=track
                        )
                        cnn_path = base / f"f{fold}_s{seed}/{source}.{track}/predictions.npz"
                        with np.load(cnn_path) as cnn:

                            def scores_from_table(table, split):
                                frame = table.get_group((source, track))
                                return paired_head(
                                    cnn, split, frame.window_id, frame.label, frame.score.to_numpy()
                                )

                            val_head = scores_from_table(val, "val")
                            head_ap = average_precision_score(cnn["val_y"], val_head)
                            cnn_ap = average_precision_score(cnn["val_y"], cnn["val_p"])
                            selected = "head" if head_ap >= cnn_ap else "cnn"
                            validation.append(
                                dict(key, head_val_ap=head_ap, cnn_val_ap=cnn_ap, selected=selected)
                            )
                            inputs = {"test": scores_from_table(own, "test")}
                            other = {
                                "cross": root
                                / "e1_tail_cross_cell_20261204"
                                / encoder
                                / f"{source}.f{fold}.{track}.npz"
                            }
                            if rbp == "SSB" and track == "neg2":
                                other["hek"] = ext / f"scores_{encoder}/{source}.f{fold}.npz"
                            for split, path in other.items():
                                with np.load(path) as archive:
                                    inputs[split] = paired_head(
                                        cnn,
                                        split,
                                        archive["ids"],
                                        archive["label"],
                                        archive["head"][seed],
                                    )
                            for split, raw in inputs.items():
                                result = compare_split(cnn, split, raw, val_head, selected, device)
                                previous = expected.loc[(source, fold, track, seed, split, encoder)]
                                for metric in ("head_ap", "head_auroc", "cnn_ap", "cnn_auroc"):
                                    np.testing.assert_allclose(
                                        result[metric],
                                        previous[metric],
                                        rtol=0,
                                        atol=2e-7,
                                        err_msg=str(key),
                                    )
                                results.append(
                                    dict(key, split=split, selected=selected, n_test=len(raw), **result)
                                )
                print("REPLAYED", encoder, fold, seed, flush=True)
    rows = pd.DataFrame(results)
    if len(rows) != len(expected) or len(validation) != len(sources) * 2 * len(bases) * len(folds) * len(
        seeds
    ):
        raise ValueError("Incomplete paired score panel")
    rows.to_csv(out / "tasks.tsv", sep="\t", index=False)
    pd.DataFrame(validation).to_csv(out / "source_validation.tsv", sep="\t", index=False)
    summarize(rows, accepted, out)
    (out / "verification.json").write_text(
        json.dumps(
            dict(
                status="passed",
                panel=args.panel,
                folds=folds,
                seeds=seeds,
                cuda=info,
                sources=len(sources),
                task_rows=len(rows),
                component_metrics_replayed=4 * len(rows),
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--panel", choices=["screen", "prospective"], required=True)
    evaluate(parser.parse_args())
