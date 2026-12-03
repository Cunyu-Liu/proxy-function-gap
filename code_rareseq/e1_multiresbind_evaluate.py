"""Pair multi-task predictions with the two frozen encoders and Pysster on identical target rows."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import average_precision_score, roc_auc_score

from e1_cross_cell_donors import rank_metrics
from e1_frozen_baselines import require_cuda
from e1_multiresbind import ResidualBind, expand, independent_forward, load_inputs
from e1_pysster_verify import interval


METRICS = ("ap", "ap50", "auroc")


def checked_metrics(y, p, device):
    result = rank_metrics(y, p, device)
    counts = np.bincount(y, minlength=2)
    reference = [
        average_precision_score(y, p),
        average_precision_score(y, p, sample_weight=1 / counts[y]),
        roc_auc_score(y, p),
    ]
    np.testing.assert_allclose(result, reference, atol=1e-12, rtol=0)
    return result


def comparators(root, source, fold, seed, ids, y, rows, selected):
    strict = root / "e1_tail_cross_cell_strict_20261204"
    for enc in ("rnafm", "rinalmo"):
        folder = strict / enc / f"{source}.f{fold}"
        with np.load(folder / "retrieval.npz") as ref:
            np.testing.assert_array_equal(ref["test_id"][rows], ids)
            np.testing.assert_array_equal(ref["test_y"][rows], y)
            k = selected.loc[(enc, source, fold)]
            index = np.flatnonzero(ref["ks"] == k).item()
            yield "knn_" + enc, ref["test"][index, rows]
        with np.load(folder / f"s{seed}.npz") as h:
            yield "head_" + enc, h["test"][rows]
    folder = root / "e1_tail_pysster_strict_20261204" / f"{source}.f{fold}" / f"s{seed}"
    with np.load(folder / "predictions.npz") as cnn:
        np.testing.assert_array_equal(cnn["test_id"][rows], ids)
        np.testing.assert_array_equal(cnn["test_y"][rows], y)
        yield "pysster101", cnn["test_p"][rows]


def representative_rows(ids, indices, labels, starts):
    centers = pd.Series(ids).str.split("|", regex=False).str[2].astype(np.int64).to_numpy()
    offset = centers - starts[indices]
    if np.any((offset < 0) | (offset >= 50)):
        raise ValueError("Target center outside its assigned 50-nt tile")
    # Positions 0..49 are symmetric about 24.5. Sort ties by coordinate and then input row.
    order = np.lexsort((np.arange(len(indices)), centers, np.abs(2 * offset - 49), indices))
    first = np.r_[True, np.diff(indices[order]) != 0]
    if np.any(np.diff(labels[order])[~first[1:]]):
        raise ValueError("Conflicting labels in a target tile")
    return np.sort(order[first])


def evaluate(root, work, results, cell, fold, seed, names, sources, data, codes, device, choices, starts):
    folder = results / "models" / f"{cell}.f{fold}.s{seed}"
    info = json.loads((folder / "verified.json").read_text())
    if info["stopped_epoch"] - info["best_epoch"] != 15:
        raise ValueError(f"Invalid patience at {folder}")
    model = ResidualBind(len(names)).to(device)
    model.load_state_dict(torch.load(folder / "best.pt", map_location=device, weights_only=True))
    model.eval()
    records = []
    for source in sources:
        if not source.endswith("_" + cell):
            continue
        rbp = source.rsplit("_", 1)[0]
        column = names.index(rbp)
        with np.load(work / f"{source}.f{fold}.target.npz") as target:
            idx = target["indices"]
            y = target["y"]
            ids = target["ids"]
            rows = target["rows"]
        unique, inverse = np.unique(idx, return_inverse=True)
        series = []
        with torch.no_grad():
            for ix in torch.as_tensor(unique, device=device).split(256):
                series.append(model(expand(data[ix], codes))[:, column].cpu().numpy())
        score = np.concatenate(series)[inverse]
        taken = np.linspace(0, len(idx) - 1, 4, dtype=int)
        ref = independent_forward(model, data[torch.as_tensor(idx[taken], device=device)].cpu().numpy())[
            :, column
        ]
        np.testing.assert_allclose(
            torch.sigmoid(torch.from_numpy(ref)).numpy(),
            torch.sigmoid(torch.from_numpy(score[taken]).double()).numpy(),
            atol=3e-4,
            rtol=0,
        )
        # Store logits, retaining the resolution of each model's original ranking.
        out = folder / f"{source}.target.npz"
        tmp = folder / f"{source}.target.partial.npz"
        np.savez_compressed(tmp, ids=ids, labels=y, logits=score, tile=idx)
        tmp.replace(out)
        with np.load(out) as stored:
            np.testing.assert_array_equal(stored["ids"], ids)
            np.testing.assert_array_equal(stored["logits"], score)
        representatives = representative_rows(ids, idx, y, starts)
        if len(representatives) != len(unique):
            raise ValueError("Representative-row panel lost a target tile")
        selection = {"windows": np.arange(len(y)), "tiles": representatives}
        multi = {unit: checked_metrics(y[ix], score[ix], device) for unit, ix in selection.items()}
        for baseline, prediction in comparators(root, source, fold, seed, ids, y, rows, choices):
            for unit, ix in selection.items():
                other = checked_metrics(y[ix], prediction[ix], device)
                record = dict(
                    unit=unit,
                    source=source,
                    rbp=rbp,
                    fold=fold,
                    seed=seed,
                    baseline=baseline,
                    windows=len(ix),
                    positives=int(y[ix].sum()),
                    tiles=len(unique),
                )
                for tag, values in (
                    ("multi", multi[unit]),
                    ("baseline", other),
                    ("delta", multi[unit] - other),
                ):
                    record.update({tag + "_" + m: v for m, v in zip(METRICS, values)})
                records.append(record)
    return records


def summarize(frame, results, name):
    frame.to_csv(results / f"{name}_tasks.tsv", sep="\t", index=False)
    numeric = [c for c in frame if c.startswith(("multi_", "baseline_", "delta_"))]
    unit = frame.groupby(["baseline", "rbp"])[numeric].mean().reset_index()
    unit.to_csv(results / f"{name}_per_rbp.tsv", sep="\t", index=False)
    summary = []
    for baseline, g in unit.groupby("baseline"):
        r = dict(baseline=baseline, proteins=len(g), **g[numeric].mean().to_dict())
        for m in METRICS:
            k = "delta_" + m
            r[k + "_lo"], r[k + "_hi"] = interval(g[k].to_numpy())
            r[k + "_positive"] = int((g[k] > 0).sum())
        summary.append(r)
    pd.DataFrame(summary).to_csv(results / f"{name}_summary.tsv", sep="\t", index=False)
    print(
        pd.DataFrame(summary)[
            ["baseline", "multi_ap50", "baseline_ap50", "delta_ap50", "delta_ap50_lo", "delta_ap50_hi"]
        ].to_string(index=False),
        flush=True,
    )


def compare_region_orders(work, phase):
    original = work / "reference_order"
    if not all((folder / f"{phase}.json").exists() for folder in (work, original)):
        return
    for name in (phase, phase + "_tiles"):
        key = ["rbp", "source", "fold", "seed"]
        paired = []
        for folder in (work, original):
            panel = pd.read_csv(folder / f"{name}_tasks.tsv", sep="\t")
            paired.append(panel[panel.baseline == "pysster101"].set_index(key).sort_index())
        aligned, reference = paired
        pd.testing.assert_index_equal(aligned.index, reference.index)
        for column in ["positives", "windows", "tiles", *["baseline_" + m for m in METRICS]]:
            np.testing.assert_array_equal(aligned[column], reference[column])
        contrast = aligned.copy()
        contrast["baseline"] = "author_reference_order"
        for m in METRICS:
            contrast["baseline_" + m] = reference["multi_" + m]
            contrast["delta_" + m] = aligned["multi_" + m] - reference["multi_" + m]
        summarize(contrast.reset_index(), original, name + "_rna_minus_reference")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--phase", choices=["pilot", "full"], required=True)
    p.add_argument("--region-order", choices=["rna", "reference"], default="rna")
    a = p.parse_args()
    work = a.root / "e1_multiresbind_cross_cell_20261204"
    results = work if a.region_order == "rna" else work / "reference_order"
    strict = a.root / "e1_tail_cross_cell_strict_20261204"
    choices = (
        pd.read_csv(strict / "source_validation.tsv", sep="\t")
        .query("k==selected_k")
        .set_index(["encoder", "source", "fold"])
        .k
    )
    names = (work / "rbps.txt").read_text().split()
    sources = sorted(pd.read_csv(work / "target_coverage.tsv", sep="\t").source.unique())
    device, info = require_cuda()
    data = load_inputs(work, a.region_order, device)
    starts = pd.read_csv(work / "tiles.tsv.gz", sep="\t", usecols=["tile_start"]).tile_start.to_numpy()
    codes = torch.cat([torch.eye(4, device=device), torch.full((1, 4), 0.25, device=device)])
    pilot = a.phase == "pilot"
    records = []
    for cell in ("HepG2", "K562"):
        for f in range(1 if pilot else 5):
            for seed in range(1 if pilot else 3):
                records.extend(
                    evaluate(
                        a.root,
                        work,
                        results,
                        cell,
                        f,
                        seed,
                        names,
                        sources,
                        data,
                        codes,
                        device,
                        choices,
                        starts,
                    )
                )
    models = 2 if pilot else 30
    if len(records) != models * 9 * 5 * 2:
        raise ValueError("Incomplete two-direction paired score matrix")
    frame = pd.DataFrame(records)
    for unit in ("windows", "tiles"):
        summarize(frame[frame.unit == unit], results, a.phase if unit == "windows" else a.phase + "_tiles")
    (results / (a.phase + ".json")).write_text(
        json.dumps(
            dict(
                status="passed",
                source_models=models,
                paired_baseline_scores=len(frame) // 2,
                paired_tile_sensitivity_scores=len(frame) // 2,
                independent_target_probabilities=models * 9 * 4,
                cuda=info,
            ),
            indent=2,
        )
        + "\n"
    )

    compare_region_orders(work, a.phase)


if __name__ == "__main__":
    main()
