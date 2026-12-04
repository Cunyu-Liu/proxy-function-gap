"""Replay CAFA protein-centric F from frozen BCE checkpoints and the original kNN library."""

import argparse
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import torch
from scipy.special import expit

from cafa3_esmc_baselines import Cafa3Run, THRESHOLDS, f_score_cutoffs, metric_at_threshold


def counts_on_grid(probabilities, positive, cutoffs):
    values = torch.from_numpy(np.ascontiguousarray(probabilities)).cuda()
    if not torch.isfinite(values).all():
        raise ValueError("Non-finite probability on the evaluation grid")
    bins = torch.bucketize(values, cutoffs, right=True)
    width = len(cutoffs) + 1
    offsets = torch.arange(len(values), device=values.device)[:, None] * width
    encoded = bins + offsets
    truth = positive.tocoo()

    def cumulative(keys):
        hist = torch.bincount(keys.reshape(-1), minlength=len(values) * width).reshape(len(values), width)
        return hist[:, 1:].flip([1]).cumsum(1).flip([1]).int().cpu().numpy()

    return cumulative(encoded), cumulative(encoded[truth.row, truth.col])


def curve(truth, predicted, correct, thresholds=THRESHOLDS):
    total = truth[:, None]
    valid = total > 0
    covered = (predicted > 0) & valid
    den = covered.sum(axis=0)
    pr_sum = np.divide(correct, predicted, out=np.zeros_like(correct, dtype=float), where=covered).sum(axis=0)
    pr = np.divide(pr_sum, den, out=np.zeros_like(pr_sum), where=den > 0)
    rc = (correct[valid[:, 0]] / total[valid[:, 0]]).mean(axis=0) if valid.any() else np.full_like(pr, np.nan)
    f = np.divide(2 * pr * rc, pr + rc, out=np.zeros_like(pr), where=pr + rc > 0)
    old = np.divide(
        2 * correct, predicted + total, out=np.zeros_like(correct, dtype=float), where=predicted + total > 0
    ).mean(axis=0)
    return pd.DataFrame(
        dict(
            threshold=thresholds,
            f=f if valid.any() else np.nan,
            precision=pr,
            recall=rc,
            f_covered=den,
            f_evaluable=int(valid.sum()),
            legacy_macro_f1=old,
        )
    )


def load_predictor(run, source, seed, tau):
    if seed != "knn":
        checkpoint = torch.load(source / f"bce_seed{seed}.pt", map_location="cpu", weights_only=False)
        np.testing.assert_array_equal(checkpoint["active_indices"], np.flatnonzero(run.active))
        if checkpoint["seed"] != seed:
            raise ValueError("Checkpoint seed mismatch")
        model = torch.nn.Linear(960, int(run.active.sum())).cuda().eval()
        model.load_state_dict(checkpoint["state_dict"])

        def predict(batch):
            logits = model(batch).float().cpu().numpy()
            return expit(logits - tau * run.log_prior[run.active]).astype(np.float32)

    else:
        train = torch.nn.functional.normalize(
            torch.from_numpy(np.asarray(run.x["t0"][run.train_index], dtype=np.float32)).cuda(), dim=1
        )
        labels = run.y_train[:, run.active].tocsr()

        def predict(batch):
            similarity, neighbors = (torch.nn.functional.normalize(batch, dim=1) @ train.T).topk(20, dim=1)
            weights = (similarity.clamp(min=0) + 1e-6).cpu().numpy()
            neighbors = neighbors.cpu().numpy()
            result = np.empty((len(batch), labels.shape[1]), dtype=np.float32)
            for start in range(0, len(batch), 16):
                ids = neighbors[start : start + 16]
                w = weights[start : start + 16]
                rows = labels[ids.ravel()].toarray().astype(np.float32).reshape(*ids.shape, -1)
                result[start : start + len(ids)] = (rows * w[..., None]).sum(1) / w.sum(1, keepdims=True)
            return result

    return predict


def score_split(run, predict, split, indices, y, thresholds):
    cutoffs = torch.from_numpy(f_score_cutoffs(thresholds)).cuda()
    pred, tp = [], []
    active_truth = y[:, run.active].tocsr()
    for start in range(0, len(indices), 512):
        where = indices[start : start + 512]
        inputs = torch.from_numpy(np.asarray(run.x[split][where], dtype=np.float32)).cuda()
        probability = predict(inputs)
        n, c = counts_on_grid(probability, active_truth[start : start + len(where)], cutoffs)
        if start == 0:
            # Include inactive true labels in the independent per-protein recall denominator.
            m = min(8, len(where))
            all_scores = np.zeros((m, len(run.active)), dtype=np.float32)
            all_scores[:, run.active] = probability[:m]
            middle = (len(thresholds) - 1) // 2
            reference = metric_at_threshold(y[:m], all_scores, run.information_content, thresholds[middle])
            sample = curve(np.asarray(y[:m].getnnz(axis=1)), n[:m], c[:m], thresholds).iloc[middle]
            np.testing.assert_allclose(sample.f, reference["fmax_at_val_threshold"], atol=1e-12)
        pred.append(n)
        tp.append(c)
    return np.asarray(y.getnnz(axis=1)), np.concatenate(pred), np.concatenate(tp)


def selected_rows(run, arrays, threshold):
    rows = []
    for role, ids in run.role_indices.items():
        subsets = [("role", role, ids)]
        for flag in (0, 1):
            subsets.append(("exact_overlap", str(flag), ids[run.exact_overlap[ids] == bool(flag)]))
        for bucket in np.unique(run.homology_bucket[ids]):
            subsets.append(("homology_bucket", bucket, ids[run.homology_bucket[ids] == bucket]))
        for name, value, ix in subsets:
            if len(ix):
                row = curve(*(v[ix] for v in arrays), thresholds=threshold).iloc[0].to_dict()
                rows.append(dict(split="t1", role=role, slice_type=name, slice_value=value, **row))
    return rows


@torch.inference_mode()
def replay(root, data, fold, track, ontology):
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA is required to replay the frozen models")
    relative = Path(f"fold{fold}") / track / ontology
    source = root / "runs" / relative
    out = root / "protein_centric_f" / relative
    if (out / "corrected.json").is_file():
        return
    if not (source / ".complete").is_file():
        raise ValueError(f"Source run is incomplete: {source}")
    args = SimpleNamespace(
        data_dir=data, emb_dir=root / "embeddings", out=out, ontology=ontology, fold=fold, track=track
    )
    run = Cafa3Run(args)
    config = json.loads((source / "summary.json").read_text())
    grids, rows = [], []
    for seed in [0, 1, 2, "knn"]:
        predict = load_predictor(run, source, seed, config["selected_tau"])
        val = score_split(run, predict, "t0", run.val_index, run.y_val, THRESHOLDS)
        grid = curve(*val)
        model = "deep_knn" if seed == "knn" else "frozen_bce_la"
        seed_label = "deterministic" if seed == "knn" else str(seed)
        suffix = "knn" if seed == "knn" else f"seed{seed}"
        stored = pd.read_csv(source / f"validation_thresholds_{suffix}.tsv", sep="\t")
        np.testing.assert_allclose(stored.threshold, grid.threshold, atol=1e-12, rtol=0)
        ref = grid.f if config.get("protein_f_definition") else grid.legacy_macro_f1
        np.testing.assert_allclose(stored.fmax_at_val_threshold, ref, atol=1e-7, rtol=0)
        best = int(grid.f.idxmax())
        grids.append(grid.assign(model=model, seed=seed_label))
        picked = [
            dict(
                split="t0_proxy_test",
                role="ALL",
                slice_type="all",
                slice_value="all",
                **grid.iloc[best].to_dict(),
            )
        ]
        threshold = THRESHOLDS[best : best + 1]
        test = score_split(run, predict, "t1", np.arange(len(run.t1_ids)), run.y_t1, threshold)
        picked.extend(selected_rows(run, test, threshold))
        rows.extend(dict(model=model, seed=seed_label, **r) for r in picked)
        print(
            "F_REPLAY",
            relative,
            model,
            seed_label,
            "validation threshold",
            grid.threshold.iloc[best],
            "legacy validation threshold",
            stored.iloc[stored.fmax_at_val_threshold.idxmax()].threshold,
            flush=True,
        )
        del predict
    result = pd.DataFrame(rows)
    result.to_csv(out / "selected_f.tsv", sep="\t", index=False)
    pd.concat(grids).to_csv(out / "validation_f_grid.tsv", sep="\t", index=False)
    receipt = dict(
        status="passed",
        definition="harmonic_mean_of_protein_precision_and_recall",
        source=str(source),
        models=4,
        validation_grid_rows=400,
        selected_rows=len(rows),
        total_validation=len(run.val_index),
        annotated_validation=int((run.y_val.getnnz(axis=1) > 0).sum()),
        cuda=torch.cuda.get_device_name(0),
    )
    (out / "corrected.tmp").write_text(json.dumps(receipt, indent=2) + "\n")
    (out / "corrected.tmp").replace(out / "corrected.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--fold", type=int, required=True)
    parser.add_argument("--track", required=True)
    parser.add_argument("--ontology", required=True)
    a = parser.parse_args()
    replay(a.root, a.data, a.fold, a.track, a.ontology)
