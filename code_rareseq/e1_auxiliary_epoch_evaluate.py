"""Separate equal-epoch, subsequent-training and replay differences in the auxiliary-gradient pilot."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch

from e1_frozen_baselines import require_cuda
from e1_multiresbind import ResidualBind, expand, independent_forward
from e1_multiresbind_evaluate import METRICS, checked_metrics, representative_rows
from e1_multiresbind_specificity import predict
from e1_pysster_verify import interval
from e5_multiresbind_external import bootstrap
from e5_multiresbind_external_data import ASSAYS


CONTRASTS = {
    "common_epoch": ("anchor", "blocked"),
    "subsequent_training": ("replay_best", "anchor"),
    "archived_minus_replay": ("original", "replay_best"),
    "original_total": ("original", "blocked"),
}


def metric_rows(y, scores, device):
    absolute = {k: checked_metrics(y, v, device) for k, v in scores.items()}
    changes = {k: absolute[a] - absolute[b] for k, (a, b) in CONTRASTS.items()}
    np.testing.assert_allclose(
        changes["common_epoch"] + changes["subsequent_training"] + changes["archived_minus_replay"],
        changes["original_total"],
        atol=1e-12,
        rtol=0,
    )
    return [dict(contrast=k, **dict(zip(METRICS, diff))) for k, diff in changes.items()]


def score_pair(models, data, ids, column, codes):
    unique, inverse = np.unique(ids, return_inverse=True)
    idx = torch.as_tensor(unique, device=data.device)
    scores = {}
    for name, model in models.items():
        logits = predict(model, data, idx, codes)[:, column]
        probe = np.linspace(0, len(idx) - 1, 8, dtype=int)
        other = independent_forward(model, data[idx[probe]].cpu().numpy())[:, column]
        np.testing.assert_allclose(
            torch.sigmoid(logits[probe].double()).cpu().numpy(),
            torch.sigmoid(torch.from_numpy(other)).numpy(),
            atol=3e-4,
            rtol=0,
        )
        scores[name] = logits.cpu().numpy()[inverse]
    return scores


@torch.no_grad()
def validation_losses(path, data, codes, cell, models, names, targets):
    with np.load(path / f"{cell}.f0.splits.npz") as fold:
        ids = fold["val"]
    labels = np.load(path / f"{cell}.labels.npy", mmap_mode="r")
    mask = np.array([r in targets for r in names])
    rows = []
    for name, model in models.items():
        total = torch.zeros(len(names), dtype=torch.float64, device=data.device)
        for i in range(0, len(ids), 256):
            batch = ids[i : i + 256]
            logits = model(expand(data[batch], codes))
            y = torch.as_tensor(labels[batch], device=data.device, dtype=logits.dtype)
            total += torch.nn.functional.binary_cross_entropy_with_logits(logits, y, reduction="none").sum(
                0, dtype=torch.float64
            )
        bce = (total / len(ids)).cpu().numpy()
        rows.append(
            dict(
                cell=cell,
                state=name,
                tiles=len(ids),
                tail_bce=bce[mask].mean(),
                auxiliary_bce=bce[~mask].mean(),
                all_bce=bce.mean(),
            )
        )
    return rows


def read_model(file, device):
    model = ResidualBind(73).to(device)
    model.load_state_dict(torch.load(file, map_location=device, weights_only=True))
    return model.eval()


def internal(work, blocked, cell, data, codes, models, names, targets, starts):
    rows = []
    for rbp in targets:
        source = f"{rbp}_{cell}"
        rel = Path("models") / f"{cell}.f0.s0" / f"{source}.target.npz"
        with np.load(work / rel) as full, np.load(blocked / rel) as cut:
            for key in ("ids", "labels", "tile"):
                np.testing.assert_array_equal(full[key], cut[key])
            ids, y, tile = cut["ids"], cut["labels"], cut["tile"]
            scores = dict(original=full["logits"], blocked=cut["logits"])
        scores.update(score_pair(models, data, tile, names.index(rbp), codes))
        np.savez_compressed(blocked / "matched_epoch" / rel, ids=ids, tile=tile, labels=y, **scores)
        for unit, take in (
            ("windows", np.arange(len(y))),
            ("tiles", representative_rows(ids, tile, y, starts)),
        ):
            for r in metric_rows(y[take], {k: v[take] for k, v in scores.items()}, data.device):
                rows.append(dict(cell=cell, rbp=rbp, unit=unit, n=len(take), **r))
    return rows


def external(atlas, blocked, cell, codes, models, names):
    rows = []
    for rbp, (_, assay) in ASSAYS.items():
        folder = atlas / rbp
        pairs = pd.read_csv(folder / "pairs.tsv.gz", sep="\t").query("retained and fold == 0")
        rel = Path("external") / rbp / f"{rbp}_{cell}.f0.npz"
        with np.load(blocked / rel) as stored:
            np.testing.assert_array_equal(pairs.pair_id, stored["pair_id"])
            np.testing.assert_array_equal(pairs.gene, stored["genes"])
            y = stored["y"]
            np.testing.assert_array_equal(y, np.repeat([1, 0], len(pairs)))
            scores = {k: stored[k][0] for k in ("blocked", "original")}
        data = torch.as_tensor(np.load(folder / "inputs.npy"), device=codes.device)
        tile = np.r_[pairs.pos_tile, pairs.neg_tile]
        scores.update(score_pair(models, data, tile, names.index(rbp), codes))
        dest = blocked / "matched_epoch" / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        genes = pairs.gene.to_numpy(dtype=str)
        np.savez_compressed(dest, pair_id=pairs.pair_id, genes=genes, y=y, **scores)
        for r in metric_rows(y, scores, codes.device):
            a, b = CONTRASTS[r["contrast"]]
            obs, ci = bootstrap([dict(gene=genes, y=y, multi=[scores[a]], heads=[scores[b]])], codes.device)
            np.testing.assert_allclose(obs, [r["ap"], r["auroc"]], atol=1e-12, rtol=0)
            rows.append(
                dict(
                    cell=cell,
                    rbp=rbp,
                    assay=assay,
                    pairs=len(genes),
                    genes=len(np.unique(genes)),
                    ap_lo=ci[0, 0],
                    ap_hi=ci[1, 0],
                    auroc_lo=ci[0, 1],
                    auroc_hi=ci[1, 1],
                    **r,
                )
            )
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    args = parser.parse_args()
    work = args.root / "e1_multiresbind_cross_cell_20261204"
    blocked = work / "auxiliary_gradient"
    out = blocked / "matched_epoch"
    names = (work / "rbps.txt").read_text().split()
    targets = json.loads((blocked / "gradient_probe.json").read_text())["targets"]
    starts = pd.read_csv(work / "tiles.tsv.gz", sep="\t", usecols=["tile_start"]).tile_start.to_numpy()
    device, hw = require_cuda()
    codes = torch.cat([torch.eye(4, device=device), torch.full((1, 4), 0.25, device=device)])
    data = torch.as_tensor(np.load(work / "inputs.npy"), device=device)
    rows, ext, checks, losses = [], [], [], []
    for cell in ("HepG2", "K562"):
        rel = Path("models") / f"{cell}.f0.s0"
        full, cut, redo = [
            json.loads((p / rel / "verified.json").read_text()) for p in (work, blocked, out)
        ]
        for receipt in (full, cut, redo):
            if receipt["status"] != "passed" or receipt["stopped_epoch"] - receipt["best_epoch"] != 15:
                raise ValueError(f"Incomplete pilot model for {cell}")
        anchor = cut["best_epoch"]
        models = dict(
            anchor=read_model(out / rel / f"epoch_{anchor}.pt", device),
            replay_best=read_model(out / rel / "best.pt", device),
        )
        archived = dict(
            original=read_model(work / rel / "best.pt", device),
            blocked=read_model(blocked / rel / "best.pt", device),
        )
        hist = pd.read_csv(out / rel / "trajectory.tsv", sep="\t")
        expected = dict(
            original=full["full_source_val_bce"],
            blocked=cut["full_source_val_bce"],
            replay_best=redo["full_source_val_bce"],
            anchor=hist.loc[hist.epoch == anchor, "validation_bce_replayed"].item(),
        )
        for row in validation_losses(work, data, codes, cell, {**archived, **models}, names, targets):
            np.testing.assert_allclose(row["all_bce"], expected[row["state"]], atol=1e-7, rtol=0)
            losses.append(row)
        new = models["replay_best"].state_dict()
        same = all(torch.equal(v, new[k]) for k, v in archived["original"].state_dict().items())
        checks.append(
            dict(
                cell=cell,
                anchor=anchor,
                archived_best=full["best_epoch"],
                replay_best=redo["best_epoch"],
                archived_stop=full["stopped_epoch"],
                replay_stop=redo["stopped_epoch"],
                identical_best_weights=same,
                common_epochs=int(hist.dropna().shape[0]),
                max_common_val_bce_difference=(hist.validation_bce_archived - hist.validation_bce_replayed)
                .abs()
                .max(),
            )
        )
        rows.extend(internal(work, blocked, cell, data, codes, models, names, targets, starts))
        ext.extend(
            external(args.root / "e5/external_multiresbind_20261204", blocked, cell, codes, models, names)
        )
    tasks = pd.DataFrame(rows)
    by_rbp = tasks.groupby(["unit", "contrast", "rbp"], as_index=False)[list(METRICS)].mean()
    summary = []
    for (unit, contrast), group in by_rbp.groupby(["unit", "contrast"]):
        row = dict(unit=unit, contrast=contrast, proteins=len(group))
        for m in METRICS:
            row[m] = group[m].mean()
            row[m + "_lo"], row[m + "_hi"] = interval(group[m])
            row[m + "_positive"] = int((group[m] > 0).sum())
        summary.append(row)
    total = tasks.query("contrast == 'original_total'").copy()
    total["source"] = total.rbp + "_" + total.cell
    old = pd.read_csv(blocked / "pilot_internal_tasks.tsv", sep="\t")
    joined = total.merge(old, on=["source", "unit"], validate="one_to_one")
    if len(joined) != 36 or len(ext) != 16:
        raise ValueError("Incomplete paired evaluation")
    for m in METRICS:
        np.testing.assert_allclose(joined[m], -joined["delta_" + m], atol=1e-12, rtol=0)
    for filename, frame in dict(
        internal_tasks=tasks,
        per_rbp=by_rbp,
        internal_summary=summary,
        external_summary=ext,
        source_validation=losses,
        replay_checks=checks,
    ).items():
        pd.DataFrame(frame).to_csv(out / f"{filename}.tsv", sep="\t", index=False)
    (out / "evaluation.json").write_text(
        json.dumps(
            dict(
                status="passed",
                fold=0,
                seed=0,
                cells=2,
                proteins=len(targets),
                external_source_assays=4,
                cuda=hw,
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
