"""Intervene on auxiliary gradients while retaining all 73 labels and their trained readouts."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from torch.nn import functional as F

from e1_frozen_baselines import require_cuda
from e1_multiresbind import ResidualBind, expand, fit
from e1_multiresbind_evaluate import METRICS, checked_metrics, representative_rows
from e1_pysster_verify import interval
from e5_multiresbind_external import bootstrap, multitask_scores
from e5_multiresbind_external_data import ASSAYS


def gradient_probe(work, out, names, targets, device, codes):
    columns = np.array([names.index(t) for t in targets])
    mask = torch.tensor([n in targets for n in names], device=device)
    raw = np.load(work / "inputs.npy", mmap_mode="r")
    records = []
    for cell in ("HepG2", "K562"):
        source = work / "models" / f"{cell}.f0.s0"
        model = ResidualBind(len(names)).to(device)
        model.load_state_dict(torch.load(source / "best.pt", map_location=device, weights_only=True))
        model.train()
        labels = np.load(work / f"{cell}.labels.npy", mmap_mode="r")
        with np.load(work / f"{cell}.f0.splits.npz") as sp:
            train = sp["train"]
        # Include an observed positive for every target, plus a fixed draw of ordinary source tiles.
        observed = labels[np.ix_(train, columns)]
        mandatory = train[observed.argmax(axis=0)]
        ids = np.unique(
            np.r_[mandatory, np.random.default_rng(20261204).choice(train, 128, replace=False)]
        )
        x = expand(torch.as_tensor(raw[ids], device=device), codes)
        y = torch.as_tensor(labels[ids], device=device).float()
        if not y[:, mask].any(dim=0).all():
            raise ValueError("A target is missing from the gradient probe")
        cfg = json.loads((source / "config.json").read_text())
        weight = torch.tensor(cfg["class_weights"], device=device)[y.argmax(1)]

        def loss(logits, columns):
            bce = F.binary_cross_entropy_with_logits(logits, y, reduction="none")
            return (bce[:, columns].sum(1) * weight).mean() / len(names)

        captured = []
        hook = model.output.register_forward_pre_hook(lambda layer, args: captured.append(args[0]))
        torch.manual_seed(20261204)
        blocked = model(x, mask)
        hook.remove()
        h = captured[0]
        normal = model.output(h)
        torch.testing.assert_close(blocked, normal, rtol=0, atol=0)
        parameters = (h, model.output.weight, model.output.bias)
        observed_grad = torch.autograd.grad(loss(blocked, slice(None)), parameters, retain_graph=True)
        ordinary_grad = torch.autograd.grad(loss(normal, slice(None)), parameters, retain_graph=True)
        target_grad = torch.autograd.grad(loss(normal, mask), h, retain_graph=True)[0]
        blocked_aux = torch.autograd.grad(loss(blocked, ~mask), h, retain_graph=True)[0]
        ordinary_aux = torch.autograd.grad(loss(normal, ~mask), h)[0]
        for got, expected in zip(observed_grad, (target_grad, *ordinary_grad[1:])):
            torch.testing.assert_close(got, expected, rtol=1e-5, atol=1e-7)
        if torch.count_nonzero(blocked_aux) or not torch.count_nonzero(ordinary_aux):
            raise ValueError("Auxiliary supervision did not change the shared gradient as specified")
        records.append(
            dict(
                source_cell=cell,
                source_tiles=len(ids),
                targets=int(mask.sum()),
                auxiliaries=int((~mask).sum()),
                max_logit_difference=0,
                head_weight_gradient_max_difference=float(
                    (ordinary_grad[1] - observed_grad[1]).abs().max()
                ),
                head_bias_gradient_max_difference=float(
                    (ordinary_grad[2] - observed_grad[2]).abs().max()
                ),
                shared_gradient_max_difference=float((observed_grad[0] - target_grad).abs().max()),
                auxiliary_shared_norm_original=float(ordinary_aux.norm()),
                auxiliary_shared_norm_blocked=float(blocked_aux.norm()),
            )
        )
    pd.DataFrame(records).to_csv(out / "gradient_probe.tsv", sep="\t", index=False)
    (out / "gradient_probe.json").write_text(
        json.dumps(dict(status="passed", cells=2, targets=targets), indent=2) + "\n"
    )
    print(pd.DataFrame(records).to_string(index=False), flush=True)


def metrics(y, blocked, original, device):
    a, b = [checked_metrics(y, p, device) for p in (blocked, original)]
    return {
        prefix + "_" + m: v
        for prefix, values in (("blocked", a), ("original", b), ("delta", a - b))
        for m, v in zip(METRICS, values)
    }


def summarize_internal(records, out, stage):
    tasks = pd.DataFrame(records)
    tasks.to_csv(out / f"{stage}_internal_tasks.tsv", sep="\t", index=False)
    cols = [c for c in tasks if c.endswith(("_ap", "_ap50", "_auroc"))]
    by_rbp = tasks.groupby(["unit", "rbp"])[cols].mean().reset_index()
    by_rbp.to_csv(out / f"{stage}_per_rbp.tsv", sep="\t", index=False)
    rows = []
    for unit, g in by_rbp.groupby("unit"):
        row = dict(unit=unit, proteins=len(g), **g[cols].mean().to_dict())
        for m in METRICS:
            k = "delta_" + m
            row[k + "_lo"], row[k + "_hi"] = interval(g[k].to_numpy())
            row[k + "_positive"] = int((g[k] > 0).sum())
        rows.append(row)
    pd.DataFrame(rows).to_csv(out / f"{stage}_internal_summary.tsv", sep="\t", index=False)


def internal(work, out, stage, names, targets, folds, seeds, device, codes):
    data = torch.as_tensor(np.load(work / "inputs.npy"), device=device)
    starts = pd.read_csv(work / "tiles.tsv.gz", sep="\t", usecols=["tile_start"]).tile_start.to_numpy()
    base_stage = "pilot" if stage == "pilot" else "full"
    ref = (
        pd.read_csv(work / f"{base_stage}_tasks.tsv", sep="\t")
        .query("baseline=='pysster101'")
        .set_index(["source", "fold", "seed"])
    )
    records = []
    for cell in ("HepG2", "K562"):
        for rbp in targets:
            source = rbp + "_" + cell
            for f in folds:
                with np.load(work / f"{source}.f{f}.target.npz") as t:
                    ids, tile, y = t["ids"], t["indices"], t["y"]
                blocked = multitask_scores(out, data, tile, cell, f, seeds, names.index(rbp), codes)
                representatives = representative_rows(ids, tile, y, starts)
                for seed, score in zip(seeds, blocked):
                    model_dir = f"models/{cell}.f{f}.s{seed}"
                    with np.load(work / model_dir / f"{source}.target.npz") as stored:
                        np.testing.assert_array_equal(ids, stored["ids"])
                        np.testing.assert_array_equal(tile, stored["tile"])
                        np.testing.assert_array_equal(y, stored["labels"])
                        original = stored["logits"]
                    np.savez_compressed(
                        out / model_dir / f"{source}.target.npz",
                        ids=ids,
                        tile=tile,
                        labels=y,
                        logits=score,
                    )
                    for unit, take in (("windows", np.arange(len(y))), ("tiles", representatives)):
                        row = metrics(y[take], score[take], original[take], device)
                        if unit == "windows":
                            for m in METRICS:
                                np.testing.assert_allclose(
                                    row["original_" + m],
                                    ref.loc[(source, f, seed), "multi_" + m],
                                    atol=1e-12,
                                    rtol=0,
                                )
                        records.append(
                            dict(source=source, rbp=rbp, fold=f, seed=seed, unit=unit, n=len(take), **row)
                        )
    if len(records) != 2 * len(targets) * 2 * len(folds) * len(seeds):
        raise ValueError("Incomplete internal panel")
    summarize_internal(records, out, stage)


def external(root, out, stage, names, folds, seeds, device, codes):
    atlas = root / "e5/external_multiresbind_20261204"
    base_stage = "pilot" if stage == "pilot" else "full"
    ref = (
        pd.read_csv(atlas / f"{base_stage}_tasks.tsv", sep="\t")
        .query("encoder=='rnafm'")
        .set_index(["source", "fold", "seed"])
    )
    tasks, summary = [], []
    for rbp, (_, assay) in ASSAYS.items():
        folder = atlas / rbp
        dest = out / "external" / rbp
        dest.mkdir(exist_ok=True, parents=True)
        pairs = pd.read_csv(folder / "pairs.tsv.gz", sep="\t").query("retained")
        data = torch.as_tensor(np.load(folder / "inputs.npy"), device=device)
        for cell in ("HepG2", "K562"):
            source = rbp + "_" + cell
            blocks = []
            for f in folds:
                portion = pairs[pairs.fold == f]
                tile = np.r_[portion.pos_tile, portion.neg_tile]
                blocked = multitask_scores(out, data, tile, cell, f, seeds, names.index(rbp), codes)
                with np.load(folder / f"rnafm_{source}.f{f}.{base_stage}.npz") as old:
                    np.testing.assert_array_equal(old["pair_id"], portion.pair_id)
                    np.testing.assert_array_equal(old["genes"], portion.gene)
                    y, original = old["y"], old["multi"]
                    np.testing.assert_array_equal(y, np.repeat([1, 0], len(portion)))
                genes = portion.gene.to_numpy(dtype=str)
                blocks.append(dict(gene=genes, y=y, multi=blocked, heads=original))
                np.savez_compressed(
                    dest / f"{source}.f{f}.npz",
                    pair_id=portion.pair_id,
                    genes=genes,
                    y=y,
                    blocked=np.stack(blocked),
                    original=original,
                )
                for seed, score, base in zip(seeds, blocked, original):
                    row = metrics(y, score, base, device)
                    for m in ("ap", "auroc"):
                        np.testing.assert_allclose(
                            row["original_" + m],
                            ref.loc[(source, f, seed), "multi_" + m],
                            atol=1e-12,
                            rtol=0,
                        )
                    tasks.append(
                        dict(source=source, assay=assay, fold=f, seed=seed, pairs=len(portion), **row)
                    )
            group = pd.DataFrame([r for r in tasks if r["source"] == source])
            cols = [c for c in group if c.endswith(("_ap", "_auroc"))]
            row = dict(
                source=source,
                assay=assay,
                pairs=sum(len(b["gene"]) for b in blocks),
                genes=len(np.unique(np.concatenate([b["gene"] for b in blocks]))),
            )
            row.update(dict(zip(cols, np.average(group[cols], weights=group.pairs, axis=0))))
            obs, ci = bootstrap(blocks, device)
            for i, m in enumerate(("ap", "auroc")):
                k = "delta_" + m
                np.testing.assert_allclose(obs[i], row[k], atol=1e-12, rtol=0)
                row[k + "_lo"], row[k + "_hi"] = ci[:, i]
            summary.append(row)
    if len(tasks) != 4 * len(folds) * len(seeds):
        raise ValueError("Incomplete external panel")
    pd.DataFrame(tasks).to_csv(out / f"{stage}_external_tasks.tsv", sep="\t", index=False)
    pd.DataFrame(summary).to_csv(out / f"{stage}_external_summary.tsv", sep="\t", index=False)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", required=True, type=Path)
    p.add_argument("--stage", choices=("probe", "train", "compare"), required=True)
    p.add_argument("--panel", choices=("pilot", "confirmation"), default="pilot")
    args = p.parse_args()
    work = args.root / "e1_multiresbind_cross_cell_20261204"
    out = work / "auxiliary_gradient"
    out.mkdir(exist_ok=True)
    names = (work / "rbps.txt").read_text().split()
    targets = sorted(
        {s.rsplit("_", 1)[0] for s in pd.read_csv(work / "target_coverage.tsv", sep="\t").source}
    )
    if len(targets) != 9 or len(names) != 73 or not set(targets) <= set(names):
        raise ValueError("Unexpected target or auxiliary label panel")
    pilot = args.panel == "pilot"
    base_stage = "pilot" if pilot else "full"
    if json.loads((work / f"{base_stage}.json").read_text())["source_models"] != (2 if pilot else 30):
        raise ValueError("Original models and internal scores incomplete")
    if not pilot and json.loads((out / "pilot.json").read_text())["status"] != "passed":
        raise ValueError("Both gradient-intervention pilot models and paired evaluations must pass")
    device, hw = require_cuda()
    codes = torch.cat([torch.eye(4, device=device), torch.full((1, 4), 0.25, device=device)])
    if args.stage == "probe":
        gradient_probe(work, out, names, targets, device, codes)
        return
    if json.loads((out / "gradient_probe.json").read_text())["targets"] != targets:
        raise ValueError("Gradient verification did not cover the current target panel")
    folds = [0] if pilot else range(1, 5)
    seeds = [0] if pilot else range(3)
    if args.stage == "train":
        for f in folds:
            for seed in seeds:
                for cell in ("HepG2", "K562"):
                    fit(work, out, cell, f, seed, "rna", device, hw, backbone_targets=targets)
        return
    ext = args.root / "e5/external_multiresbind_20261204"
    if json.loads((ext / f"{base_stage}.json").read_text())["status"] != "passed":
        raise ValueError("Original external results incomplete")
    for f in folds:
        for seed in seeds:
            for cell in ("HepG2", "K562"):
                d = out / "models" / f"{cell}.f{f}.s{seed}"
                cfg = json.loads((d / "config.json").read_text())
                info = json.loads((d / "verified.json").read_text())
                if cfg["backbone_targets"] != targets or info["stopped_epoch"] - info["best_epoch"] != 15:
                    raise ValueError(f"Unexpected auxiliary-gradient contract: {d}")
    internal(work, out, args.panel, names, targets, folds, seeds, device, codes)
    external(args.root, out, args.panel, names, folds, seeds, device, codes)
    receipt = dict(
        status="passed",
        source_models=2 * len(folds) * len(seeds),
        internal_panels=18 * len(folds) * len(seeds),
        external_panels=4 * len(folds) * len(seeds),
        gene_bootstraps=1000,
        cuda=hw,
    )
    (out / f"{args.panel}.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(receipt, flush=True)


if __name__ == "__main__":
    main()
