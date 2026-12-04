import argparse
import json
import os
from pathlib import Path

os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
os.environ.setdefault("PYTHONHASHSEED", "0")

import numpy as np
import pandas as pd
import torch

from e1_frozen_baselines import require_cuda
from e1_multiresbind import ResidualBind, fit, independent_forward
from e1_multiresbind_evaluate import METRICS, checked_metrics, representative_rows
from e1_multiresbind_specificity import predict
from e1_pysster_verify import interval
from ro60_gene_uncertainty import ranked, weighted_metrics


ASSAYS = ("SSB", "TROVE2")


def read_model(file, device):
    model = ResidualBind(73).to(device)
    model.load_state_dict(torch.load(file, map_location=device, weights_only=True))
    return model.eval()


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


def bootstrap(records, device):
    gene_names = np.unique(np.concatenate([r["gene"] for r in records]))
    folds = []
    for rec in records:
        gene = np.searchsorted(gene_names, rec["gene"])
        g = torch.as_tensor(np.tile(gene, 2), device=device)
        y = torch.as_tensor(rec["y"], device=device, dtype=torch.float64)
        rankings = [(ranked(m, y, device), ranked(h, y, device)) for m, h in zip(rec["multi"], rec["heads"])]
        folds.append((g, rankings))
    gen = np.random.default_rng(20261204)
    n = len(gene_names)

    def effect(weights):
        out = torch.zeros((len(weights), 2), device=device, dtype=torch.float64)
        total = torch.zeros(len(weights), device=device, dtype=torch.float64)
        for g, rankings in folds:
            w = weights[:, g]
            mass = w.sum(1) / 2
            d = sum(weighted_metrics(w, a) - weighted_metrics(w, b) for a, b in rankings) / len(rankings)
            out += d * mass[:, None]
            total += mass
        return (out / total[:, None]).cpu().numpy()

    original = effect(torch.ones((1, n), device=device, dtype=torch.float64))[0]
    effects = []
    for size in [16] * 62 + [8]:
        draws = gen.multinomial(n, np.full(n, 1 / n), size=size)
        effects.append(effect(torch.as_tensor(draws, device=device, dtype=torch.float64)))
    return original, np.quantile(np.concatenate(effects), [0.025, 0.975], axis=0)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--cell", choices=["HepG2", "K562"], default="HepG2")
    parser.add_argument("--fold", type=int, default=2)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--capture-epoch", type=int, default=18)
    parser.add_argument("--evaluate-only", action="store_true")
    args = parser.parse_args()

    device, hardware = require_cuda()
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False

    work = args.root / "e1_multiresbind_cross_cell_20261204"
    blocked = work / "auxiliary_gradient"
    tag = f"{args.cell}.f{args.fold}.s{args.seed}"
    out = blocked / "deterministic_pair" / tag
    if out.exists() and not args.evaluate_only:
        raise FileExistsError(f"Refusing to overwrite {out}")
    targets = json.loads((blocked / "gradient_probe.json").read_text())["targets"]
    names = (work / "rbps.txt").read_text().split()
    starts = pd.read_csv(work / "tiles.tsv.gz", sep="\t", usecols=["tile_start"]).tile_start.to_numpy()
    codes = torch.cat([torch.eye(4, device=device), torch.full((1, 4), 0.25, device=device)])
    data = torch.as_tensor(np.load(work / "inputs.npy"), device=device)

    if not args.evaluate_only:
        fit(work, out / "shared", args.cell, args.fold, args.seed, "rna", device, hardware, capture_epoch=args.capture_epoch)
        fit(
            work,
            out / "blocked",
            args.cell,
            args.fold,
            args.seed,
            "rna",
            device,
            hardware,
            backbone_targets=targets,
            capture_epoch=args.capture_epoch,
        )

    rel = Path("models") / tag
    models = {
        "shared_epoch": read_model(out / "shared" / rel / f"epoch_{args.capture_epoch}.pt", device),
        "blocked_epoch": read_model(out / "blocked" / rel / f"epoch_{args.capture_epoch}.pt", device),
        "shared_best": read_model(out / "shared" / rel / "best.pt", device),
        "blocked_best": read_model(out / "blocked" / rel / "best.pt", device),
    }
    rows = []
    for rbp in targets:
        source = f"{rbp}_{args.cell}"
        with np.load(work / rel / f"{source}.target.npz") as target:
            ids, tile, y = target["ids"], target["tile"], target["labels"]
        pred = score_pair(models, data, tile, names.index(rbp), codes)
        unique = representative_rows(ids, tile, y, starts)
        for unit, select in (("windows", slice(None)), ("tiles", unique)):
            absolute = {key: checked_metrics(y[select], value[select], device) for key, value in pred.items()}
            for contrast, a, b in (
                ("equal_epoch", "shared_epoch", "blocked_epoch"),
                ("selected_epoch", "shared_best", "blocked_best"),
                ("shared_training", "shared_best", "shared_epoch"),
                ("blocked_training", "blocked_best", "blocked_epoch"),
            ):
                diff = {metric: absolute[a][i] - absolute[b][i] for i, metric in enumerate(METRICS)}
                rows.append(dict(rbp=rbp, source=source, unit=unit, contrast=contrast, n=int(len(y[select])), **diff))
    tasks = pd.DataFrame(rows)
    tasks.to_csv(out / "internal_tasks.tsv", sep="\t", index=False)
    per = tasks.groupby(["rbp", "unit", "contrast"], as_index=False)[list(METRICS)].mean()
    per.to_csv(out / "per_rbp.tsv", sep="\t", index=False)
    summary = []
    for (unit, contrast), group in per.groupby(["unit", "contrast"]):
        row = dict(unit=unit, contrast=contrast, proteins=len(group))
        for metric in METRICS:
            row[metric] = group[metric].mean()
            row[metric + "_lo"], row[metric + "_hi"] = interval(group[metric].to_numpy())
            row[metric + "_positive"] = int((group[metric] > 0).sum())
        summary.append(row)
    pd.DataFrame(summary).to_csv(out / "internal_summary.tsv", sep="\t", index=False)

    external = []
    for rbp in ASSAYS:
        folder = args.root / "e5/external_multiresbind_20261204" / rbp
        pairs = pd.read_csv(folder / "pairs.tsv.gz", sep="\t").query("retained and fold == @args.fold")
        values = torch.as_tensor(np.load(folder / "inputs.npy"), device=device)
        tile = np.r_[pairs.pos_tile, pairs.neg_tile]
        pred = score_pair(models, values, tile, names.index(rbp), codes)
        y = np.repeat([1, 0], len(pairs))
        genes = pairs.gene.to_numpy(dtype=str)
        for contrast, a, b in (
            ("equal_epoch", "shared_epoch", "blocked_epoch"),
            ("selected_epoch", "shared_best", "blocked_best"),
            ("shared_training", "shared_best", "shared_epoch"),
            ("blocked_training", "blocked_best", "blocked_epoch"),
        ):
            obs, ci = bootstrap([dict(gene=genes, y=y, multi=[pred[a]], heads=[pred[b]])], device)
            external.append(dict(rbp=rbp, contrast=contrast, pairs=len(pairs), genes=len(np.unique(genes)), ap=obs[0], ap_lo=ci[0, 0], ap_hi=ci[1, 0], auroc=obs[1], auroc_lo=ci[0, 1], auroc_hi=ci[1, 1]))
    pd.DataFrame(external).to_csv(out / "external_summary.tsv", sep="\t", index=False)

    receipt = {
        "status": "passed",
        "cell": args.cell,
        "fold": args.fold,
        "seed": args.seed,
        "capture_epoch": args.capture_epoch,
        "shared_best_epoch": json.loads((out / "shared" / rel / "verified.json").read_text())["best_epoch"],
        "blocked_best_epoch": json.loads((out / "blocked" / rel / "verified.json").read_text())["best_epoch"],
        "internal_rows": len(tasks),
        "external_rows": len(external),
        "cuda": hardware,
        "deterministic_algorithms": True,
        "tf32": False,
    }
    (out / "evaluation.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2), flush=True)


if __name__ == "__main__":
    main()
