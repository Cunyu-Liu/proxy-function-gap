"""Paired test-gene bootstrap for the independently validated GM12878 Ro60 rankings."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch

from e1_frozen_baselines import require_cuda


def ranked(score, labels, device):
    values, order = torch.sort(torch.as_tensor(score, device=device), descending=True)
    _, counts = torch.unique_consecutive(values, return_counts=True)
    return order, counts.cumsum(0) - 1, labels[order]


def weighted_metrics(w, ranking):
    order, last, y = ranking
    sorted_w = w[:, order]
    tp = (sorted_w * y).cumsum(1)[:, last]
    total = sorted_w.cumsum(1)[:, last]
    fp = total - tp
    recall = tp / tp[:, -1:]
    fpr = fp / fp[:, -1:]
    zero = torch.zeros_like(recall[:, :1])
    ap = (torch.diff(recall, dim=1, prepend=zero) * tp / total.clamp_min(1)).sum(1)
    auc = torch.trapezoid(torch.cat([zero, recall], dim=1), torch.cat([zero, fpr], dim=1), dim=1)
    return torch.stack([ap, auc], dim=1)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    args = p.parse_args()
    wdir = args.work
    if json.loads((wdir / "verification.json").read_text())["status"] != "passed":
        raise ValueError("External test predictions must be verified")
    pos, neg = [
        pd.read_csv(wdir / f"TROVE2_GM12878_iCLIP.{s}.tsv", sep="\t") for s in ("windows", "negatives")
    ]
    np.testing.assert_array_equal(pos[["gene", "pair_id"]], neg[["gene", "pair_id"]])
    device, cuda = require_cuda()
    _, codes = np.unique(pd.concat([pos, neg]).gene, return_inverse=True)
    n = int(codes.max() + 1)
    genes = torch.as_tensor(codes, device=device)
    y = torch.as_tensor(np.repeat([1.0, 0.0], len(pos)), dtype=torch.float64, device=device)
    summary = (
        pd.read_csv(wdir / "source_summary.tsv", sep="\t")
        .query("subset=='all'")
        .set_index(["encoder", "source"])
    )
    rows = []
    for (encoder, source), ref in summary.iterrows():
        rankings = []
        for fold in range(5):
            with np.load(wdir / f"scores_{encoder}" / f"{source}.f{fold}.npz") as saved:
                rankings.append(
                    ([ranked(v, y, device) for v in saved["head"]], ranked(saved["knn"], y, device))
                )

        def effect(weights):
            diff = torch.zeros((len(weights), 2), dtype=torch.float64, device=device)
            for heads, nn in rankings:
                base = weighted_metrics(weights, nn)
                for h in heads:
                    diff += weighted_metrics(weights, h) - base
            return diff / 15

        observed = effect(torch.ones((1, len(y)), dtype=torch.float64, device=device))[0].cpu().numpy()
        np.testing.assert_allclose(
            observed, [ref.gain_ap, ref.head_auroc - ref.knn_auroc], atol=1e-12, rtol=0
        )
        rng = np.random.default_rng(20261204)
        samples = []
        for start in range(0, 10000, 64):
            size = min(64, 10000 - start)
            g = rng.integers(n, size=(size, n))
            counts = np.zeros((size, n), dtype=np.int64)
            np.add.at(counts, (np.arange(size)[:, None], g), 1)
            w = torch.as_tensor(counts, device=device, dtype=torch.float64)[:, genes]
            samples.append(effect(w).cpu().numpy())
        lo, hi = np.quantile(np.concatenate(samples), [0.025, 0.975], axis=0)
        rows.append(
            dict(
                encoder=encoder,
                source=source,
                genes=n,
                pairs=len(pos),
                draws=10000,
                delta_ap=observed[0],
                ap_lo=lo[0],
                ap_hi=hi[0],
                delta_auroc=observed[1],
                auroc_lo=lo[1],
                auroc_hi=hi[1],
            )
        )
    pd.DataFrame(rows).to_csv(wdir / "gene_bootstrap.tsv", sep="\t", index=False)
    print(cuda, pd.DataFrame(rows).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
