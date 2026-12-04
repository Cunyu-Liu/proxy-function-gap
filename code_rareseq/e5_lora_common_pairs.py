"""Compare the two training sources on exactly the same independent RNA site pairs."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import torch

from e1_frozen_baselines import require_cuda
from e1_multiresbind_evaluate import checked_metrics
from ro60_gene_uncertainty import ranked, weighted_metrics


def compare(work, rbp, device):
    records = {}
    for cell in ("HepG2", "K562"):
        with np.load(work / f"{rbp}_{cell}.npz") as saved:
            records[cell] = {k: saved[k] for k in ("pair_id", "gene", "retained", "lora", "frozen", "y")}
    a, b = records.values()
    for col in ("pair_id", "gene"):
        np.testing.assert_array_equal(a[col], b[col])
    keep = a["retained"] & b["retained"]
    genes, inv = np.unique(a["gene"][keep], return_inverse=True)
    codes = torch.as_tensor(np.tile(inv, 2), device=device)
    y = np.repeat([1, 0], keep.sum())
    labels = torch.as_tensor(y, dtype=torch.float64, device=device)
    ranks, checks = [], []
    for record in records.values():
        mask = np.tile(keep[record["retained"]], 2)
        np.testing.assert_array_equal(record["y"][mask], y)
        lora, frozen = (record[k][mask] for k in ("lora", "frozen"))
        ranks.append((ranked(lora, labels, device), ranked(frozen, labels, device)))
        checks.append(checked_metrics(y, lora, device)[0] - checked_metrics(y, frozen, device)[0])

    def effects(weights):
        w = weights[:, codes]
        h, k = [weighted_metrics(w, u)[:, 0] - weighted_metrics(w, v)[:, 0] for u, v in ranks]
        return torch.stack((h, k, k - h), dim=1).cpu().numpy()

    n = len(genes)
    observed = effects(torch.ones((1, n), device=device, dtype=torch.float64))[0]
    np.testing.assert_allclose(observed[:2], checks, atol=1e-12, rtol=0)
    rng = np.random.default_rng(20261204)
    boot = []
    for start in range(0, 1000, 16):
        mult = rng.multinomial(n, np.full(n, 1 / n), size=min(16, 1000 - start))
        boot.append(effects(torch.as_tensor(mult, device=device, dtype=torch.float64)))
    lo, hi = np.quantile(np.concatenate(boot), [0.025, 0.975], axis=0)
    return [
        dict(rbp=rbp, pairs=int(keep.sum()), genes=n, contrast=key, ap=val, lo=l, hi=h)
        for key, val, l, h in zip(("HepG2", "K562", "K562_minus_HepG2"), observed, lo, hi)
    ]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    work = parser.parse_args().work
    if not (work / "external.json").exists():
        raise ValueError("Primary external comparison is incomplete")
    device, _ = require_cuda()
    table = pd.DataFrame([v for rbp in ("SSB", "TROVE2") for v in compare(work, rbp, device)])
    table.to_csv(work / "common_pairs.tsv", sep="\t", index=False)
    print(table.to_string(index=False), flush=True)
