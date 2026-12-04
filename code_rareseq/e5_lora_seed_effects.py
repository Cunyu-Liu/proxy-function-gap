"""Gene-paired source effects for alternate frozen heads and held-out adapter seeds."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch

from e1_finetune import atomic_json
from e1_frozen_baselines import require_cuda
from e1_multiresbind_evaluate import checked_metrics
from e5_multiresbind_external_data import ASSAYS
from ro60_gene_uncertainty import ranked, weighted_metrics

CELLS = ("HepG2", "K562")


def common_scores(root, rbp, phase):
    first = root / "e5/lora_matched_external_f0s0"
    new = root / "e5/lora_matched_external_seed_confirmation"
    seeds = (0, 1, 2) if phase == "frozen_reference" else (1, 2)
    records = {}
    for cell in CELLS:
        with np.load(first / f"{rbp}_{cell}.npz") as orig:
            records[cell] = {
                k: orig[k] for k in ("pair_id", "gene", "retained", "lora", "frozen", "retained_row_id", "y")
            }
    h, k = (records[c] for c in CELLS)
    for field in ("gene", "pair_id"):
        np.testing.assert_array_equal(h[field], k[field])
    common = h["retained"] & k["retained"]
    genes = h["gene"][common]
    y = np.repeat([1, 0], len(genes))
    scores = {}
    for cell, ref in records.items():
        name = rbp + "_" + cell
        within = np.tile(common[ref["retained"]], 2)
        np.testing.assert_array_equal(ref["y"][within], y)
        atlas = root / "e5" / ASSAYS[rbp][0]
        with np.load(atlas / "scores_rnafm" / f"{name}.f0.npz") as frozen:
            np.testing.assert_array_equal(frozen["ids"][np.tile(ref["retained"], 2)], ref["retained_row_id"])
            np.testing.assert_array_equal(frozen["head"][0, np.tile(ref["retained"], 2)], ref["frozen"])
            for seed in seeds:
                scores[cell, seed, "frozen"] = frozen["head"][seed, np.tile(common, 2)]
                if phase == "frozen_reference":
                    scores[cell, 0, "lora"] = ref["lora"][within]
                else:
                    with np.load(new / f"s{seed}" / f"{name}.npz") as updated:
                        np.testing.assert_array_equal(updated["retained_row_id"], ref["retained_row_id"])
                        np.testing.assert_array_equal(updated["frozen"][within], scores[cell, seed, "frozen"])
                        np.testing.assert_array_equal(updated["y"][within], y)
                        scores[cell, seed, "lora"] = updated["lora"][within]
    return scores, seeds, genes, y


def summarize(root, rbp, phase, device):
    scores, seeds, genes, y = common_scores(root, rbp, phase)
    labels = torch.as_tensor(y, device=device, dtype=torch.float64)
    ranks = {k: ranked(v, labels, device) for k, v in scores.items()}
    names, codes = np.unique(genes, return_inverse=True)
    index = torch.as_tensor(np.tile(codes, 2), device=device)

    def estimates(weights):
        w = weights[:, index]
        ap = {k: weighted_metrics(w, r)[:, 0] for k, r in ranks.items()}
        values = {}
        for seed in seeds:
            adapted = 0 if phase == "frozen_reference" else seed
            for cell in CELLS:
                values[str(seed), cell] = ap[cell, adapted, "lora"] - ap[cell, seed, "frozen"]
            values[str(seed), "K562_minus_HepG2"] = values[str(seed), "K562"] - values[str(seed), "HepG2"]
            values[str(seed), "frozen_source_difference"] = (
                ap["K562", seed, "frozen"] - ap["HepG2", seed, "frozen"]
            )
            values[str(seed), "adapter_source_difference"] = (
                ap["K562", adapted, "lora"] - ap["HepG2", adapted, "lora"]
            )
        for key in (
            "HepG2",
            "K562",
            "K562_minus_HepG2",
            "frozen_source_difference",
            "adapter_source_difference",
        ):
            values["mean", key] = sum(values[str(s), key] for s in seeds) / len(seeds)
        return {k: v.cpu().numpy() for k, v in values.items()}

    n = len(names)
    observed = estimates(torch.ones((1, n), device=device, dtype=torch.float64))
    direct = {k: checked_metrics(y, p, device)[0] for k, p in scores.items()}
    for seed in seeds:
        a = 0 if phase == "frozen_reference" else seed
        for cell in CELLS:
            np.testing.assert_allclose(
                observed[str(seed), cell][0],
                direct[cell, a, "lora"] - direct[cell, seed, "frozen"],
                atol=1e-12,
                rtol=0,
            )
    if phase == "frozen_reference":
        old = (
            pd.read_csv(root / "e5/lora_matched_external_f0s0/common_pairs.tsv", sep="\t")
            .query("rbp==@rbp")
            .set_index("contrast")
        )
        for key in old.index:
            np.testing.assert_allclose(observed["0", key][0], old.loc[key, "ap"], atol=1e-12, rtol=0)
    rng = np.random.default_rng(20261204)
    boot = {k: [] for k in observed}
    for start in range(0, 1000, 8):
        draws = rng.multinomial(n, np.full(n, 1 / n), size=min(8, 1000 - start))
        for k, v in estimates(torch.as_tensor(draws, device=device, dtype=torch.float64)).items():
            boot[k].append(v)
    rows = []
    for (seed, key), point in observed.items():
        lo, hi = np.quantile(np.concatenate(boot[seed, key]), [0.025, 0.975])
        rows.append(
            dict(
                rbp=rbp,
                reference_seed=seed,
                contrast=key,
                genes=n,
                pairs=len(genes),
                ap=point[0],
                lo=lo,
                hi=hi,
            )
        )
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", required=True, type=Path)
    p.add_argument("--phase", required=True, choices=["frozen_reference", "seed_confirmation"])
    a = p.parse_args()
    work = a.root / "e5/lora_matched_external_seed_confirmation"
    work.mkdir(exist_ok=True)
    if a.phase == "seed_confirmation" and json.loads((work / "sources.json").read_text())["fits"] != 8:
        raise ValueError("All prespecified independent source fits are required")
    device, hw = require_cuda()
    t = pd.DataFrame([row for rbp in ASSAYS for row in summarize(a.root, rbp, a.phase, device)])
    t.to_csv(work / (a.phase + ".tsv"), sep="\t", index=False)
    atomic_json(
        str(work / (a.phase + ".json")),
        dict(
            status="passed",
            phase=a.phase,
            adapter_seeds=[0] if a.phase == "frozen_reference" else [1, 2],
            gene_draws=1000,
            cuda=hw,
        ),
    )
    print(t[t.reference_seed == "mean"].to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
