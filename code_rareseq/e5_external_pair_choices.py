"""Evaluate whether each fitted model ranks an external positive above its own matched control."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch

from e1_frozen_baselines import require_cuda
from e5_multiresbind_external_data import ASSAYS


def paired_choices(raw, n, device):
    scores = torch.as_tensor(raw, device=device)
    if scores.shape != (3, 2 * n) or not torch.isfinite(scores).all():
        raise ValueError("Expected three finite predictions for each pair member")
    pos, neg = scores.split(n, dim=1)
    return (pos > neg).double() + 0.5 * (pos == neg).double()


def gene_interval(genes, scores, device):
    names, inv, counts = np.unique(genes, return_inverse=True, return_counts=True)
    sums = torch.zeros((len(names), scores.shape[1]), device=device, dtype=torch.float64)
    sums.index_add_(0, torch.as_tensor(inv, device=device), scores)
    mass = torch.as_tensor(counts, dtype=torch.float64, device=device)
    rng = np.random.default_rng(20261204)
    boot = []
    for start in range(0, 1000, 16):
        mult = rng.multinomial(len(names), np.full(len(names), 1 / len(names)), size=min(16, 1000 - start))
        w = torch.as_tensor(mult, dtype=torch.float64, device=device)
        boot.append(((w @ sums) / (w @ mass)[:, None]).cpu().numpy())
    return names, counts, sums.cpu().numpy(), np.quantile(np.concatenate(boot), [0.025, 0.975], axis=0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    args = parser.parse_args()
    atlas = args.root / "e5/external_multiresbind_20261204"
    if json.loads((atlas / "full.json").read_text())["status"] != "passed":
        raise ValueError("External pairs and predicted scores must already be verified")
    out = atlas / "pair_choices"
    out.mkdir(exist_ok=True)
    device, hw = require_cuda()
    tasks, summary, by_gene, strict = [], [], [], []
    conflicts = pd.read_csv(
        args.root / "e5/ro60_iclip_2015/unknown_strand_sensitivity/excluded_controls.tsv", sep="\t"
    ).pair_id
    for rbp, (_, assay) in ASSAYS.items():
        folder = atlas / rbp
        pairs = pd.read_csv(folder / "pairs.tsv.gz", sep="\t").query("retained")
        for cell in ("HepG2", "K562"):
            for encoder in ("rnafm", "rinalmo"):
                base = dict(rbp=rbp, assay=assay, source=f"{rbp}_{cell}", encoder=encoder)
                genes, pair_ids, estimates = [], [], []
                for fold in range(5):
                    subset = pairs[pairs.fold == fold]
                    n = len(subset)
                    with np.load(folder / f"{encoder}_{rbp}_{cell}.f{fold}.full.npz") as saved:
                        np.testing.assert_array_equal(saved["pair_id"], subset.pair_id)
                        np.testing.assert_array_equal(saved["genes"], subset.gene)
                        np.testing.assert_array_equal(saved["y"], np.repeat([1, 0], n))
                        multi, head = [paired_choices(saved[k], n, device) for k in ("multi", "head")]
                    values = torch.stack(
                        [
                            multi,
                            head,
                            head - multi,
                            (head > multi).double(),
                            (multi > head).double(),
                            (multi == 0.5).double(),
                            (head == 0.5).double(),
                        ],
                        dim=2,
                    )
                    fields = [
                        "multi",
                        "head",
                        "head_minus_multi",
                        "head_better",
                        "multi_better",
                        "multi_tie",
                        "head_tie",
                    ]
                    for seed, means in enumerate(values.mean(1).cpu().numpy()):
                        tasks.append(
                            dict(**base, fold=fold, seed=seed, pairs=n, **dict(zip(fields, means)))
                        )
                    genes.extend(subset.gene)
                    pair_ids.extend(subset.pair_id)
                    estimates.append(values.mean(0))
                all_scores = torch.cat(estimates)
                means = all_scores.mean(0).cpu().numpy()
                names, counts, sums, ci = gene_interval(np.array(genes), all_scores, device)
                np.testing.assert_allclose(sums.sum(0) / counts.sum(), means, atol=1e-12, rtol=0)
                row = dict(**base, pairs=len(genes), genes=len(names), **dict(zip(fields, means)))
                for j, name in enumerate(fields[:3]):
                    row[name + "_lo"], row[name + "_hi"] = ci[:, j]
                summary.append(row)
                if rbp == "TROVE2":
                    keep = ~np.isin(pair_ids, conflicts)
                    clean = all_scores[torch.as_tensor(keep, device=device)]
                    clean_names, _, _, cci = gene_interval(np.array(genes)[keep], clean, device)
                    strict.append(
                        dict(
                            **base,
                            pairs=int(keep.sum()),
                            genes=len(clean_names),
                            head_minus_multi=float(clean[:, 2].mean()),
                            lo=cci[0, 2],
                            hi=cci[1, 2],
                        )
                    )
                by_gene.append(
                    pd.DataFrame(
                        {
                            **base,
                            "gene": names,
                            "pairs": counts,
                            **dict(zip(fields, (sums / counts[:, None]).T)),
                        }
                    )
                )
    pd.DataFrame(tasks).to_csv(out / "tasks.tsv", sep="\t", index=False)
    pd.DataFrame(summary).to_csv(out / "summary.tsv", sep="\t", index=False)
    pd.DataFrame(strict).to_csv(out / "strict_trove2.tsv", sep="\t", index=False)
    pd.concat(by_gene, ignore_index=True).to_csv(out / "genes.tsv.gz", sep="\t", index=False)
    (out / "verified.json").write_text(
        json.dumps(
            dict(status="passed", tasks=len(tasks), comparisons=len(summary), gene_draws=1000, cuda=hw),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
