import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--draws", type=int, default=1000)
    parser.add_argument("--encoder", choices=("rnafm", "rinalmo"), default="rnafm")
    parser.add_argument("--output-name", default="region_bootstrap.tsv")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    work = args.root / "e1_multiresbind_cross_cell_20261204"
    tiles = pd.read_csv(work / "tiles.tsv.gz", sep="\t")
    valid = tiles.valid.to_numpy(dtype=bool)
    region = tiles.region_id.to_numpy(dtype=str)
    rows = []
    rng = np.random.default_rng(20261205)
    for rbp in ("DDX52", "LARP7", "SSB"):
        with np.load(args.out / f"{rbp}.npz") as base:
            target, igg, empty, enrichment = base["target"], base["igg"], base["empty"], base["enrichment"]
            multi = {cell: base[cell] for cell in ("HepG2", "K562")}
        with np.load(args.out / f"{rbp}_{args.encoder}_heads.npz") as heads:
            encoder_scores = {cell: heads[f"{args.encoder}_{cell}_neg1c"] for cell in ("HepG2", "K562")}
        covered = valid & ((target + igg + empty) > 0)
        positive = covered & (enrichment > 0)
        high = np.zeros(len(tiles), dtype=bool)
        high[positive] = enrichment[positive] >= np.quantile(enrichment[positive], 0.9)
        take = np.flatnonzero(covered)
        regions, inverse = np.unique(region[take], return_inverse=True)
        y = high[take].astype(int)
        for cell in ("HepG2", "K562"):
            a = encoder_scores[cell][take]
            b = multi[cell][take]
            observed = roc_auc_score(y, a) - roc_auc_score(y, b)
            differences = []
            for _ in range(args.draws):
                counts = rng.multinomial(len(regions), np.full(len(regions), 1 / len(regions)))
                weights = counts[inverse]
                differences.append(roc_auc_score(y, a, sample_weight=weights) - roc_auc_score(y, b, sample_weight=weights))
            lo, hi = np.quantile(differences, [0.025, 0.975])
            rows.append(dict(rbp=rbp, cell=cell, covered_tiles=len(take), regions=len(regions), observed_auroc_difference=observed, lo=lo, hi=hi, draws=args.draws))
            print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(args.out / args.output_name, sep="\t", index=False)
    output_stem = Path(args.output_name).stem
    (args.out / f"{output_stem}.json").write_text(json.dumps(dict(status="passed", draws=args.draws, seed=20261205, encoder=args.encoder), indent=2) + "\n")


if __name__ == "__main__":
    main()
