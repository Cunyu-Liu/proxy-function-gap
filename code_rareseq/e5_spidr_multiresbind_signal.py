import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
import torch
from sklearn.metrics import roc_auc_score

from e1_frozen_baselines import require_cuda
from e1_multiresbind import ResidualBind, independent_forward
from e1_multiresbind_specificity import predict


FILES = {
    "DDX52": "GSM9040776_OLD_TORIN_CONTROL_DDX52.bw",
    "LARP7": "GSM9040776_OLD_TORIN_CONTROL_LARP7.bw",
    "SSB": "GSM9040776_OLD_TORIN_CONTROL_SSB.bw",
    "IgG": "GSM9040776_OLD_TORIN_CONTROL_IGG.bw",
    "EMPTY": "GSM9040776_OLD_TORIN_CONTROL_EMPTY.bw",
}


def chromosome_signal(path, tiles):
    bw = pyBigWig.open(str(path))
    result = np.zeros(len(tiles), dtype=np.float32)
    for chrom, group in tiles.groupby("chrom", sort=False):
        if chrom not in bw.chroms():
            continue
        starts = group.tile_start.to_numpy(dtype=np.int64)
        left = int(starts.min())
        right = int(starts.max() + 50)
        values = np.asarray(bw.values(chrom, left, right), dtype=np.float32)
        cumulative = np.r_[0.0, np.cumsum(values, dtype=np.float64)]
        sums = cumulative[starts + 50 - left] - cumulative[starts - left]
        result[group.index.to_numpy()] = sums / 50.0
    bw.close()
    return result


def model_scores(work, data, tiles, names, rbp, device):
    codes = torch.cat([torch.eye(4, device=device), torch.full((1, 4), 0.25, device=device)])
    column = names.index(rbp)
    output = {}
    for cell in ("HepG2", "K562"):
        scores = np.zeros(len(tiles), dtype=np.float32)
        counts = np.zeros(len(tiles), dtype=np.int8)
        for fold in range(5):
            take = np.flatnonzero(tiles.fold.to_numpy() == fold)
            if not len(take):
                continue
            seed_scores = []
            for seed in range(3):
                path = work / "models" / f"{cell}.f{fold}.s{seed}" / "best.pt"
                model = ResidualBind(73).to(device)
                model.load_state_dict(torch.load(path, map_location=device, weights_only=True))
                model.eval()
                idx = torch.as_tensor(take, device=device)
                with torch.no_grad():
                    pred = predict(model, data, idx, codes)[:, column].cpu().numpy()
                probe = np.linspace(0, len(take) - 1, 8, dtype=int)
                other = independent_forward(model, data[idx[probe]].cpu().numpy())[:, column]
                np.testing.assert_allclose(
                    1 / (1 + np.exp(-other)),
                    1 / (1 + np.exp(-pred[probe].astype(np.float64))),
                    atol=3e-4,
                    rtol=0,
                )
                seed_scores.append(pred)
            scores[take] = np.mean(seed_scores, axis=0)
            counts[take] = 3
        if not np.all(counts == 3):
            raise ValueError(f"Incomplete fold coverage for {rbp} {cell}")
        output[cell] = scores
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--spidr-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--evaluate-only", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    device, hardware = require_cuda()
    work = args.root / "e1_multiresbind_cross_cell_20261204"
    tiles = pd.read_csv(work / "tiles.tsv.gz", sep="\t")
    names = (work / "rbps.txt").read_text().split()
    data = torch.as_tensor(np.load(work / "inputs.npy"), device=device)
    signals = None if args.evaluate_only else {name: chromosome_signal(args.spidr_dir / file, tiles) for name, file in FILES.items()}
    rows = []
    for rbp in ("DDX52", "LARP7", "SSB"):
        if args.evaluate_only:
            with np.load(args.out / f"{rbp}.npz") as saved:
                target = saved["target"]
                igg = saved["igg"]
                empty = saved["empty"]
                enrichment = saved["enrichment"]
                scores = {cell: saved[cell] for cell in ("HepG2", "K562")}
        else:
            target = signals[rbp]
            igg = signals["IgG"]
            empty = signals["EMPTY"]
            enrichment = np.log1p(target) - np.log1p(igg)
            scores = model_scores(work, data, tiles, names, rbp, device)
            np.savez_compressed(
                args.out / f"{rbp}.npz",
                tile_index=np.arange(len(tiles), dtype=np.int32),
                fold=tiles.fold.to_numpy(dtype=np.int8),
                target=target,
                igg=igg,
                empty=empty,
                enrichment=enrichment,
                **scores,
            )
        covered = (target + igg + empty) > 0
        positive = covered & (enrichment > 0)
        high = np.zeros(len(tiles), dtype=bool)
        if positive.any():
            high[positive] = enrichment[positive] >= np.quantile(enrichment[positive], 0.9)
        for cell, score in scores.items():
            for fold in list(range(5)) + ["all"]:
                base = np.ones(len(tiles), dtype=bool) if fold == "all" else tiles.fold.to_numpy() == fold
                for scope, take in (("all", base), ("covered", base & covered)):
                    if take.sum() < 100 or len(np.unique(high[take])) < 2:
                        continue
                    rows.append(
                        dict(
                            rbp=rbp,
                            cell=cell,
                            fold=fold,
                            scope=scope,
                            tiles=int(take.sum()),
                            covered_tiles=int((take & covered).sum()),
                            high_tiles=int(high[take].sum()),
                            pearson_target=float(np.corrcoef(score[take], target[take])[0, 1]),
                            spearman_target=float(pd.Series(score[take]).corr(pd.Series(target[take]), method="spearman")),
                            pearson_enrichment=float(np.corrcoef(score[take], enrichment[take])[0, 1]),
                            spearman_enrichment=float(pd.Series(score[take]).corr(pd.Series(enrichment[take]), method="spearman")),
                            auroc_top_decile=float(roc_auc_score(high[take], score[take])),
                        )
                    )
        print("EVALUATED", rbp, len(tiles), flush=True)
    pd.DataFrame(rows).to_csv(args.out / "summary.tsv", sep="\t", index=False)
    (args.out / "evaluation.json").write_text(
        json.dumps(dict(status="passed", tiles=len(tiles), proteins=3, cells=2, cuda=hardware), indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
