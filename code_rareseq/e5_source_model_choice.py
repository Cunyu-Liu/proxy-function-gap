"""Estimate the cost of selecting a source model by validation AP50 on the four confirmation folds."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from e1_frozen_baselines import require_cuda
from e1_pysster_verify import interval
from e5_multiresbind_external import bootstrap


def selection_rows(path):
    data = pd.read_csv(path, sep="\t")
    if set(data.winner) - {"multi", "head"} or set(data.fold) != {1, 2, 3, 4}:
        raise ValueError("Unexpected model policy or confirmation folds")
    for metric in ("ap", "ap50", "auroc"):
        expected = np.where(data.winner == "multi", data["multi_" + metric], data["head_" + metric])
        np.testing.assert_allclose(data["selected_" + metric], expected, atol=1e-13, rtol=0)
    return data


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, required=True)
    root = ap.parse_args().root
    folder = root / "e1_multiresbind_cross_cell_20261204" / "blend"
    external = root / "e5" / "external_multiresbind_20261204"
    out = folder / "source_model_choice"
    out.mkdir(exist_ok=True)
    device, _ = require_cuda()
    internal = selection_rows(folder / "confirmation_internal_tasks.tsv")
    source_fit = selection_rows(folder / "confirmation_external_tasks.tsv")
    keys = ["source", "encoder", "fold", "seed"]
    linked = source_fit.merge(internal[keys + ["winner"]], on=keys, validate="one_to_one")
    np.testing.assert_array_equal(linked.winner_x, linked.winner_y)
    if len(internal) != 432 or len(source_fit) != 96:
        raise ValueError("Incomplete four-fold comparison")
    ir, er = [], []
    for policy in ("head", "multi"):
        for enc, g in internal.groupby("encoder"):
            delta = g[policy + "_ap50"] - g.selected_ap50
            proteins = delta.groupby(g.rbp).mean()
            lo, hi = interval(proteins.to_numpy())
            ir.append(
                dict(
                    policy=policy,
                    encoder=enc,
                    proteins=len(proteins),
                    head_choices=int((g.winner == "head").sum()),
                    fits=len(g),
                    delta_ap50=proteins.mean(),
                    lo=lo,
                    hi=hi,
                )
            )
        for (enc, src), g in source_fit.groupby(["encoder", "source"]):
            records = []
            for fold, part in g.groupby("fold"):
                p = external / src.rsplit("_", 1)[0] / f"{enc}_{src}.f{fold}.full.npz"
                with np.load(p) as saved:
                    ordered = part.sort_values("seed")
                    np.testing.assert_array_equal(ordered.seed, [0, 1, 2])
                    np.testing.assert_array_equal(ordered.pairs, len(saved["pair_id"]))
                    selected = [
                        saved[winner][seed] for seed, winner in zip(ordered.seed, ordered.winner)
                    ]
                    records.append(
                        dict(gene=saved["genes"], y=saved["y"], multi=saved[policy], heads=selected)
                    )
            point, ci = bootstrap(records, device)
            expected = [
                np.average(g[policy + "_" + m] - g["selected_" + m], weights=g.pairs)
                for m in ("ap", "auroc")
            ]
            np.testing.assert_allclose(point, expected, atol=1e-12, rtol=0)
            er.append(
                dict(
                    policy=policy,
                    encoder=enc,
                    source=src,
                    fits=len(g),
                    head_choices=int((g.winner == "head").sum()),
                    pairs=sum(len(r["gene"]) for r in records),
                    genes=len(np.unique(np.concatenate([r["gene"] for r in records]))),
                    delta_ap=point[0],
                    ap_lo=ci[0, 0],
                    ap_hi=ci[1, 0],
                    delta_auroc=point[1],
                    auroc_lo=ci[0, 1],
                    auroc_hi=ci[1, 1],
                )
            )
    pd.DataFrame(ir).to_csv(out / "internal.tsv", sep="\t", index=False)
    pd.DataFrame(er).to_csv(out / "external.tsv", sep="\t", index=False)
    print(pd.DataFrame(ir).to_string(index=False), flush=True)
    print(
        pd.DataFrame(er)
        .query("policy=='head'")[["source", "encoder", "head_choices", "delta_ap", "ap_lo", "ap_hi"]]
        .to_string(index=False),
        flush=True,
    )


if __name__ == "__main__":
    main()
