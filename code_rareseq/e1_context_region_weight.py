"""Reweight the accepted head–Pysster-400 comparison by occupied stranded BASIC region."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import average_precision_score

from e1_frozen_baselines import require_cuda
from e1_multiresbind_data import TileMap
from e1_pysster_verify import interval
from ro60_gene_uncertainty import ranked, weighted_metrics


def assign_regions(ids, mapper, fold):
    coordinates = pd.Series(ids).str.split("|", regex=False, expand=True)
    coordinates = coordinates.iloc[:, 1:4].set_axis(["chrom", "center", "strand"], axis=1)
    coordinates["center"] = coordinates.center.astype(int)
    regions = np.full(len(ids), -1, dtype=np.int64)
    for key, g in coordinates.groupby(["chrom", "strand"]):
        starts, ends, indices = mapper.by_strand[key]
        centers = g.center.to_numpy()
        at = starts.searchsorted(centers, side="right") - 1
        hit = (at >= 0) & (centers < ends[at])
        regions[g.index[hit]] = indices[at[hit]]
    assigned = regions >= 0
    mismatch = np.zeros(len(ids), dtype=bool)
    mismatch[assigned] = mapper.regions.fold.to_numpy()[regions[assigned]] != fold
    return regions, assigned & ~mismatch, mismatch


def weights_and_coverage(y, regions):
    counts = np.bincount(y, minlength=2)
    if min(counts) == 0:
        raise ValueError("A target partition lacks one test class")
    row_weights = 0.5 / counts[y]
    weights = np.zeros_like(row_weights)
    coverage = {}
    for c, tag in [(1, "positive"), (0, "negative")]:
        idx = y == c
        _, inverse, freq = np.unique(regions[idx], return_inverse=True, return_counts=True)
        weights[idx] = 0.5 / (len(freq) * freq[inverse])
        np.testing.assert_allclose(np.bincount(inverse, weights[idx]), 0.5 / len(freq))
        coverage[tag + "_rows"] = int(idx.sum())
        coverage[tag + "_regions"] = len(freq)
        coverage[tag + "_largest_region_fraction"] = freq.max() / idx.sum()
    return row_weights, weights, coverage


def metrics(y, pred, weights, device):
    # Scale all weights equally so the CUDA kernel's count-denominator floor cannot affect AP.
    w = np.stack(weights)
    on_gpu = torch.as_tensor(w / w.min(axis=1, keepdims=True), device=device)
    yy = torch.as_tensor(y, device=device, dtype=torch.float64)
    ap = weighted_metrics(on_gpu, ranked(pred, yy, device))[:, 0].cpu().numpy()
    ordinary = [average_precision_score(y, pred, sample_weight=v) for v in weights]
    np.testing.assert_allclose(ap, ordinary, atol=1e-10, rtol=0)
    return ap


RN7SK_START, RN7SK_END = 52995619, 52995951


def aligned_head(heads, strict, key, r, ids, labels):
    original = strict / r.encoder / key
    folder = original if r.original_fit_reused else heads / r.encoder / key
    with np.load(folder / f"s{r.seed}.npz") as model:
        head_scores = model["test"]
    if r.original_fit_reused:
        with np.load(original / "retrieval.npz") as train:
            all_ids = train["test_id"]
            choose = np.isin(all_ids, ids)
            np.testing.assert_array_equal(all_ids[choose], ids)
            np.testing.assert_array_equal(train["test_y"][choose], labels)
        head_scores = head_scores[choose]
    assert len(head_scores) == len(ids)
    return head_scores


def larp7_locus_exclusion(root, out, device):
    heads = root / "e1_tail_context_heads_20261204"
    cnn = root / "e1_tail_pysster_context_20261204"
    strict = root / "e1_tail_cross_cell_strict_20261204"
    ref = pd.read_csv(heads / "full_tasks.tsv", sep="\t").query("length==400 and rbp=='LARP7'")
    rows = []
    for (source, fold, seed), pair in ref.groupby(["source", "fold", "seed"]):
        key = f"{source}.f{fold}"
        with np.load(cnn / key / f"s{seed}/nt400/predictions.npz") as fit:
            ids, y, prob = fit["test_id"], fit["test_y"].astype(int), fit["test_p"]
        parsed = pd.Series(ids).str.split("|", regex=False, expand=True)
        centers = parsed[2].astype(int)
        remove = (
            parsed[1].eq("chr6")
            & parsed[3].eq("+")
            & (centers - 199 < RN7SK_END)
            & (centers + 201 > RN7SK_START)
        ).to_numpy()
        if remove.any():
            clean = y[~remove]
            w = 0.5 / np.bincount(clean)[clean]
            cnn_ap = metrics(clean, prob[~remove], [w], device)[0]
        for r in pair.itertuples():
            delta = r.delta_ap50
            if remove.any():
                score = aligned_head(heads, strict, key, r, ids, y)
                delta = metrics(clean, score[~remove], [w], device)[0] - cnn_ap
            rows.append(
                dict(
                    source=source,
                    fold=fold,
                    seed=seed,
                    encoder=r.encoder,
                    removed_positive=int(y[remove].sum()),
                    removed_background=int((1 - y[remove]).sum()),
                    original_delta=r.delta_ap50,
                    without_locus_delta=delta,
                )
            )
    result = pd.DataFrame(rows)
    result.to_csv(out / "larp7_rn7sk_exclusion.tsv", sep="\t", index=False)
    return result


def larp7_locus_coverage(root, out):
    # NCBI Gene 125050, NC_000006.12:52995620..52995951, plus strand; zero-based below.
    start, end = RN7SK_START, RN7SK_END
    config = root / "e1_tail_cross_cell_strict_20261204/rnafm_full_config.json"
    windows = Path(json.loads(config.read_text())["windows_dir"])
    cnn = root / "e1_tail_pysster_context_20261204"
    rows = []
    for target, source in (("LARP7_K562", "LARP7_HepG2"), ("LARP7_HepG2", "LARP7_K562")):
        data = pd.read_csv(windows / f"{target}.windows.tsv", sep="\t").set_index(
            "window_id", verify_integrity=True
        )

        def record(frame, phase, fold):
            local = frame.query("chrom=='chr6' and strand=='+'")
            center = local.start.to_numpy() + 50
            rows.append(
                dict(
                    target=target,
                    phase=phase,
                    fold=fold,
                    positives=len(frame),
                    centers_in_rn7sk=int(((center >= start) & (center < end)).sum()),
                    inputs400_overlapping_rn7sk=int(((center - 199 < end) & (center + 201 > start)).sum()),
                )
            )

        record(data, "input_positives", None)
        for fold in range(5):
            with np.load(cnn / f"{source}.f{fold}/s0/nt400/predictions.npz") as fit:
                ids = fit["test_id"][fit["test_y"].astype(bool)]
            record(data.loc[ids], "tested_positives", fold)
    result = pd.DataFrame(rows)
    result.to_csv(out / "larp7_rn7sk_coverage.tsv", sep="\t", index=False)
    return result


def main(root, regions_file):
    heads = root / "e1_tail_context_heads_20261204"
    cnn = root / "e1_tail_pysster_context_20261204"
    strict = root / "e1_tail_cross_cell_strict_20261204"
    out = heads / "region_weighting"
    out.mkdir(exist_ok=True)
    if json.loads((heads / "full.json").read_text())["head_fits"] != 540:
        raise ValueError("The five-fold paired reference must be complete")
    ref = pd.read_csv(heads / "full_tasks.tsv", sep="\t").query("length==400")
    mapper = TileMap(regions_file)
    device, hw = require_cuda()
    tasks, coverage, missing = [], [], []
    for (source, fold), panel in ref.groupby(["source", "fold"]):
        key = f"{source}.f{fold}"
        base = cnn / key
        with np.load(base / "s0/nt400/predictions.npz") as original:
            ids, labels = original["test_id"], original["test_y"].astype(int)
        regions, keep, mismatch = assign_regions(ids, mapper, fold)
        for i in np.flatnonzero(~keep):
            missing.append(
                dict(
                    source=source,
                    fold=fold,
                    row=i,
                    id=ids[i],
                    label=labels[i],
                    reason="fold mismatch" if mismatch[i] else "outside region",
                )
            )
        w, wr, cov = weights_and_coverage(labels[keep], regions[keep])
        coverage.append(dict(source=source, fold=fold, original=len(ids), kept=int(keep.sum()), **cov))
        for seed, group in panel.groupby("seed"):
            with np.load(base / f"s{seed}/nt400/predictions.npz") as pred:
                np.testing.assert_array_equal(pred["test_id"], ids)
                np.testing.assert_array_equal(pred["test_y"], labels)
                cnn_scores = pred["test_p"]
            ca = metrics(labels[keep], cnn_scores[keep], [w, wr], device)
            for r in group.itertuples():
                head_scores = aligned_head(heads, strict, key, r, ids, labels)
                ha = metrics(labels[keep], head_scores[keep], [w, wr], device)
                if keep.all():
                    np.testing.assert_allclose([ha[0], ca[0]], [r.head_ap50, r.cnn_ap50], atol=1e-10)
                tasks.append(
                    dict(
                        source=source,
                        rbp=r.rbp,
                        fold=fold,
                        seed=seed,
                        encoder=r.encoder,
                        head_window_ap50=ha[0],
                        cnn_window_ap50=ca[0],
                        window_delta=ha[0] - ca[0],
                        head_region_ap50=ha[1],
                        cnn_region_ap50=ca[1],
                        region_delta=ha[1] - ca[1],
                        change=(ha[1] - ca[1]) - (ha[0] - ca[0]),
                    )
                )
        print("PAIRED", key, len(ids), int(keep.sum()), flush=True)
    larp7_locus_coverage(root, out)
    larp7_locus_exclusion(root, out, device)
    results = pd.DataFrame(tasks)
    if len(results) != 540 or len(coverage) != 90:
        raise ValueError("Incomplete region-weighted panel")
    cov = pd.DataFrame(coverage)
    cov.to_csv(out / "coverage.tsv", sep="\t", index=False)
    pd.DataFrame(missing, columns=["source", "fold", "row", "id", "label", "reason"]).to_csv(
        out / "unassigned.tsv", sep="\t", index=False
    )
    results.to_csv(out / "tasks.tsv", sep="\t", index=False)
    columns = [
        "head_window_ap50",
        "cnn_window_ap50",
        "window_delta",
        "head_region_ap50",
        "cnn_region_ap50",
        "region_delta",
        "change",
    ]
    per = results.groupby(["encoder", "rbp"])[columns].mean().reset_index()
    per.to_csv(out / "per_rbp.tsv", sep="\t", index=False)
    rows = []
    for enc, group in per.groupby("encoder"):
        row = dict(encoder=enc, proteins=len(group), **group[columns].mean().to_dict())
        for metric in ("window_delta", "region_delta", "change"):
            row[metric + "_lo"], row[metric + "_hi"] = interval(group[metric].to_numpy())
        rows.append(row)
    pd.DataFrame(rows).to_csv(out / "summary.tsv", sep="\t", index=False)
    (out / "verified.json").write_text(
        json.dumps(
            dict(
                status="passed",
                fits=len(tasks),
                original_rows=int(cov.original.sum()),
                kept_rows=int(cov.kept.sum()),
                cuda=hw,
            ),
            indent=2,
        )
        + "\n"
    )
    print(per[["encoder", "rbp", "window_delta", "region_delta"]].to_string(index=False), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--regions", type=Path, required=True)
    args = parser.parse_args()
    main(args.root, args.regions)
