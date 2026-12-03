"""Reconstruct sampled neg2 donors and evaluate fixed cross-cell scores by donor origin."""

import argparse
import json
import random
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
import torch

from e1_frozen_baselines import require_cuda
from rareseq_common import extract_seq


def recover(e0, source, fold, archived, stats, fasta):
    rbp, cell = source.rsplit("_", 1)
    splits = e0 / "splits"
    pos = splits / f"per_exp/{source}/pos.fold{fold}.bed"
    # Excluding a donor name and excluding intervals intersecting positives commute.
    # Both bedtools operations preserve the original order of surviving pool rows.
    with tempfile.TemporaryFile() as filtered:
        subprocess.run(
            ["bedtools", "intersect", "-v", "-a", splits / f"pool.fold{fold}.bed", "-b", pos],
            stdout=filtered,
            check=True,
        )
        filtered.seek(0)
        with subprocess.Popen(
            ["bedtools", "slop", "-b", "-300", "-g", e0 / "neg/chrom.sizes", "-i", "stdin"],
            stdin=filtered,
            stdout=subprocess.PIPE,
        ) as process:
            pool = pd.read_csv(
                process.stdout,
                sep="\t",
                header=None,
                usecols=[0, 1, 2, 3, 5],
                names=["chrom", "start", "end", "donor", "unused", "strand"],
                dtype={"donor": "category", "chrom": "category", "strand": "category"},
            )
            if process.wait():
                raise RuntimeError("bedtools slop failed")
    excluded = [name for name in pool.donor.cat.categories if name.rsplit("_", 1)[0] == rbp]
    pool = pool[(pool.end > pool.start) & ~pool.donor.isin(excluded)]
    n_pos = sum(1 for _ in pos.open())
    indices = random.Random(42).choices(range(len(pool)), k=n_pos)
    recovered = []
    for draw, site in enumerate(pool.iloc[indices].itertuples()):
        start = max(0, site.start - 50)
        end = min(fasta.get_reference_length(site.chrom), site.end + 50)
        seq = extract_seq(fasta, site.chrom, start, end, site.strand)
        if seq is None:
            continue
        center = start + 50 if site.strand == "+" else end - 51
        wid = f"{source}|{site.chrom}|{center}|{site.strand}|neg2|f{fold}"
        recovered.append((source, fold, draw, wid, seq, site.donor, site.donor.rsplit("_", 1)[1]))
    records = pd.DataFrame(
        recovered, columns=["experiment", "fold", "draw", "window_id", "seq", "donor", "donor_cell"]
    )
    np.testing.assert_array_equal(records.window_id, archived.window_id)
    np.testing.assert_array_equal(records.seq, archived.seq)
    if (n_pos, n_pos - len(records), len(records)) != (stats.n_sampled, stats.n_nonACGU, stats.n_final):
        raise ValueError(f"Reference extraction disagrees with E0 at {source} fold {fold}")
    if not set(records.donor_cell) <= {"K562", "HepG2"}:
        raise ValueError("Unexpected cell in the E0 donor pool")
    records["target_donor"] = records.donor_cell == cell
    return records.drop(columns="seq")


def donor_table(args, sources):
    stats = pd.read_csv(args.e0 / "neg/negatives_stats.tsv", sep="\t").query("track=='neg2'")
    stats = stats.set_index(["experiment", "fold"])
    with pysam.FastaFile(str(args.genome)) as fasta:
        for source in sources:
            archive = pd.read_csv(args.e0 / f"neg/{source}.negatives.tsv", sep="\t").query(
                "track=='neg2'"
            )
            for fold in range(5):
                yield recover(
                    args.e0,
                    source,
                    fold,
                    archive[archive.fold == fold],
                    stats.loc[(source, fold)],
                    fasta,
                )
            print("RECOVERED", source, flush=True)


def rank_metrics(y, score, device):
    """Compute AP at observed and equal prevalence, and tie-aware AUROC on CUDA."""
    y = torch.as_tensor(y, device=device, dtype=torch.float64)
    values, order = torch.sort(torch.as_tensor(score, device=device), descending=True)
    _, counts = torch.unique_consecutive(values, return_counts=True)
    last = counts.cumsum(0) - 1
    tp = y[order].cumsum(0)[last]
    fp = last + 1 - tp
    tpr, fpr = tp / tp[-1], fp / fp[-1]
    zero = torch.zeros(1, device=device, dtype=torch.float64)
    recall_step = torch.diff(tpr, prepend=zero)
    ap = (tp / (tp + fp) * recall_step).sum()
    ap50 = (tpr / (tpr + fpr) * recall_step).sum()
    auc = torch.trapezoid(torch.cat([zero, tpr]), torch.cat([zero, fpr]))
    return torch.stack([ap, ap50, auc]).cpu().numpy()


def score(root, donors, sources, device):
    cross = root / "e1_tail_cross_cell_20261204"
    original = pd.read_csv(cross / "tasks.tsv", sep="\t").query("subset=='all' and track=='neg2'")
    original = original.set_index(["source", "fold", "seed", "encoder"])
    groups = donors.groupby(["experiment", "fold"], sort=False)
    rows = []
    for source in sources:
        rbp, cell = source.rsplit("_", 1)
        target = rbp + ("_HepG2" if cell == "K562" else "_K562")
        for fold in range(5):
            d = groups.get_group((target, fold))
            for encoder in ["rnafm", "rinalmo"]:
                with np.load(cross / encoder / f"{source}.f{fold}.neg2.npz") as saved:
                    y = saved["label"]
                    np.testing.assert_array_equal(saved["ids"][y == 0], d.window_id)
                    actual_target = np.zeros(len(y), dtype=bool)
                    actual_target[y == 0] = d.target_donor.to_numpy()
                    masks = {
                        "all": np.ones(len(y), dtype=bool),
                        "target_donor": (y == 1) | actual_target,
                        "other_donor": (y == 1) | ~actual_target,
                    }
                    knn, head = saved["knn"], saved["head"]
                    for group, mask in masks.items():
                        label = y[mask]
                        nn = rank_metrics(label, knn[mask], device)
                        for seed, raw in enumerate(head):
                            h = rank_metrics(label, raw[mask], device)
                            if group == "all":
                                prev = original.loc[(source, fold, seed, encoder)]
                                np.testing.assert_allclose(
                                    [h[0], nn[0], h[2], nn[2]],
                                    [prev.head_ap, prev.knn_ap, prev.head_auroc, prev.knn_auroc],
                                    rtol=0,
                                    atol=1e-10,
                                )
                            key = dict(
                                rbp=rbp,
                                source=source,
                                target=target,
                                fold=fold,
                                seed=seed,
                                encoder=encoder,
                                subset=group,
                                n_pos=int(label.sum()),
                                n_neg=int((label == 0).sum()),
                            )
                            for name, a in [("head", h), ("knn", nn), ("delta", h - nn)]:
                                key.update(
                                    {name + "_" + m: v for m, v in zip(["ap", "ap50", "auroc"], a)}
                                )
                            rows.append(key)
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "e0", "genome", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    sources = (args.root / "e1_tail_same_library_20261204/tail_experiments.txt").read_text().split()
    rows_file = args.out / "drawn_donors.tsv.gz"
    counts_file = args.out / "donor_counts.tsv"
    if counts_file.exists():
        donors = pd.read_csv(rows_file, sep="\t")
    else:
        donors = pd.concat(donor_table(args, sources), ignore_index=True)
        donors.to_csv(rows_file, sep="\t", index=False)
    counts = donors.groupby(["experiment", "fold"]).target_donor.agg(["size", "sum", "mean"])
    counts.columns = ["n_neg", "n_target_donor", "frac_target_donor"]
    if set(counts.index) != {(source, fold) for source in sources for fold in range(5)}:
        raise ValueError("Incomplete provenance panel")
    if counts_file.exists():
        archived = pd.read_csv(counts_file, sep="\t", index_col=["experiment", "fold"])
        pd.testing.assert_frame_equal(counts, archived)
    else:
        counts.to_csv(counts_file, sep="\t")
    device, info = require_cuda()
    results = score(args.root, donors, sources, device)
    if len(results) != len(sources) * 5 * 2 * 3 * 3:
        raise ValueError("Incomplete cross-cell provenance panel")
    results.to_csv(args.out / "tasks.tsv", sep="\t", index=False)
    metrics = [c for c in results if c.startswith(("head_", "knn_", "delta_"))]
    unit = results.groupby(["subset", "encoder", "rbp"])[metrics].mean().reset_index()
    unit.to_csv(args.out / "per_rbp.tsv", sep="\t", index=False)
    summaries = []
    for (subset, encoder), g in unit.groupby(["subset", "encoder"]):
        entry = dict(subset=subset, encoder=encoder, n_rbp=len(g), **g[metrics].mean().to_dict())
        draw = np.random.default_rng(20261203).integers(0, len(g), (10_000, len(g)))
        for name in ["delta_ap50", "delta_auroc"]:
            lo, hi = np.quantile(g[name].to_numpy()[draw].mean(axis=1), [0.025, 0.975])
            entry.update(
                {name + "_lo": lo, name + "_hi": hi, name + "_positive": int((g[name] > 0).sum())}
            )
        summaries.append(entry)
    pd.DataFrame(summaries).to_csv(args.out / "summary.tsv", sep="\t", index=False)
    changes = []
    for encoder, group in unit.groupby("encoder"):
        for metric in ["delta_ap50", "delta_auroc"]:
            pairs = group.pivot(index="rbp", columns="subset", values=metric)
            draw = np.random.default_rng(20261203).integers(0, len(pairs), (10_000, len(pairs)))
            for subset in ["target_donor", "other_donor"]:
                delta = (pairs[subset] - pairs["all"]).to_numpy()
                lo, hi = np.quantile(delta[draw].mean(axis=1), [.025, .975])
                changes.append((encoder, subset, metric, len(delta), delta.mean(), lo, hi))
    pd.DataFrame(changes, columns=["encoder", "subset", "metric", "n_rbp", "change", "lo", "hi"]).to_csv(
        args.out / "change_from_pooled.tsv", sep="\t", index=False
    )
    (args.out / "verification.json").write_text(
        json.dumps(
            dict(
                status="passed",
                cuda=info,
                recovered_draws=len(donors),
                sources=len(sources),
                folds=5,
                result_rows=len(results),
                original_panel_metrics_replayed=4 * len(results) // 3,
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
