"""Gene-level paired bootstrap for the verified SUV3 GSE301408 readout (§7.1).

10,000 draws, seed 20261204 (frozen constants, no runtime override). Each draw
resamples genes with replacement and carries both pair members and ALL FOUR
combinations -- decomposed at (encoder, source_cell) granularity -- together,
following the ro60_gene_uncertainty.py weighted-ranking precedent. One draw
yields 4 combination effects + their mean = 5 rows. Requires the independent
full-matrix verification.json (status=passed) before reading any prediction.
Reports per-combination and 4-combination-mean AP/AUROC gain 95% intervals for
every fixed slice (all / novel_genes / q05 / non_chrm), for Ngn2 and NK, and for
both source tracks (neg2 descriptive per G4). Observed effects are asserted
per (encoder, source) against the 15-row equal-weight mean of scores.tsv.
Runs are logged via E1RunLogger (F3).
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch

from e1_locked_logger import E1RunLogger
from log_run import sha256_file
from suv3_ecclip_evaluate import FOLDS, N_SEEDS, SLICES
from suv3_score_verify import ENCODERS, EXPERIMENTS, TRACKS

DRAWS = 10000
SEED = 20261204
BATCH = 64
SOURCE_CELLS = ["HepG2", "K562"]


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


def load_combo_source(combo_dir, source, device):
    """One (encoder, source_cell) combination: 5 folds x 3 seeds = 15 cells."""
    rankings, pop = [], None
    for f in FOLDS:
        with np.load(combo_dir / f"{source}.f{f}.npz") as z:
            data = {k: z[k] for k in z.files}
        if pop is None:
            pop = data
        else:
            for k in ("ids", "pair", "gene", "label", "is_chrm"):
                if not np.array_equal(data[k], pop[k]):
                    raise ValueError(f"population differs across folds: {combo_dir} {source} f{f}")
            for sl in SLICES:
                if not np.array_equal(data[f"slice_{sl}"], pop[f"slice_{sl}"]):
                    raise ValueError(f"slice mask differs across folds: {combo_dir} {source} f{f}")
        y = torch.as_tensor(data["label"], dtype=torch.float64, device=device)
        rankings.append(([ranked(v, y, device) for v in data["head"]], ranked(data["knn"], y, device)))
    if len(rankings) != len(FOLDS):
        raise ValueError("incomplete fold grid")
    return pop, rankings


def effect(weights, rankings):
    """Equal-weight mean over the 5 folds x 3 seeds of ONE (enc, source) combo."""
    diff = torch.zeros((len(weights), 2), dtype=torch.float64, device=weights.device)
    for heads, nn in rankings:
        base = weighted_metrics(weights, nn)
        for h in heads:
            diff += weighted_metrics(weights, h) - base
    return diff / (len(rankings) * N_SEEDS)


def bootstrap_group(rankings_by_combo, window_codes, n_genes, draws, seed, device):
    """rankings_by_combo: 4 (encoder, source) combos; one draw -> 4 rows + mean."""
    rng = np.random.default_rng(seed)
    samples = []
    for start in range(0, draws, BATCH):
        size = min(BATCH, draws - start)
        g = rng.integers(n_genes, size=(size, n_genes))
        counts = np.zeros((size, n_genes + 1), dtype=np.int64)
        np.add.at(counts, (np.arange(size)[:, None], g), 1)
        w = torch.as_tensor(counts, device=device, dtype=torch.float64)[:, window_codes]
        per_combo = torch.stack([effect(w, r) for r in rankings_by_combo])
        summary = per_combo.mean(0)
        samples.append(torch.cat([per_combo, summary[None]], dim=0).cpu().numpy())
    return np.concatenate(samples, axis=1)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scores-root", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--log", type=Path, required=True)
    p.add_argument("--device", choices=["auto", "cuda", "cpu"], default="auto")
    p.add_argument("--data-version", default="suv3-gse301408-20261206")
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    gate_path = args.scores_root / "verification.json"
    gate = json.loads(gate_path.read_text())
    if gate.get("status") != "passed":
        raise SystemExit("full-matrix independent verification must be passed before bootstrap")
    if args.device == "cpu":
        device = "cpu"
    elif args.device == "cuda" or torch.cuda.is_available():
        device = "cuda"
    else:
        device = "cpu"
    logger = E1RunLogger(str(args.log), stage="E5", kind="suv3_bootstrap")
    run_id = logger.start(
        config=dict(scores_root=str(args.scores_root), draws=DRAWS, seed=SEED, device=device,
                    slices=SLICES, experiments=EXPERIMENTS, tracks=TRACKS,
                    combos="2 encoders x 2 source cells, carried together per draw"),
        data_version=args.data_version,
        inputs=[dict(path=str(gate_path), sha256=sha256_file(gate_path))],
        code_version=sha256_file(__file__))
    rows, audit = [], dict(run_id=run_id, device=device, draws=DRAWS, seed=SEED, groups=[])
    try:
        for name in EXPERIMENTS:
            sources = [f"SUPV3L1_{c}" for c in SOURCE_CELLS]
            for track in TRACKS:
                combo_dirs = {enc: args.scores_root / f"scores_{enc}" / f"{name}_{track}" for enc in ENCODERS}
                statuses = []
                for d in combo_dirs.values():
                    if (d / "infeasible.json").exists():
                        statuses.append("infeasible")
                    else:
                        statuses.append(json.loads((d / "verification.json").read_text())["status"])
                if any(s == "infeasible" for s in statuses):
                    audit["groups"].append(dict(external_name=name, track=track, status="not_run_infeasible"))
                    continue
                if any(s != "passed" for s in statuses):
                    raise SystemExit(f"{name}/{track}: combo verification not passed")
                labels = [f"{enc}_{src}" for enc in ENCODERS for src in sources]
                pops, rankings, score_tables = [], [], []
                for enc in ENCODERS:
                    d = combo_dirs[enc]
                    sc = pd.read_csv(d / "scores.tsv", sep="\t")
                    for src in sources:
                        pop, rk = load_combo_source(d, src, device)
                        pops.append(pop)
                        rankings.append(rk)
                        score_tables.append(sc[(sc.source == src) & (sc.track == track)])
                for sl in SLICES:
                    mask = pops[0][f"slice_{sl}"]
                    for pop in pops[1:]:
                        if not np.array_equal(pop[f"slice_{sl}"], mask):
                            raise ValueError(f"slice mask differs across combos: {name}/{track}/{sl}")
                    pair_mask = mask[: len(mask) // 2]
                    genes = pops[0]["gene"][pair_mask]
                    uniq = np.unique(genes)
                    n_pairs = int(pair_mask.sum())
                    if n_pairs == 0 or len(uniq) < 2:
                        audit["groups"].append(dict(external_name=name, track=track, slice=sl,
                                                    status="degenerate_skipped", n_pairs=n_pairs))
                        continue
                    gene_index = {g: i for i, g in enumerate(uniq)}
                    pair_codes = np.array([gene_index.get(g, len(uniq)) for g in pops[0]["gene"]], dtype=np.int64)
                    window_codes = np.concatenate([pair_codes, pair_codes])
                    window_codes_t = torch.as_tensor(window_codes, device=device)
                    w_obs = torch.as_tensor(mask.astype(np.float64), device=device)[None, :]
                    observed = np.stack([effect(w_obs, r)[0].cpu().numpy() for r in rankings])
                    for i, sc in enumerate(score_tables):
                        sub = sc[sc.slice == sl]
                        if len(sub) != len(FOLDS) * N_SEEDS:
                            raise ValueError(f"{name}/{track}/{sl} combo {i}: expected 15 score rows, got {len(sub)}")
                        ref = np.array([(sub.head_ap - sub.knn_ap).mean(),
                                        (sub.head_auroc - sub.knn_auroc).mean()])
                        np.testing.assert_allclose(observed[i], ref, atol=1e-9, rtol=0,
                                                   err_msg=f"{name}/{track}/{sl} combo {labels[i]} observed vs scores.tsv")
                    samples = bootstrap_group(rankings, window_codes_t, len(uniq), DRAWS, SEED, device)
                    if samples.shape[0] != len(labels) + 1:
                        raise ValueError("samples/labels dimension mismatch")
                    lo, hi = np.quantile(samples, [0.025, 0.975], axis=1)
                    mean_observed = observed.mean(0)
                    for j, label in enumerate(labels + ["mean_4combos"]):
                        obs = observed[j] if j < len(labels) else mean_observed
                        rows.append(dict(external_name=name, track=track, slice=sl, combo=label,
                                         genes=len(uniq), pairs=n_pairs, draws=DRAWS, seed=SEED,
                                         delta_ap=obs[0], ap_lo=lo[j][0], ap_hi=hi[j][0],
                                         delta_auroc=obs[1], auroc_lo=lo[j][1], auroc_hi=hi[j][1]))
                    audit["groups"].append(dict(external_name=name, track=track, slice=sl, status="bootstrapped",
                                                genes=len(uniq), pairs=n_pairs))
        frame = pd.DataFrame(rows)
        frame.to_csv(args.out / "bootstrap.tsv", sep="\t", index=False)
        (args.out / "bootstrap.json").write_text(json.dumps(audit, indent=2) + "\n")
        logger.finish(metrics=dict(n_rows=len(frame), n_groups=len(audit["groups"])),
                      outputs=[str(args.out / "bootstrap.tsv"), str(args.out / "bootstrap.json")],
                      notes="gene-level paired bootstrap; 4 combos + mean per draw; readout gate passed")
        print(frame.to_string(index=False), flush=True)
    except BaseException as exc:
        logger.finish(status="failed", notes=f"{type(exc).__name__}: {exc}")
        raise


if __name__ == "__main__":
    main()