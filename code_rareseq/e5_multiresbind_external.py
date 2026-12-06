"""Compare strictly donor-restricted heads and Multi-resBind on region-held-out external pairs.

--rbps selects a subset of ASSAYS; the default (SSB TROVE2) reproduces the legacy
run exactly. Non-default selections read and write suffixed receipts so the
legacy phase tables are never rewritten.
"""

import argparse
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import torch

from e1_cross_cell_checkpoints import score_checkpoint
from e1_frozen_baselines import embedding_rows, require_cuda
from e1_multiresbind import ResidualBind, independent_forward
from e1_multiresbind_evaluate import checked_metrics
from e1_multiresbind_specificity import predict
from e5_multiresbind_external_data import ASSAYS, DEFAULT_RBPS
from ecclip_ssb_evaluate import external_vectors
from ro60_gene_uncertainty import ranked, weighted_metrics


def multitask_scores(work, data, indices, cell, fold, seeds, column, codes):
    unique, inverse = np.unique(indices, return_inverse=True)
    output = []
    for seed in seeds:
        folder = work / "models" / f"{cell}.f{fold}.s{seed}"
        if json.loads((folder / "verified.json").read_text())["status"] != "passed":
            raise ValueError(f"Source model incomplete: {folder}")
        m = ResidualBind(73).to(data.device)
        m.load_state_dict(torch.load(folder / "best.pt", map_location=data.device, weights_only=True))
        m.eval()
        logits = predict(m, data, torch.as_tensor(unique, device=data.device), codes)[:, column].cpu().numpy()
        probe = np.linspace(0, len(unique) - 1, 8, dtype=int)
        independent = independent_forward(m, data[unique[probe]].cpu().numpy())[:, column]
        np.testing.assert_allclose(
            torch.sigmoid(torch.from_numpy(independent)).numpy(),
            torch.sigmoid(torch.from_numpy(logits[probe]).double()).numpy(),
            rtol=0,
            atol=3e-4,
        )
        output.append(logits[inverse])
    return output


def bootstrap(records, device):
    # Resample each gene once per draw; it carries both pair members and every model.
    gene_names = np.unique(np.concatenate([r["gene"] for r in records]))
    folds = []
    for rec in records:
        gene = np.searchsorted(gene_names, rec["gene"])
        g = torch.as_tensor(np.tile(gene, 2), device=device)
        y = torch.as_tensor(rec["y"], device=device, dtype=torch.float64)
        rankings = [(ranked(m, y, device), ranked(h, y, device)) for m, h in zip(rec["multi"], rec["heads"])]
        folds.append((g, rankings))
    gen = np.random.default_rng(20261204)
    n = len(gene_names)

    def effect(weights):
        out = torch.zeros((len(weights), 2), device=device, dtype=torch.float64)
        total = torch.zeros(len(weights), device=device, dtype=torch.float64)
        for g, rankings in folds:
            w = weights[:, g]
            mass = w.sum(1) / 2
            d = sum(weighted_metrics(w, a) - weighted_metrics(w, b) for a, b in rankings) / len(rankings)
            out += d * mass[:, None]
            total += mass
        return (out / total[:, None]).cpu().numpy()

    original = effect(torch.ones((1, n), device=device, dtype=torch.float64))[0]
    effects = []
    for size in [16] * 62 + [8]:
        draws = gen.multinomial(n, np.full(n, 1 / n), size=size)
        effects.append(effect(torch.as_tensor(draws, device=device, dtype=torch.float64)))
    return original, np.quantile(np.concatenate(effects), [0.025, 0.975], axis=0)


def compare_source_orderings(internal, external, out, phase, suffix=""):
    keys = ["source", "encoder", "fold", "seed"]
    internal = internal[internal.baseline.isin(["head_rnafm", "head_rinalmo"])].copy()
    internal["encoder"] = internal.baseline.str.removeprefix("head_")
    joined = external.merge(
        internal[keys + ["rbp", "windows", "delta_ap50"]], on=keys, how="left", validate="one_to_one"
    )
    if joined.delta_ap50.isna().any():
        raise ValueError("A fitted external head lacks its matched internal comparison")
    signs = ["internal_multi_minus_head_ap50", "external_multi_minus_head_ap"]
    joined = joined.rename(columns={"delta_ap50": signs[0], "delta_ap": signs[1]})
    joined["ordering_changes"] = joined[signs[0]] * joined[signs[1]] < 0
    cols = [
        "rbp",
        "source",
        "encoder",
        "assay",
        "fold",
        "seed",
        "windows",
        "pairs",
        "genes",
        *signs,
        "ordering_changes",
    ]
    joined[cols].to_csv(out / f"{phase}_internal_external_same_source{suffix}.tsv", sep="\t", index=False)
    rows = []
    for (rbp, source, enc, assay), g in joined.groupby(["rbp", "source", "encoder", "assay"]):
        a, b = g[signs].mean()
        rows.append(
            dict(
                rbp=rbp,
                source=source,
                encoder=enc,
                assay=assay,
                folds=g.fold.nunique(),
                seeds=g.seed.nunique(),
                paired_fits=len(g),
                internal_multi_minus_head_ap50=a,
                external_multi_minus_head_ap=b,
                mean_order_changes=bool(a * b < 0),
                individual_order_changes=int(g.ordering_changes.sum()),
            )
        )
    pd.DataFrame(rows).to_csv(out / f"{phase}_internal_external_by_source{suffix}.tsv", sep="\t", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--phase", choices=["pilot", "full"], required=True)
    parser.add_argument(
        "--rbps", nargs="+", choices=sorted(ASSAYS), default=None,
        help="assays to score (default: SSB TROVE2)",
    )
    a = parser.parse_args()
    rbps = tuple(a.rbps) if a.rbps else DEFAULT_RBPS
    suffix = "" if rbps == DEFAULT_RBPS else "_" + "_".join(rbps).lower()
    work = a.root / "e1_multiresbind_cross_cell_20261204"
    strict = a.root / "e1_tail_cross_cell_strict_20261204"
    out = a.root / "e5/external_multiresbind_20261204"
    inputs = json.loads((out / f"inputs{suffix}.json").read_text())
    if inputs["status"] != "passed":
        raise ValueError("External pairs have not passed input verification")
    if {s["rbp"] for s in inputs["assays"]} != set(rbps):
        raise ValueError("Input verification receipt does not match the selected assays")
    full = a.phase == "full"
    if json.loads((work / f"{a.phase}.json").read_text())["source_models"] != (30 if full else 2):
        raise ValueError("Internal comparison incomplete")
    device, hw = require_cuda()
    names = (work / "rbps.txt").read_text().split()
    codes = torch.cat([torch.eye(4, device=device), torch.full((1, 4), 0.25, device=device)])
    folds = range(5 if full else 1)
    seeds = range(3 if full else 1)
    tasks, summary = [], []
    for rbp in rbps:
        path, external = ASSAYS[rbp]
        atlas = a.root / "e5" / path
        dest = out / rbp
        pairs = pd.read_csv(dest / "pairs.tsv.gz", sep="\t")
        source_rows = [
            pd.read_csv(atlas / f"{external}.{tag}.tsv", sep="\t") for tag in ("windows", "negatives")
        ]
        for role, part in zip(("positive", "negative"), source_rows):
            np.testing.assert_array_equal(pairs[role + "_id"], part.window_id)
        data = torch.as_tensor(np.load(dest / "inputs.npy"), device=device)
        multi = {}
        for cell in ("HepG2", "K562"):
            for f in folds:
                subset = pairs[pairs.retained & (pairs.fold == f)]
                idx = np.r_[subset.pos_tile.to_numpy(), subset.neg_tile.to_numpy()]
                multi[cell, f] = multitask_scores(work, data, idx, cell, f, seeds, names.index(rbp), codes)
        for enc in ("rnafm", "rinalmo"):
            cfg = SimpleNamespace(**json.loads((strict / f"{enc}_full_config.json").read_text()))
            emb = [
                external_vectors(atlas / f"emb_{enc}", rows, external, kind, cfg.model)
                for kind, rows in zip(("pos", "neg"), source_rows)
            ]
            for cell in ("HepG2", "K562"):
                source = rbp + "_" + cell
                blocks = []
                for f in folds:
                    subset = pairs[pairs.retained & (pairs.fold == f)]
                    idx = subset.index.to_numpy()
                    genes = subset.gene.to_numpy(dtype=str)
                    y = np.repeat([1, 0], len(idx))
                    x = np.concatenate([v[idx] for v in emb])
                    src = strict / enc / f"{source}.f{f}"
                    with np.load(src / "retrieval.npz") as old:
                        vx = embedding_rows(cfg.emb_dir, cfg.model, source, old["val_id"])
                    task = dict(
                        experiment=source,
                        fold=f,
                        val_fold=(f + 1) % 5,
                        train_folds=sorted(set(range(5)) - {f, (f + 1) % 5}),
                        track="neg2",
                    )
                    heads = []
                    for seed in seeds:
                        val, head = score_checkpoint(src / f"s{seed}.pt", task, seed, vx, x, device)
                        with np.load(src / f"s{seed}.npz") as original:
                            np.testing.assert_array_equal(original["val"], val)
                        heads.append(head)
                        m = checked_metrics(y, multi[cell, f][seed], device)
                        h = checked_metrics(y, head, device)
                        np.testing.assert_allclose([m[0], h[0]], [m[1], h[1]], rtol=0, atol=1e-12)
                        rec = dict(
                            assay=external,
                            encoder=enc,
                            source=source,
                            fold=f,
                            seed=seed,
                            pairs=len(idx),
                            genes=len(set(genes)),
                        )
                        for tag, values in (("multi", m), ("head", h), ("delta", m - h)):
                            rec[tag + "_ap"], rec[tag + "_auroc"] = values[0], values[2]
                        tasks.append(rec)
                    blocks.append(dict(gene=genes, y=y, multi=multi[cell, f], heads=heads))
                    np.savez_compressed(
                        dest / f"{enc}_{source}.f{f}.{a.phase}.npz",
                        pair_id=subset.pair_id,
                        genes=genes,
                        y=y,
                        multi=np.stack(multi[cell, f]),
                        head=np.stack(heads),
                    )
                frame = pd.DataFrame([r for r in tasks if r["encoder"] == enc and r["source"] == source])
                cols = [tag + "_" + m for tag in ("multi", "head", "delta") for m in ("ap", "auroc")]
                row = dict(
                    assay=external,
                    source=source,
                    encoder=enc,
                    pairs=sum(len(b["gene"]) for b in blocks),
                    genes=len(np.unique(np.concatenate([b["gene"] for b in blocks]))),
                )
                row.update(dict(zip(cols, np.average(frame[cols], weights=frame.pairs, axis=0))))
                if full:
                    observed, ci = bootstrap(blocks, device)
                    np.testing.assert_allclose(
                        observed, [row["delta_ap"], row["delta_auroc"]], rtol=0, atol=1e-12
                    )
                    for i, m in enumerate(("ap", "auroc")):
                        row["delta_" + m + "_lo"], row["delta_" + m + "_hi"] = ci[:, i]
                summary.append(row)
            del emb
    if len(tasks) != 4 * len(rbps) * len(folds) * len(seeds):
        raise ValueError("Incomplete external assay, source and seed matrix")
    task_frame = pd.DataFrame(tasks)
    task_frame.to_csv(out / f"{a.phase}_tasks{suffix}.tsv", sep="\t", index=False)
    internal = pd.read_csv(work / f"{a.phase}_tasks.tsv", sep="\t")
    compare_source_orderings(internal, task_frame, out, a.phase, suffix)
    table = pd.DataFrame(summary)
    table.to_csv(out / f"{a.phase}_summary{suffix}.tsv", sep="\t", index=False)
    (out / f"{a.phase}{suffix}.json").write_text(
        json.dumps(
            dict(
                status="passed",
                assays=len(rbps),
                model_comparisons=len(tasks),
                gene_bootstraps=1000 if full else 0,
                cuda=hw,
            ),
            indent=2,
        )
        + "\n"
    )
    print(
        table[["source", "encoder", "pairs", "multi_ap", "head_ap", "delta_ap"]].to_string(index=False),
        flush=True,
    )


if __name__ == "__main__":
    main()
