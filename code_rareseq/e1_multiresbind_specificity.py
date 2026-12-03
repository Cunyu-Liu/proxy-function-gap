"""Test a fixed target-versus-other-occupancy score using frozen Multi-resBind checkpoints."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy.stats import spearmanr
from scipy.special import logsumexp

from e1_frozen_baselines import require_cuda
from e1_multiresbind import ResidualBind, expand, load_inputs
from e1_multiresbind_evaluate import METRICS, checked_metrics, representative_rows
from e1_pysster_verify import interval


@torch.no_grad()
def predict(model, data, indices, codes):
    return torch.cat([model(expand(data[batch], codes)) for batch in indices.split(256)])


def source_counts(model, data, codes, work, cell, fold, seed, names, proteins):
    with np.load(work / f"{cell}.f{fold}.splits.npz") as parts:
        val = parts["val"]
    labels = np.load(work / f"{cell}.labels.npy", mmap_mode="r")[val]
    p = predict(model, data, torch.as_tensor(val, device=data.device), codes).double().sigmoid()
    expectation = p.sum(1)
    observed = labels.sum(1)
    result = []
    for rbp in proteins:
        k = names.index(rbp)
        prediction = (expectation - p[:, k]).cpu().numpy()
        rho = spearmanr(prediction, observed - labels[:, k]).statistic
        if not np.isfinite(rho):
            raise ValueError(f"Undefined held-out occupancy correlation: {rbp}_{cell}")
        result.append(
            dict(rbp=rbp, source_cell=cell, fold=fold, seed=seed, source_val_tiles=len(val), spearman=rho)
        )
    return result


def donor_names(root, donors, source, fold, rows, y, panel):
    rbp, cell = source.rsplit("_", 1)
    target = rbp + ("_K562" if cell == "HepG2" else "_HepG2")
    draws = donors.get_group((target, fold))
    original = root / "e1_tail_cross_cell_strict_20261204" / "rnafm" / f"{source}.f{fold}"
    with np.load(original / "retrieval.npz") as ref:
        neg = ref["test_y"] == 0
        np.testing.assert_array_equal(ref["test_id"][neg], draws.window_id.to_numpy())
        represented = np.zeros(len(neg), bool)
        represented[neg] = draws.donor.str.rsplit("_", n=1).str[0].isin(panel)
        np.testing.assert_array_equal(neg[rows], y == 0)
    return represented[rows]


def target_scores(root, work, out, folder, model, data, codes, source, fold, seed, names, starts, donors):
    with np.load(work / f"{source}.f{fold}.target.npz") as target:
        ids, idx, y, rows = (target[k] for k in ("ids", "indices", "y", "rows"))
    unique, inverse = np.unique(idx, return_inverse=True)
    logits = predict(model, data, torch.as_tensor(unique, device=data.device), codes)
    rbp = source.rsplit("_", 1)[0]
    k = names.index(rbp)
    other = np.arange(len(names)) != k
    p = logits.double().sigmoid()
    relative = (torch.log(p[:, k]) - torch.log(p[:, other].sum(1))).cpu().numpy()
    probe = np.linspace(0, len(unique) - 1, 8, dtype=int)
    a = logits[probe].cpu().numpy().astype(np.float64)
    logp = -np.logaddexp(0, -a)
    np.testing.assert_allclose(
        relative[probe], logp[:, k] - logsumexp(logp[:, other], axis=1), atol=1e-12, rtol=0
    )
    raw = logits[:, k].cpu().numpy()[inverse]
    with np.load(folder / f"{source}.target.npz") as accepted:
        for key, ref in (("ids", ids), ("labels", y), ("tile", idx), ("logits", raw)):
            np.testing.assert_array_equal(accepted[key], ref)
    relative = relative[inverse]
    named = donor_names(root, donors, source, fold, rows, y, names)
    dest = out / "predictions"
    dest.mkdir(exist_ok=True)
    np.savez_compressed(dest / f"{source}.f{fold}.s{seed}.npz", ids=ids, y=y, raw=raw, relative=relative)
    records = []
    for unit, take in (("windows", np.arange(len(y))), ("tiles", representative_rows(ids, idx, y, starts))):
        a = checked_metrics(y[take], relative[take], data.device)
        b = checked_metrics(y[take], raw[take], data.device)
        rec = dict(
            rbp=rbp,
            source=source,
            fold=fold,
            seed=seed,
            unit=unit,
            n=len(take),
            negatives=int((y[take] == 0).sum()),
            represented_donors=int(named[take].sum()),
        )
        for tag, v in (("relative", a), ("raw", b), ("delta", a - b)):
            rec.update({tag + "_" + m: x for m, x in zip(METRICS, v)})
        records.append(rec)
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--phase", choices=("pilot", "confirmation"), required=True)
    args = parser.parse_args()
    work = args.root / "e1_multiresbind_cross_cell_20261204"
    pilot = args.phase == "pilot"
    prerequisite = "pilot.json" if pilot else "full.json"
    if json.loads((work / prerequisite).read_text())["source_models"] != (2 if pilot else 30):
        raise ValueError("Original paired comparison incomplete")
    out = work / "specificity"
    out.mkdir(exist_ok=True)
    device, hardware = require_cuda()
    data = load_inputs(work, "rna", device)
    codes = torch.cat([torch.eye(4, device=device), torch.full((1, 4), 0.25, device=device)])
    names = (work / "rbps.txt").read_text().split()
    starts = pd.read_csv(work / "tiles.tsv.gz", sep="\t", usecols=["tile_start"]).tile_start.to_numpy()
    sources = sorted(pd.read_csv(work / "target_coverage.tsv", sep="\t").source.unique())
    donors = pd.read_csv(args.root / "e1_tail_cross_cell_donors_20261204/drawn_donors.tsv.gz", sep="\t")
    donor_groups = donors[donors.target_donor].groupby(["experiment", "fold"])
    records, counts = [], []
    for cell in ("HepG2", "K562"):
        group = [s for s in sources if s.endswith("_" + cell)]
        for f in [0] if pilot else range(1, 5):
            for seed in [0] if pilot else range(3):
                folder = work / "models" / f"{cell}.f{f}.s{seed}"
                model = ResidualBind(len(names)).to(device)
                model.load_state_dict(
                    torch.load(folder / "best.pt", map_location=device, weights_only=True)
                )
                model.eval()
                counts.extend(
                    source_counts(
                        model, data, codes, work, cell, f, seed, names, [s.rsplit("_", 1)[0] for s in group]
                    )
                )
                for source in group:
                    records.extend(
                        target_scores(
                            args.root,
                            work,
                            out,
                            folder,
                            model,
                            data,
                            codes,
                            source,
                            f,
                            seed,
                            names,
                            starts,
                            donor_groups,
                        )
                    )
    result = pd.DataFrame(records)
    if len(records) != (2 if pilot else 24) * 9 * 2:
        raise ValueError("Incomplete two-direction comparison")
    result.to_csv(out / f"{args.phase}_tasks.tsv", sep="\t", index=False)
    pd.DataFrame(counts).to_csv(out / f"{args.phase}_source_occupancy.tsv", sep="\t", index=False)
    cols = [tag + "_" + m for tag in ("relative", "raw", "delta") for m in METRICS]
    unit = result.groupby(["unit", "rbp"])[cols].mean().reset_index()
    unit.to_csv(out / f"{args.phase}_per_rbp.tsv", sep="\t", index=False)
    summary = []
    for tag, g in unit.groupby("unit"):
        row = dict(unit=tag, proteins=len(g), **g[cols].mean().to_dict())
        for m in METRICS:
            field = "delta_" + m
            row[field + "_lo"], row[field + "_hi"] = interval(g[field].to_numpy())
            row[field + "_positive"] = int((g[field] > 0).sum())
        summary.append(row)
    table = pd.DataFrame(summary)
    table.to_csv(out / f"{args.phase}_summary.tsv", sep="\t", index=False)
    receipt = dict(
        status="passed", paired_tasks=len(records) // 2, source_correlations=len(counts), cuda=hardware
    )
    (out / f"{args.phase}.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(
        table[
            ["unit", "relative_ap50", "raw_ap50", "delta_ap50", "delta_ap50_lo", "delta_ap50_hi"]
        ].to_string(index=False),
        flush=True,
    )


if __name__ == "__main__":
    main()
