"""Evaluate the four-fold common-epoch intervention and decompose the selected-epoch change."""

import argparse
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import torch

from e1_auxiliary_epoch_evaluate import read_model, score_pair
from e1_frozen_baselines import require_cuda
from e1_multiresbind_evaluate import METRICS, checked_metrics, representative_rows
from e1_pysster_verify import interval
from e5_multiresbind_external import bootstrap
from e5_multiresbind_external_data import ASSAYS


def differences(scores, later):
    # Only one trajectory can continue past the earlier selected epoch in a given fit.
    s, b = scores["shared"], scores["blocked"]
    a = scores.get("anchor", s)
    common = (a, b) if later == "shared" else ((s, a) if later == "blocked" else (s, b))
    subsequent = (s, a) if later == "shared" else ((a, b) if later == "blocked" else (s, s))
    return {"selected": (s, b), "equal_epoch": common, "later_epochs": subsequent}


def summarize_proteins(rows, columns, data):
    summary = []
    for key, g in rows.groupby(columns):
        r = dict(zip(columns, key if isinstance(key, tuple) else (key,)))
        for m in METRICS:
            r[m] = g[m].mean()
            r[m + "_lo"], r[m + "_hi"] = interval(g[m].to_numpy())
            r[m + "_positive"] = int((g[m] > 0).sum())
        summary.append(r)
    pd.DataFrame(summary).to_csv(data, sep="\t", index=False)


def evaluate(root):
    work = root / "e1_multiresbind_cross_cell_20261204"
    blocked = work / "auxiliary_gradient"
    out = blocked / "common_epoch_confirmation"
    device, hardware = require_cuda()
    torch.backends.cudnn.allow_tf32 = False
    codes = torch.cat([torch.eye(4, device=device), torch.full((1, 4), 0.25, device=device)])
    data = torch.as_tensor(np.load(work / "inputs.npy"), device=device)
    names = (work / "rbps.txt").read_text().split()
    targets = json.loads((blocked / "gradient_probe.json").read_text())["targets"]
    starts = pd.read_csv(work / "tiles.tsv.gz", sep="\t", usecols=["tile_start"]).tile_start.to_numpy()
    assays = {}
    for rbp in ASSAYS:
        folder = root / "e5/external_multiresbind_20261204" / rbp
        pairs = pd.read_csv(folder / "pairs.tsv.gz", sep="\t").query("retained")
        assays[rbp] = (pairs, torch.as_tensor(np.load(folder / "inputs.npy"), device=device))
    rows, ext = [], defaultdict(dict)
    for f in range(1, 5):
        for seed in range(3):
            for cell in ("HepG2", "K562"):
                tag = f"{cell}.f{f}.s{seed}"
                info = json.loads((out / (tag + ".json")).read_text())
                if info["status"] != "passed":
                    raise ValueError(f"Unverified common epoch: {tag}")
                later = info["replayed"]
                rel = Path("models") / tag / "best.pt"
                models = {
                    "shared": read_model(work / rel, device),
                    "blocked": read_model(blocked / rel, device),
                }
                if later:
                    models["anchor"] = read_model(work / info["common_states"][later], device)
                for rbp in targets:
                    source = rbp + "_" + cell
                    with np.load(work / f"{source}.f{f}.target.npz") as t:
                        ids, tile, y = t["ids"], t["indices"], t["y"]
                    pred = score_pair(models, data, tile, names.index(rbp), codes)
                    uniq = representative_rows(ids, tile, y, starts)
                    for unit, select in [("windows", slice(None)), ("tiles", uniq)]:
                        absolute = {
                            k: checked_metrics(y[select], v[select], device) for k, v in pred.items()
                        }
                        changes = {k: a - b for k, (a, b) in differences(absolute, later).items()}
                        np.testing.assert_allclose(
                            changes["equal_epoch"] + changes["later_epochs"],
                            changes["selected"],
                            atol=1e-12,
                        )
                        for k, v in changes.items():
                            rows.append(
                                dict(
                                    unit=unit,
                                    source=source,
                                    rbp=rbp,
                                    cell=cell,
                                    fold=f,
                                    seed=seed,
                                    contrast=k,
                                    **dict(zip(METRICS, v)),
                                )
                            )
                    if rbp in assays:
                        allpairs, values = assays[rbp]
                        pair = allpairs[allpairs.fold == f]
                        ix = np.r_[pair.pos_tile, pair.neg_tile]
                        score = score_pair(models, values, ix, names.index(rbp), codes)
                        packet = out / "external" / rbp / tag
                        packet.parent.mkdir(exist_ok=True, parents=True)
                        np.savez_compressed(
                            packet.with_suffix(packet.suffix + ".npz"),
                            pair_id=pair.pair_id.to_numpy(dtype=str),
                            genes=pair.gene.to_numpy(dtype=str),
                            **score,
                        )
                        for k, (a, b) in differences(score, later).items():
                            blocks = ext[source, k]
                            entry = blocks.setdefault(
                                f,
                                dict(
                                    gene=pair.gene.to_numpy(dtype=str),
                                    y=np.repeat([1, 0], len(pair)),
                                    multi=[],
                                    heads=[],
                                ),
                            )
                            entry["multi"].append(a)
                            entry["heads"].append(b)
    tasks = pd.DataFrame(rows)
    if len(tasks) != 24 * 9 * 2 * 3:
        raise ValueError("Incomplete four-fold internal contrasts")
    tasks.to_csv(out / "internal_tasks.tsv", sep="\t", index=False)
    per = tasks.groupby(["rbp", "unit", "contrast"], as_index=False)[list(METRICS)].mean()
    per.to_csv(out / "per_rbp.tsv", sep="\t", index=False)
    summarize_proteins(per, ["unit", "contrast"], out / "internal_summary.tsv")
    external = []
    for (source, k), folds in ext.items():
        if len(folds) != 4 or any(len(v["multi"]) != 3 for v in folds.values()):
            raise ValueError("Incomplete external fold or seed coverage")
        obs, ci = bootstrap(list(folds.values()), device)
        external.append(
            dict(
                source=source,
                contrast=k,
                ap=obs[0],
                ap_lo=ci[0, 0],
                ap_hi=ci[1, 0],
                auroc=obs[1],
                auroc_lo=ci[0, 1],
                auroc_hi=ci[1, 1],
            )
        )
    pd.DataFrame(external).to_csv(out / "external_summary.tsv", sep="\t", index=False)
    (out / "evaluation.json").write_text(
        json.dumps(
            dict(
                status="passed",
                source_fits=24,
                contrasts=3,
                internal_rows=len(tasks),
                external=len(external),
                cuda=hardware,
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    evaluate(parser.parse_args().root)
