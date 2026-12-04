"""Pair the validation-selected RNA-FM LoRA run with the original frozen RNA-FM BCE head."""

import argparse
import csv
import gzip
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd

from e1_frozen_baselines import require_cuda
from e1_multiresbind_evaluate import checked_metrics, METRICS
from e1_pysster_verify import interval


def read_table(path):
    return pd.read_csv(path, sep="\t")


def evaluate(root, probe_path):
    base = root / "e1_rnafm_finetune_strict3train_p20"
    selection = json.loads((base / "fold0_lora_rank_selection.json").read_text())
    if selection["test_used"] or selection["selection_seed"] != 0:
        raise ValueError("Rank must be fixed using source validation")
    rank = selection["selected_rank"]
    tuned = base / f"f0_lora_r{rank}_s0"
    frozen = root / "e1_main_strict3train_p20_v2/f0_modern_bce_s0"
    if not (frozen / ".complete").is_file() or not (tuned / ".eval_complete").is_file():
        raise ValueError("Both original source runs must have completed")
    out = base / "paired_frozen_f0_s0"
    out.mkdir(exist_ok=True)
    tune_cfg = json.loads((tuned / "finetune_config.json").read_text())["args"]
    frozen_cfg = json.loads((frozen / "modern_config.json").read_text())
    for name in (
        "windows_dir",
        "neg_dir",
        "split_clstr",
        "exps_file",
        "positives_audit",
        "folds",
        "tracks",
        "seed",
        "patience",
        "epochs",
        "min_delta",
        "data_version",
    ):
        if tune_cfg[name] != frozen_cfg[name]:
            raise ValueError(f"Source protocols differ on {name}")
    keys = ["experiment", "track"]
    a, b = [read_table(d / "split_audit.tsv").set_index(keys).sort_index() for d in (frozen, tuned)]
    # Reuse the original recorded identities of every train, validation and test split.
    columns = ["fold", "val_fold", "train_folds", "rbp", "tier"]
    columns += [f"{s}_{c}_id_sha256" for s in ("train", "val", "test") for c in ("pos", "neg")]
    pd.testing.assert_frame_equal(a[columns], b[columns], check_exact=True)
    if len(a) != 292 or not a.index.is_unique:
        raise ValueError("The source panel must contain the 292 paired tasks")
    refs = [
        read_table(d / file).query("split=='test'").set_index(keys)
        for d, file in [(frozen, "modern_results.tsv"), (tuned, "finetune_results.tsv")]
    ]
    device, hardware = require_cuda()
    rows = []
    with gzip.open(frozen / "modern_test_predictions.tsv.gz", "rt") as hd:
        records = csv.DictReader(hd, delimiter="\t")
        for key, group in itertools.groupby(records, key=lambda r: (r["experiment"], r["track"])):
            experiment, track = key
            frame = pd.DataFrame.from_records(group)
            if not (frame["split"] == "test").all() or not (frame["fold"] == "0").all():
                raise ValueError(f"Unexpected partition: {key}")
            file = tuned / "test_tasks" / f"{experiment}.f0.{track}" / "test_predictions.npz"
            with np.load(file) as fn:
                y = fn["label"]
                np.testing.assert_array_equal(frame.window_id, fn["window_id"])
                np.testing.assert_array_equal(frame.label.astype(int), y)
                values = [
                    checked_metrics(y, frame.score.to_numpy(np.float32), device),
                    checked_metrics(y, fn["score"], device),
                ]
            row = dict(
                experiment=experiment,
                track=track,
                rbp=a.loc[key, "rbp"],
                tier=a.loc[key, "tier"],
                n=len(y),
                positive=int(y.sum()),
                negative=len(y) - int(y.sum()),
            )
            for name, score, ref in zip(["frozen", "lora"], values, refs):
                np.testing.assert_allclose(
                    score[[0, 2]],
                    ref.loc[key, ["auprc", "auroc"]].to_numpy(dtype=float),
                    atol=1e-12,
                    rtol=0,
                )
                row.update({name + "_" + m: float(v) for m, v in zip(METRICS, score)})
            row.update({"delta_" + m: float(v) for m, v in zip(METRICS, values[1] - values[0])})
            rows.append(row)
    tasks = pd.DataFrame(rows)
    pd.testing.assert_index_equal(tasks.set_index(keys).sort_index().index, a.index)
    tasks.to_csv(out / "tasks.tsv", sep="\t", index=False)
    tail_names = (root / "e1_tail_same_library_20261204/tail_experiments.txt").read_text().split()
    probe_names = probe_path.read_text().split()
    if set(tail_names) != set(tasks.query("tier=='tail'").experiment) or len(probe_names) != 12:
        raise ValueError("Tail panel or prespecified capacity-probe cohort differs")
    metrics = [method + "_" + m for method in ("frozen", "lora", "delta") for m in METRICS]
    sets = {
        "all": tasks,
        **{k: g for k, g in tasks.groupby("tier")},
        "full_probe": tasks[tasks.experiment.isin(probe_names)],
    }
    by_protein = []
    summary = []
    for group, frame in sets.items():
        if group == "full_probe" and frame.experiment.nunique() != len(probe_names):
            raise ValueError("Missing prespecified full probe experiment")
        means = frame.groupby(["track", "rbp"], as_index=False)[metrics].mean()
        by_protein.append(means.assign(cohort=group))
        for track, part in means.groupby("track"):
            for m in METRICS:
                effect = part["delta_" + m].to_numpy()
                lo, hi = interval(effect)
                summary.append(
                    dict(
                        cohort=group,
                        track=track,
                        metric=m,
                        proteins=len(part),
                        experiments=frame.experiment.nunique(),
                        frozen=part["frozen_" + m].mean(),
                        lora=part["lora_" + m].mean(),
                        gain=effect.mean(),
                        lo=lo,
                        hi=hi,
                        higher=int((effect > 0).sum()),
                        lower=int((effect < 0).sum()),
                    )
                )
    pd.concat(by_protein, ignore_index=True).to_csv(out / "per_protein.tsv", sep="\t", index=False)
    results = pd.DataFrame(summary)
    results.to_csv(out / "summary.tsv", sep="\t", index=False)
    receipt = dict(
        status="passed",
        fold=0,
        seed=0,
        rank=rank,
        tasks=len(tasks),
        aligned_test_rows=int(tasks.n.sum()),
        tail_test_rows=int(tasks.query("tier=='tail'").n.sum()),
        split_id_checks=len(a) * 6,
        data_version=tune_cfg["data_version"],
        cuda=hardware,
        probe_experiments=probe_names,
    )
    (out / "paired.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(results.query("metric=='ap50'").to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--probe-exps", type=Path, required=True)
    args = parser.parse_args()
    evaluate(args.root, args.probe_exps)
