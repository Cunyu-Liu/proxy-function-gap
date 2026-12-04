"""Check epoch recovery for a real RNA-FM adapter on a small source train/validation subset."""

import argparse
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import torch
import e1_finetune as ft
from e1_frozen_baselines import load_tiers


def frozen_subset(cfg):
    name = "AGGF1_HepG2"
    positives = pd.read_csv(
        Path(cfg.windows_dir) / f"{name}.windows.tsv", sep="\t", usecols=["window_id", "seq"]
    )
    wanted = set(positives.window_id)
    selected = []
    for part in pd.read_csv(
        Path(cfg.neg_dir) / "window_fold_map.tsv", sep="\t", usecols=["window_id", "fold"], chunksize=120000
    ):
        selected.append(part[part.window_id.isin(wanted)])
    positives = positives.merge(pd.concat(selected), on="window_id", validate="one_to_one")
    negative = pd.read_csv(
        Path(cfg.neg_dir) / f"{name}.negatives.tsv", sep="\t", usecols=["window_id", "fold", "track", "seq"]
    ).query("track=='neg2'")
    task = dict(
        experiment=name,
        rbp="AGGF1",
        tier=load_tiers(cfg.positives_audit)["AGGF1"],
        fold=0,
        val_fold=1,
        train_folds=[2, 3, 4],
        track="neg2",
        splits=[],
        fold_counts=[],
    )
    arrays = []
    for folds in ([2, 3, 4], [1], []):
        by_class = []
        counts = {}
        for category, frame in [("positive", positives), ("negative", negative)]:
            subset = frame[frame.fold.isin(folds)].groupby("fold", sort=True).head(8)
            counts[category] = {str(k): int(v) for k, v in subset.fold.value_counts().items()}
            by_class.append(subset)
        rows = pd.concat(by_class)
        y = np.repeat([1, 0], [len(v) for v in by_class]).astype(np.int64)
        ids = rows.window_id.tolist()
        task["splits"].append((ids, y))
        task["fold_counts"].append(counts)
        arrays.append((ids, rows.seq.tolist(), y))
    if [len(v[0]) for v in arrays] != [48, 16, 0]:
        raise ValueError("Incomplete recovery-test source split")
    return task, arrays[:2]


def compare(out):
    tag = Path("tasks/AGGF1_HepG2.f0.neg2")
    left, right = [out / p / tag for p in ("uninterrupted", "resumed")]
    if not all(
        (d / ".complete").exists() and not (d / "last_lora_epoch.pt").exists() for d in (left, right)
    ):
        raise ValueError("Incomplete recovery comparison")
    history = [(d / "history.jsonl").read_text().splitlines() for d in (left, right)]
    if history[0] != history[1]:
        raise ValueError("Restarted training changed the epoch trajectory")
    with np.load(left / "validation_predictions.npz") as a, np.load(
        right / "validation_predictions.npz"
    ) as b:
        for k in ("window_id", "label", "score"):
            np.testing.assert_array_equal(a[k], b[k])
    ck = [ft.load_checkpoint_compressed(str(d)) for d in (left, right)]
    tensors = 0
    for key in ("encoder_state", "head_state"):
        for name, value in ck[0][key].items():
            if not torch.equal(value, ck[1][key][name]):
                raise ValueError(f"Recovered optimum differs at {name}")
            tensors += 1
    recovered = json.loads((right / "metadata.json").read_text())
    result = dict(
        status="passed",
        verified_epochs=len(history[0]),
        best_epoch=recovered["best_epoch"],
        training_rows=48,
        validation_rows=16,
        used_test_rows=0,
        restart_after_committed_epoch=2,
        identical_trainable_tensors=tensors,
        identical_validation_scores=16,
    )
    (out / "recovery.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage", choices=["interrupt", "resume", "uninterrupted", "compare"], required=True)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    if a.stage == "compare":
        compare(a.out)
        return
    cfg = SimpleNamespace(**json.loads(a.config.read_text())["args"])
    cfg.out = str(a.out / ("uninterrupted" if a.stage == "uninterrupted" else "resumed"))
    cfg.batch = 16
    device, hw = ft.require_cuda()
    task, arrays = frozen_subset(cfg)
    tokenizer, fast, _ = ft.load_tokenizer(cfg.model)
    if a.stage == "interrupt":
        save = ft.save_lora_epoch

        class StopAfterTwoEpochs(Exception):
            pass

        def interrupted(path, state):
            if state["epoch"] == 3:
                raise StopAfterTwoEpochs
            save(path, state)

        ft.save_lora_epoch = interrupted
        try:
            ft.train_task(task, arrays, cfg, tokenizer, fast, device, hw)
        except StopAfterTwoEpochs:
            print("Forced exit after two committed epochs and three logged epochs")
            return
        raise ValueError("Did not interrupt before training finished")
    ft.train_task(task, arrays, cfg, tokenizer, fast, device, hw)


if __name__ == "__main__":
    main()
