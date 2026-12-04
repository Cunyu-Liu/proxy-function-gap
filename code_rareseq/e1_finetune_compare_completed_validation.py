#!/usr/bin/env python3
"""Compare completed fine-tuning tasks with a reference run on validation only."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from e1_frozen_baselines import metrics


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    rows = []
    for marker in sorted((args.run / "tasks").glob("*/.complete")):
        task = marker.parent.name
        reference = args.reference / "tasks" / task
        if not (reference / "validation_predictions.npz").exists():
            continue
        meta = json.loads((marker.parent / "metadata.json").read_text())
        ref_meta = json.loads((reference / "metadata.json").read_text())
        with np.load(marker.parent / "validation_predictions.npz") as data:
            auroc, auprc = metrics(data["label"], data["score"])
        with np.load(reference / "validation_predictions.npz") as data:
            ref_auroc, ref_auprc = metrics(data["label"], data["score"])
        rows.append(
            dict(
                task=task,
                rbp=meta.get("rbp"),
                tier=meta.get("tier"),
                track=meta.get("track"),
                auprc=auprc,
                reference_auprc=ref_auprc,
                d_auprc=auprc - ref_auprc,
                auroc=auroc,
                reference_auroc=ref_auroc,
                d_auroc=auroc - ref_auroc,
                best_epoch=meta.get("best_epoch"),
                reference_best_epoch=ref_meta.get("best_epoch"),
                stopped_epoch=meta.get("stopped_epoch"),
                reference_stopped_epoch=ref_meta.get("stopped_epoch"),
            )
        )
    if not rows:
        raise ValueError("No completed tasks with matching reference predictions")
    frame = pd.DataFrame(rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.out, sep="\t", index=False)
    print(frame[["d_auprc", "d_auroc"]].describe().to_string())
    print(frame.groupby(["track", "tier"])[["d_auprc", "d_auroc"]].agg(["count", "mean", "median", "min", "max"]).to_string())


if __name__ == "__main__":
    main()
