"""Replay fully shared pilot fits to convergence, saving the blocked model's chosen epoch."""

import argparse
import json
from pathlib import Path

import pandas as pd

from e1_multiresbind import fit
from e1_frozen_baselines import require_cuda


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    args = parser.parse_args()
    work = args.root / "e1_multiresbind_cross_cell_20261204"
    blocked = work / "auxiliary_gradient"
    replay = blocked / "matched_epoch"
    if json.loads((blocked / "pilot.json").read_text())["status"] != "passed":
        raise ValueError("Both archived gradient conditions are required.")
    device, hardware = require_cuda()
    for cell in ("HepG2", "K562"):
        rel = Path("models") / f"{cell}.f0.s0"
        anchor = json.loads((blocked / rel / "verified.json").read_text())["best_epoch"]
        fit(work, replay, cell, 0, 0, "rna", device, hardware, capture_epoch=anchor)
        if not (replay / rel / f"epoch_{anchor}.pt").is_file():
            raise ValueError(f"{cell} did not reach the archived common epoch {anchor}")
        key = ["epoch", "training_bce_weighted", "validation_bce"]
        old, new = [pd.read_csv(d / rel / "history.tsv", sep="\t")[key] for d in (work, replay)]
        paired = old.merge(new, on="epoch", suffixes=("_archived", "_replayed"), how="outer")
        paired.to_csv(replay / rel / "trajectory.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
