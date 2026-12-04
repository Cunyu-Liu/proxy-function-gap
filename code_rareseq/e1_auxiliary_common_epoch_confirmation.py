"""Recover the earlier validation-selected epoch for every matched auxiliary-gradient confirmation fit."""

import argparse
import json
from pathlib import Path

import pandas as pd
import torch

from e1_frozen_baselines import require_cuda
from e1_multiresbind import fit


def run(root, sources):
    work = root / "e1_multiresbind_cross_cell_20261204"
    blocked = work / "auxiliary_gradient"
    original_receipt = json.loads((blocked / "confirmation.json").read_text())
    if original_receipt["status"] != "passed" or original_receipt["source_models"] != 24:
        raise ValueError("The four-fold intervention must be complete")
    target_names = json.loads((blocked / "gradient_probe.json").read_text())["targets"]
    dest = blocked / "common_epoch_confirmation"
    dest.mkdir(exist_ok=True)
    device, hardware = require_cuda()
    for fold, seed, cell in sources:
        rel = Path("models") / f"{cell}.f{fold}.s{seed}"
        receipt = dest / f"{cell}.f{fold}.s{seed}.json"
        if receipt.exists():
            continue
        runs = {"shared": work, "blocked": blocked}
        epochs = {
            k: json.loads((p / rel / "verified.json").read_text())["best_epoch"] for k, p in runs.items()
        }
        anchor = min(epochs.values())
        state = {k: str((p / rel / "best.pt").relative_to(work)) for k, p in runs.items()}
        later = None
        if len(set(epochs.values())) > 1:
            later = max(epochs, key=epochs.get)
            archived = runs[later] / rel
            replay = dest / later
            fit(
                work,
                replay,
                cell,
                fold,
                seed,
                "rna",
                device,
                hardware,
                backbone_targets=target_names if later == "blocked" else None,
                capture_epoch=anchor,
            )
            captured = replay / rel / f"epoch_{anchor}.pt"
            if not captured.exists():
                raise ValueError(f"Missing common epoch for {rel}")
            key = ["epoch", "training_bce_weighted", "validation_bce"]
            old, new = [pd.read_csv(p / "history.tsv", sep="\t") for p in (archived, replay / rel)]
            pd.testing.assert_frame_equal(old[key], new[key], check_exact=True)
            a, b = [
                torch.load(p / "best.pt", map_location="cpu", weights_only=True)
                for p in (archived, replay / rel)
            ]
            if set(a) != set(b) or not all(torch.equal(v, b[k]) for k, v in a.items()):
                raise ValueError(f"Best weights did not reproduce for {rel}")
            state[later] = str(captured.relative_to(work))
        report = dict(
            fold=fold,
            seed=seed,
            cell=cell,
            best_epochs=epochs,
            common_epoch=anchor,
            replayed=later,
            common_states=state,
            status="passed",
        )
        receipt.with_suffix(".tmp").write_text(json.dumps(report, indent=2) + "\n")
        receipt.with_suffix(".tmp").replace(receipt)
        print("ACCEPTED_COMMON_EPOCH", report, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--folds", type=int, nargs="+", choices=range(1, 5), default=[1, 2, 3, 4])
    a = p.parse_args()
    run(a.root, ((fold, seed, cell) for fold in a.folds for seed in range(3) for cell in ("HepG2", "K562")))


if __name__ == "__main__":
    main()
