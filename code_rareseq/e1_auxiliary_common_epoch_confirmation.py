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
    unmatched = []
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
            if not old[key].equals(new[key]):
                common = min(len(old), len(new))
                differences = (old[key].iloc[:common] != new[key].iloc[:common]).any(axis=1)
                first = int(differences.to_numpy().nonzero()[0][0]) if differences.any() else common
                failure = dict(cell=cell, fold=fold, seed=seed, method=later,
                               archived_best=epochs[later],
                               replay_best=json.loads((replay / rel / "verified.json").read_text())["best_epoch"],
                               archived_epochs=len(old), replay_epochs=len(new), first_different_epoch=first + 1,
                               archived_first=old[key].iloc[first].to_dict() if first < len(old) else None,
                               replay_first=new[key].iloc[first].to_dict() if first < len(new) else None,
                               reason="trajectory_mismatch")
            else:
                a, b = [
                    torch.load(p / "best.pt", map_location="cpu", weights_only=True)
                    for p in (archived, replay / rel)
                ]
                failure = None if set(a) == set(b) and all(torch.equal(v, b[k]) for k, v in a.items()) else dict(
                    cell=cell, fold=fold, seed=seed, method=later, reason="best_state_mismatch"
                )
            if failure:
                missing = dest / "unreproduced"
                missing.mkdir(exist_ok=True)
                (missing / receipt.name).write_text(json.dumps(failure, indent=2) + "\n")
                unmatched.append(receipt.stem)
                print("UNREPRODUCED_SOURCE", failure, flush=True)
                continue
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
    if unmatched:
        raise RuntimeError("Original common-epoch panel incomplete: " + ", ".join(unmatched))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--folds", type=int, nargs="+", choices=range(1, 5), default=[1, 2, 3, 4])
    a = p.parse_args()
    run(a.root, ((fold, seed, cell) for fold in a.folds for seed in range(3) for cell in ("HepG2", "K562")))


if __name__ == "__main__":
    main()
