import argparse
import json
import os
from pathlib import Path

os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
os.environ.setdefault("PYTHONHASHSEED", "0")

import pandas as pd
import torch

from e1_frozen_baselines import require_cuda
from e1_multiresbind import fit


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--cell", choices=["HepG2", "K562"], default="HepG2")
    parser.add_argument("--fold", type=int, default=2)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--capture-epoch", type=int, default=18)
    args = parser.parse_args()

    device, hardware = require_cuda()
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False

    work = args.root / "e1_multiresbind_cross_cell_20261204"
    tag = f"{args.cell}.f{args.fold}.s{args.seed}"
    rel = Path("models") / tag
    archived = work / rel
    replay_root = work / "deterministic_replay"
    replay = replay_root / rel
    if replay.exists():
        raise FileExistsError(f"Refusing to overwrite {replay}")

    fit(
        work,
        replay_root,
        args.cell,
        args.fold,
        args.seed,
        "rna",
        device,
        hardware,
        capture_epoch=args.capture_epoch,
    )

    keys = ["epoch", "training_bce_weighted", "validation_bce"]
    old = pd.read_csv(archived / "history.tsv", sep="\t")[keys]
    new = pd.read_csv(replay / "history.tsv", sep="\t")[keys]
    common = min(len(old), len(new))
    differences = (old.iloc[:common].to_numpy() != new.iloc[:common].to_numpy()).any(axis=1)
    first = int(differences.nonzero()[0][0]) if differences.any() else common
    max_diff = float((old.iloc[:common].to_numpy() - new.iloc[:common].to_numpy()).max()) if common else None
    archived_state = torch.load(archived / "best.pt", map_location="cpu", weights_only=True)
    replay_state = torch.load(replay / "best.pt", map_location="cpu", weights_only=True)
    same_state = set(archived_state) == set(replay_state) and all(
        torch.equal(value, replay_state[key]) for key, value in archived_state.items()
    )
    archived_best = json.loads((archived / "verified.json").read_text())["best_epoch"]
    replay_best = json.loads((replay / "verified.json").read_text())["best_epoch"]
    receipt = {
        "status": "passed" if first == common and same_state and archived_best == replay_best else "mismatch",
        "cell": args.cell,
        "fold": args.fold,
        "seed": args.seed,
        "capture_epoch": args.capture_epoch,
        "archived_best_epoch": archived_best,
        "replay_best_epoch": replay_best,
        "archived_epochs": len(old),
        "replay_epochs": len(new),
        "first_different_epoch": first + 1 if first < common else None,
        "max_abs_history_difference": max_diff,
        "best_state_equal": same_state,
        "cuda": hardware,
        "deterministic_algorithms": True,
        "tf32": False,
    }
    replay_root.mkdir(parents=True, exist_ok=True)
    (replay_root / f"{tag}.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2), flush=True)


if __name__ == "__main__":
    main()
