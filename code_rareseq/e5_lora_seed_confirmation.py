"""Train the eight prespecified fold-0 adapters and score the original independent site pairs."""

import argparse
import json
import os
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np
import pandas as pd

import e1_finetune as ft
from e1_multiresbind_evaluate import METRICS, checked_metrics
from e5_lora_replay_sources import TRACK
from e5_multiresbind_external_data import ASSAYS


def promote(stage, official):
    # The full production driver skips only tasks with its normal completion marker.
    official.parent.mkdir(parents=True, exist_ok=True)
    if official.exists():
        return False
    with TemporaryDirectory(dir=official.parent) as temp:
        copy = Path(temp) / stage.name
        shutil.copytree(stage, copy)
        if official.exists():
            return False
        os.rename(copy, official)
    return True


def score_source(root, cfg, task, loader, tokenizer, fast, device, info, audit):
    name, track, seed = task["experiment"], task["track"], cfg.seed
    base = root / "e1_rnafm_finetune_strict3train_p20"
    seed0 = root / "e5/lora_matched_external_f0s0"
    out = Path(cfg.out)
    receipt = out / f"{name}.json"
    if receipt.exists():
        return
    official = Path(ft.task_dir(str(base / f"f0_lora_s{seed}"), task))
    path = Path(ft.task_dir(str(out), task))
    reuse = (official / ".complete").is_file() and (official / "best.pt.zlib").is_file()
    if reuse:
        path = official
        meta = json.loads((path / "metadata.json").read_text())
    else:
        meta = ft.train_task(task, loader.arrays(task), cfg, tokenizer, fast, device, info)
    ck = ft.load_checkpoint_compressed(str(path))
    if not meta["early_stopped"] or ck["base_seed"] != seed or ck["lora_r"] != cfg.lora_r:
        raise ValueError("Unaccepted source fit")
    for key, val in ck["split_audit"].items():
        if key.endswith("_id_sha256") and audit.loc[(name, track), key] != val:
            raise ValueError(f"Archived fold split differs: {name} {key}")
    model, head = ft.build_model(cfg, cfg.model, device)
    ft.restore_state(model, head, ck)
    (_, _, _), (vid, vseq, vy), (tid, tseq, ty) = loader.arrays(task, include_test=True)
    val = ft.evaluate_scores(model, head, tokenizer, fast, vseq, cfg.batch, device)
    with np.load(path / "validation_predictions.npz") as saved:
        for key, actual in (("score", val), ("label", vy), ("window_id", vid)):
            np.testing.assert_array_equal(saved[key], actual)
    own = ft.evaluate_scores(model, head, tokenizer, fast, tseq, cfg.batch, device)
    internal = checked_metrics(ty, own, device)
    ft.atomic_npz(str(out / f"{name}.source_test.npz"), window_id=np.asarray(tid), score=own, y=ty)
    atlas_dir, prefix = ASSAYS[task["rbp"]]
    atlas = root / "e5" / atlas_dir
    observed = pd.concat(
        [pd.read_csv(atlas / f"{prefix}.{suffix}.tsv", sep="\t") for suffix in ("windows", "negatives")],
        ignore_index=True,
    )
    with np.load(seed0 / f"{name}.npz") as orig, np.load(atlas / "scores_rnafm" / f"{name}.f0.npz") as heads:
        mask = np.tile(orig["retained"], 2)
        np.testing.assert_array_equal(observed.window_id, heads["ids"])
        np.testing.assert_array_equal(observed.loc[mask, "window_id"], orig["retained_row_id"])
        np.testing.assert_array_equal(heads["head"][0, mask], orig["frozen"])
        y = orig["y"]
        frozen = heads["head"][seed, mask]
        pred = ft.evaluate_scores(
            model, head, tokenizer, fast, observed.loc[mask, "seq"].tolist(), cfg.batch, device
        )
        ft.atomic_npz(
            str(out / f"{name}.npz"), retained_row_id=orig["retained_row_id"], y=y, lora=pred, frozen=frozen
        )
    estimates = {
        arm: dict(zip(METRICS, checked_metrics(y, arr, device)))
        for arm, arr in [("lora", pred), ("frozen", frozen)]
    }
    adopted = not reuse and promote(path, official)
    ft.atomic_json(
        str(receipt),
        dict(
            source=name,
            track=track,
            seed=seed,
            fold=0,
            rank=cfg.lora_r,
            best_epoch=meta["best_epoch"],
            stopped_epoch=meta["stopped_epoch"],
            validation_rows=len(vid),
            test_rows=len(tid),
            validation_scores_exact=True,
            official_task_promoted=adopted,
            official_task_reused=reuse,
            source_test=dict(zip(METRICS, internal)),
            external=estimates,
        ),
    )
    print("VERIFIED_SOURCE", name, seed, len(pred), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    root = parser.parse_args().root
    base = root / "e1_rnafm_finetune_strict3train_p20"
    first = base / "f0_lora_r16_s0"
    selection = json.loads((base / "fold0_lora_rank_selection.json").read_text())
    if (
        selection["selected_rank"] != 16
        or selection["test_used"]
        or not (root / "e5/lora_matched_external_f0s0/external.json").is_file()
    ):
        raise ValueError("Original adapter and independent test must be fixed")
    cfg = SimpleNamespace(**json.loads((first / "finetune_config.json").read_text())["args"])
    if cfg.seed != 0 or cfg.folds != "0" or cfg.lora_r != 16:
        raise ValueError("Unexpected source configuration")
    work = root / "e5/lora_matched_external_seed_confirmation"
    audit = pd.read_csv(first / "split_audit.tsv", sep="\t").set_index(["experiment", "track"])
    loader = ft.SequenceLoader(cfg)
    tasks = [t for t in ft.cached_tasks(loader, cfg) if TRACK.get(t["rbp"]) == t["track"]]
    if len(tasks) != 4 or {t["experiment"] for t in tasks} != {
        f"{r}_{c}" for r in TRACK for c in ["K562", "HepG2"]
    }:
        raise ValueError("Incomplete four-source panel")
    device, hw = ft.require_cuda()
    tok, fast, ok = ft.load_tokenizer(cfg.model)
    if not ok:
        raise ValueError("Source tokenizer failed verification")
    for seed in (1, 2):
        out = work / f"s{seed}"
        out.mkdir(parents=True, exist_ok=True)
        cfg.seed, cfg.out = seed, str(out)
        ft.atomic_json(str(out / "config.json"), dict(args=vars(cfg), cuda=hw))
        for t in tasks:
            score_source(root, cfg, t, loader, tok, fast, device, hw, audit)
    ft.atomic_json(
        str(work / "sources.json"), dict(status="passed", fits=8, seeds=[1, 2], fold=0, rank=16, cuda=hw)
    )


if __name__ == "__main__":
    main()
