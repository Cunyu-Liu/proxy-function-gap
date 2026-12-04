"""Reconstruct the four accepted RNA-FM adapters needed for the independent assays."""

import argparse
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import e1_finetune as ft

TRACK = {"SSB": "neg2", "TROVE2": "neg1c"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    root = parser.parse_args().root
    base = root / "e1_rnafm_finetune_strict3train_p20"
    accepted = base / "f0_lora_r16_s0"
    selection = json.loads((base / "fold0_lora_rank_selection.json").read_text())
    if (
        selection["selected_rank"] != 16
        or selection["test_used"]
        or not (accepted / ".eval_complete").is_file()
    ):
        raise ValueError("Expected accepted validation-selected rank 16")
    cfg = SimpleNamespace(**json.loads((accepted / "finetune_config.json").read_text())["args"])
    work = root / "e5/lora_matched_external_f0s0"
    work.mkdir(parents=True, exist_ok=True)
    cfg.out = str(work / "source_replay")
    device, info = ft.require_cuda()
    loader = ft.SequenceLoader(cfg)
    tasks = [t for t in ft.cached_tasks(loader, cfg) if TRACK.get(t["rbp"]) == t["track"]]
    if {(t["experiment"], t["track"]) for t in tasks} != {
        (rbp + "_" + cell, tr) for rbp, tr in TRACK.items() for cell in ("K562", "HepG2")
    } or len(tasks) != 4:
        raise ValueError("Incomplete four-source panel")
    tok, fast, _ = ft.load_tokenizer(cfg.model)
    for task in tasks:
        folder = Path(ft.task_dir(cfg.out, task))
        original = Path(ft.task_dir(str(accepted), task))
        if (folder / "replayed.json").is_file():
            continue
        report = ft.train_task(task, loader.arrays(task), cfg, tok, fast, device, info)
        old_history, new_history = [
            [json.loads(line) for line in (p / "history.jsonl").read_text().splitlines()]
            for p in (original, folder)
        ]
        if old_history != new_history:
            raise ValueError(f"Source history differs for {folder.name}")
        with np.load(original / "validation_predictions.npz") as a, np.load(
            folder / "validation_predictions.npz"
        ) as b:
            for k in a.files:
                np.testing.assert_array_equal(a[k], b[k])
        ck = ft.load_checkpoint_compressed(str(folder))
        model, head = ft.build_model(cfg, cfg.model, device)
        ft.restore_state(model, head, ck)
        ids, seq, y = loader.arrays(task, include_test=True)[2]
        scores = ft.evaluate_scores(model, head, tok, fast, seq, cfg.batch, device)
        with np.load(accepted / "test_tasks" / folder.name / "test_predictions.npz") as ref:
            np.testing.assert_array_equal(ref["window_id"], ids)
            np.testing.assert_array_equal(ref["label"], y)
            np.testing.assert_array_equal(ref["score"], scores)
        ft.atomic_json(
            str(folder / "replayed.json"),
            {
                "source": task["experiment"],
                "track": task["track"],
                "test_rows": len(y),
                "validation_rows": report["n_eval"],
                "training_rows": report["n_train"],
                "best_epoch": report["best_epoch"],
                "epochs_reproduced": len(old_history),
                "source_test_scores_exact": True,
            },
        )
        del model, head, ck
        print("Reproduced", folder.name, flush=True)
    ft.atomic_json(
        str(work / "replay.json"),
        {"status": "passed", "sources": 4, "fold": 0, "seed": 0, "rank": 16, "cuda": info},
    )


if __name__ == "__main__":
    main()
