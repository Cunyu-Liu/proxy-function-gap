#!/usr/bin/env python3
"""Aggregate the accepted five-fold three-seed RNA-FM fine-tuning matrix."""
import argparse
import json
import os

import pandas as pd

from e1_finetune import atomic_json
from e1_locked_logger import E1RunLogger as RunLogger
from log_run import sha256_file


def run_dir(root, mode, fold, seed, rank):
    if fold == 0 and seed == 0 and mode == "lora":
        return os.path.join(root, f"f0_lora_r{rank}_s0")
    return os.path.join(root, f"f{fold}_{mode}_s{seed}")


def summarize_continuation(root):
    report = json.load(open(os.path.join(root, "continuation_verification.json")))
    if report["status"] != "passed" or not report["require_eval"]:
        raise ValueError("Continuation evaluation has not passed verification")
    expected = {("lora", 0, s) for s in range(3)} | {("lora", f, 0) for f in range(1, 5)}
    expected.update(("full", 0, s) for s in range(3))
    runs = report["runs"]
    if len(runs) != len(expected) or {(r["mode"], int(r["fold"]), r["seed"]) for r in runs} != expected:
        raise ValueError("Verification does not cover the planned seven LoRA runs and three full probes")
    frames = []
    for r in runs:
        if not r["eval_passed"]:
            raise ValueError(f"Unverified evaluation: {r['run']}")
        frame = pd.read_csv(os.path.join(r["run"], "finetune_results.tsv"), sep="\t")
        frames.append(frame.assign(mode=r["mode"], seed=r["seed"], run_dir=r["run"]))
    results = pd.concat(frames, ignore_index=True)
    results.to_csv(os.path.join(root, "continuation_results.tsv"), sep="\t", index=False)
    results.groupby(["mode", "fold", "seed", "track", "split", "tier"])[["auroc", "auprc"]].mean().to_csv(
        os.path.join(root, "continuation_fold_seed_summary.tsv"), sep="\t")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", required=True)
    parser.add_argument("--log", required=True)
    parser.add_argument("--continuation", action="store_true", help="Summarize the verified deadline-feasible matrix")
    args = parser.parse_args()
    if args.continuation:
        summarize_continuation(args.root)
        return
    verification = json.load(open(os.path.join(args.root, "final_matrix_verification.json")))
    if verification.get("status") != "passed":
        raise ValueError("Final matrix has not passed independent verification")
    selection = json.load(open(os.path.join(args.root, "fold0_lora_rank_selection.json")))
    rank = int(selection["selected_rank"])
    lg = RunLogger(args.log, stage="E1", kind="finetune-matrix-summary")
    lg.start(config=vars(args), data_version="e0-v2-id90-strict3train-main",
             inputs=[os.path.join(args.root, "final_matrix_verification.json")],
             code_version=sha256_file(os.path.abspath(__file__)))
    frames, manifest = [], []
    logical_runs = 0
    for mode in ("lora", "full"):
        for fold in range(5):
            for seed in range(3):
                directory = run_dir(args.root, mode, fold, seed, rank)
                chunk_root = os.path.join(directory, "chunks")
                directories = ([os.path.join(chunk_root, name) for name in sorted(os.listdir(chunk_root))]
                               if mode == "full" else [directory])
                logical_runs += 1
                for chunk_directory in directories:
                    config = json.load(open(os.path.join(chunk_directory, "finetune_config.json")))
                    frame = pd.read_csv(os.path.join(chunk_directory, "finetune_results.tsv"), sep="\t")
                    frame["mode"] = mode
                    frame["seed"] = seed
                    frame["lora_r"] = rank if mode == "lora" else 0
                    frames.append(frame)
                    manifest.append({"mode": mode, "fold": fold, "seed": seed,
                                     "lora_r": frame.lora_r.iloc[0], "run_dir": chunk_directory,
                                     "n_rows": len(frame),
                                     "config_sha256": sha256_file(os.path.join(chunk_directory, "finetune_config.json")),
                                     "code_sha256": config["code_sha256"]})
    if logical_runs != 30:
        raise ValueError(f"Expected 30 logical runs, got {logical_runs}")
    results = pd.concat(frames, ignore_index=True)
    results.to_csv(os.path.join(args.root, "final_results.tsv"), sep="\t", index=False)
    pd.DataFrame(manifest).to_csv(os.path.join(args.root, "final_run_manifest.tsv"), sep="\t", index=False)
    results.groupby(["mode", "track", "split", "tier"])[["auroc", "auprc"]].mean().round(6).to_csv(
        os.path.join(args.root, "final_summary.tsv"), sep="\t")
    results.groupby(["mode", "fold", "seed", "track", "split", "tier"])[["auroc", "auprc"]].mean().round(6).to_csv(
        os.path.join(args.root, "final_fold_seed_summary.tsv"), sep="\t")
    atomic_json(os.path.join(args.root, "final_summary_config.json"),
                {"n_runs": logical_runs, "n_chunk_runs": len(frames),
                 "n_result_rows": len(results), "selected_rank": rank,
                 "selection_sha256": sha256_file(os.path.join(args.root, "fold0_lora_rank_selection.json")),
                 "data_version": "e0-v2-id90-strict3train-main",
                 "scope": "descriptive RNA-FM LoRA/full matrix; no SOTA claim",
                 "selection": "fold0/seed0 validation only; test excluded from all configuration choices"})
    lg.finish(metrics={"n_runs": logical_runs, "n_chunk_runs": len(frames),
                       "n_result_rows": len(results), "selected_rank": rank}, outputs=[args.root])
    print("E1_FINETUNE_MATRIX_SUMMARY_DONE", logical_runs, len(frames), len(results))


if __name__ == "__main__":
    main()
