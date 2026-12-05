"""Independent-inventory validation of the frozen R12 stability gate."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from stability_gate import N_REPLAYS, N_INNER, BOOTSTRAP, BASE_SEED, SIZES, run_replay, summarize

TASKS = ("gba1", "gck_missense", "rad51d")


def load_inventory(task, input_dir):
    path = Path(input_dir) / f"scores_{task}.npz"
    with np.load(path, allow_pickle=True) as z:
        mask = z["test_mask"]
        frame = pd.DataFrame({
            "id": z["ids"][mask].astype(str),
            "label": z["y"][mask].astype(float),
            "primary": z["s9_esm35"][mask].astype(float),
            "fallback": z["s9_esm8"][mask].astype(float),
        })
    frame = frame.sort_values("id").reset_index(drop=True)
    assert len(frame) > 600 and frame.id.is_unique
    assert np.isfinite(frame[["label", "primary", "fallback"]]).all().all()
    return frame


def run_task(task, output, input_dir):
    frame = load_inventory(task, input_dir)
    rows = []
    for size in SIZES:
        for seed in range(N_REPLAYS):
            rows.extend(run_replay(frame, size, seed))
        print(f"{task}: finished pilot_size={size}", flush=True)
    draws = pd.DataFrame(rows)
    draws.to_csv(output / "draws.csv.gz", index=False)
    summary = summarize(draws)
    summary["inventory"] = task
    summary["n_test"] = len(frame)
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def macro_summary(summaries):
    records = []
    for task, summary in summaries.items():
        for row in summary["metrics"]:
            if row["policy"] in ("stable_gate", "utility", "dual"):
                records.append({"inventory": task, **row})
    frame = pd.DataFrame(records)
    macro = frame.groupby(["pilot_size", "policy"])[["accuracy", "loss_sd"]].mean().reset_index()
    wide = frame.pivot(index=["inventory", "pilot_size"], columns="policy", values="loss_sd")
    delta = (wide["stable_gate"] - wide["dual"]).to_numpy()
    rng = np.random.default_rng(BASE_SEED + 4242)
    idx = rng.integers(0, len(delta), size=(BOOTSTRAP, len(delta)))
    means = delta[idx].mean(axis=1)
    passes = {task: bool(summary["candidate_pass"]) for task, summary in summaries.items()}
    return {
        "per_inventory_candidate_pass": passes,
        "n_inventory_pass": sum(passes.values()),
        "macro_metrics": macro.to_dict(orient="records"),
        "macro_stable_minus_dual": {
            "mean_delta": float(delta.mean()),
            "ci95": [float(x) for x in np.quantile(means, [0.025, 0.975])],
        },
        "replication_success": bool(sum(passes.values()) >= 2 and delta.mean() <= 0.005),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--input-dir", type=Path, default=Path(".pool_staging/r12_independent_validation"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    summaries = {}
    for task in TASKS:
        task_output = args.output / task
        task_output.mkdir(parents=True, exist_ok=True)
        summaries[task] = run_task(task, task_output, args.input_dir)
    meta = macro_summary(summaries)
    (args.output / "meta_summary.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta, indent=2), flush=True)


if __name__ == "__main__":
    main()
