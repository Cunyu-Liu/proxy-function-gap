#!/usr/bin/env python3
"""R3 capacity-control verdict: full fine-tuning vs LoRA on the matched probe subset.

Reads per-task test metadata (auroc/auprc) from LoRA fold0 (f0_lora_s{seed}) and the
full capacity probe (f0_fullprobe_s{seed}) for the 12 probe experiments x 2 tracks,
against the frozen BCE baseline. Reports per-tier deltas (full-BCE, LoRA-BCE, full-LoRA)
and a descriptive paired bootstrap over the sampled RBPs within each tier and track. Tests mechanism predictions A/B.
Run after the continuation driver completes the full probe + LoRA fold0 seeds.
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd


def read_test_meta(run_dir, exp, fold, track):
    p = Path(run_dir) / "test_tasks" / f"{exp}.f{fold}.{track}" / "metadata.json"
    if not p.is_file():
        return None
    m = json.loads(p.read_text())
    return m["auroc"], m["auprc"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/e1_rnafm_finetune_strict3train_p20")
    ap.add_argument("--probe-exps", default="/root/rareseq/data/e0/probe_exps.txt")
    ap.add_argument("--baseline", required=True, help="frozen BCE per-task modern_results.tsv (test split)")
    ap.add_argument("--matched-baseline", help="optional protocol-matched frozen BCE modern_results.tsv")
    ap.add_argument("--seeds", default="0,1,2")
    ap.add_argument("--fold", type=int, default=0, choices=[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--boot", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=20261202)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    exps = [l.strip() for l in open(args.probe_exps) if l.strip()]
    seeds = [int(s) for s in args.seeds.split(",")]
    tracks = ["neg1c", "neg2"]
    base_path = args.matched_baseline or args.baseline
    base = pd.read_csv(base_path, sep="\t")
    base = base[(base.split == "test") & (base.fold == args.fold)].set_index(["experiment", "track"], verify_integrity=True)
    selection = json.loads((Path(args.root) / "fold0_lora_rank_selection.json").read_text())
    rank = int(selection["selected_rank"])

    for seed in seeds:
        lora_dir = f"f0_lora_r{rank}_s0" if seed == 0 else f"f0_lora_s{seed}"
        for dirname in (lora_dir, f"f0_fullprobe_s{seed}"):
            check = Path(args.root) / dirname / "pre_retention_verification.json"
            if not check.is_file():
                raise SystemExit(f"R3 requires verified test outcomes: {dirname}")
            verified = json.loads(check.read_text())
            if verified["status"] != "passed" or not verified["require_eval"]:
                raise SystemExit(f"R3 verification failed: {dirname}")
    rows = []
    for exp in exps:
        for tr in tracks:
            b = base.loc[(exp, tr)]
            for seed in seeds:
                lora_dir = f"f0_lora_r{rank}_s0" if seed == 0 else f"f0_lora_s{seed}"
                lora = read_test_meta(Path(args.root) / lora_dir, exp, args.fold, tr)
                full = read_test_meta(f"{args.root}/f0_fullprobe_s{seed}", exp, args.fold, tr)
                if lora is None or full is None:
                    raise SystemExit(f"R3 incomplete: {exp} {tr} seed={seed}")
                rows.append({"experiment": exp, "rbp": b["rbp"], "track": tr, "tier": b["tier"], "seed": seed,
                             "bce_auroc": b["auroc"], "bce_auprc": b["auprc"],
                             "lora_auroc": lora[0], "lora_auprc": lora[1],
                             "full_auroc": full[0], "full_auprc": full[1]})
    df = pd.DataFrame(rows)
    for metric in ("auroc", "auprc"):
        df[f"full_minus_bce_{metric}"] = df[f"full_{metric}"] - df[f"bce_{metric}"]
        df[f"lora_minus_bce_{metric}"] = df[f"lora_{metric}"] - df[f"bce_{metric}"]
        df[f"full_minus_lora_{metric}"] = df[f"full_{metric}"] - df[f"lora_{metric}"]

    rng = np.random.default_rng(args.seed)
    df.to_csv(f"{args.out}/r3_pertask.tsv", sep="\t", index=False)
    summary = {"n_rows": len(df), "n_exps": df.experiment.nunique(), "seeds": seeds,
               "selected_rank": rank, "baseline": base_path,
               "baseline_protocol": "matched_batch256_bf16_no_normalization" if args.matched_baseline else "original_batch512_fp32_standardized",
               "by_tier_and_track": {}}
    for (tier, track), g in df.groupby(["tier", "track"]):
        t = {"rows": len(g), "n_rbps": g.rbp.nunique()}
        for metric in ("auroc", "auprc"):
            for cmp in ("full_minus_bce", "lora_minus_bce", "full_minus_lora"):
                # Cell lines and seeds of one RBP share the biological sampling unit.
                values = g.groupby("rbp")[f"{cmp}_{metric}"].mean().to_numpy()
                t[f"{cmp}_{metric}"] = {"rbp_macro_mean": float(values.mean())}
                if len(values) > 1:
                    boots = rng.choice(values, (args.boot, len(values)), replace=True).mean(axis=1)
                    t[f"{cmp}_{metric}"]["descriptive_ci95"] = np.percentile(boots, [2.5, 97.5]).tolist()
        summary["by_tier_and_track"].setdefault(tier, {})[track] = t
    json.dump(summary, open(f"{args.out}/r3_verdict.json", "w"), indent=2)
    print(json.dumps(summary, indent=2))
    print("R3_VERDICT_DONE", args.out)


if __name__ == "__main__":
    main()
