#!/usr/bin/env python3
"""R3 capacity-control verdict: full fine-tuning vs LoRA on the matched probe subset.

Reads per-task test metadata (auroc/auprc) from LoRA fold0 (f0_lora_s{seed}) and the
full capacity probe (f0_fullprobe_s{seed}) for the 12 probe experiments x 2 tracks,
against the frozen BCE baseline. Reports per-tier deltas (full-BCE, LoRA-BCE, full-LoRA)
and a paired bootstrap (full vs LoRA) over tasks. Tests mechanism predictions A/B.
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
    ap.add_argument("--seeds", default="0,1,2")
    ap.add_argument("--fold", type=int, default=0)
    ap.add_argument("--out", required=True)
    ap.add_argument("--boot", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=20261202)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    exps = [l.strip() for l in open(args.probe_exps) if l.strip()]
    seeds = [int(s) for s in args.seeds.split(",")]
    tracks = ["neg1c", "neg2"]
    base = pd.read_csv(args.baseline, sep="\t")
    base = base[base.split == "test"].set_index(["experiment", "track"])
    tier_of = base["tier"].to_dict() if "tier" in base.columns else {}
    # tier per experiment (consistent across tracks)
    etier = {}
    for (exp, tr), row in base.iterrows():
        etier[exp] = row.get("tier", "?")

    rows = []
    for exp in exps:
        for tr in tracks:
            b = base.loc[(exp, tr)] if (exp, tr) in base.index else None
            if b is None:
                continue
            for seed in seeds:
                lora = read_test_meta(f"{args.root}/f0_lora_s{seed}", exp, args.fold, tr)
                full = read_test_meta(f"{args.root}/f0_fullprobe_s{seed}", exp, args.fold, tr)
                if lora is None or full is None:
                    continue
                rows.append({"experiment": exp, "track": tr, "tier": etier.get(exp, "?"), "seed": seed,
                             "bce_auroc": b["auroc"], "bce_auprc": b["auprc"],
                             "lora_auroc": lora[0], "lora_auprc": lora[1],
                             "full_auroc": full[0], "full_auprc": full[1]})
    df = pd.DataFrame(rows)
    if df.empty:
        print("NO_DATA: full probe / LoRA fold0 test metadata not yet available")
        json.dump({"status": "no_data"}, open(f"{args.out}/r3_verdict.json", "w"))
        return
    df.to_csv(f"{args.out}/r3_pertask.tsv", sep="\t", index=False)
    for metric in ("auroc", "auprc"):
        df[f"full_minus_bce_{metric}"] = df[f"full_{metric}"] - df[f"bce_{metric}"]
        df[f"lora_minus_bce_{metric}"] = df[f"lora_{metric}"] - df[f"bce_{metric}"]
        df[f"full_minus_lora_{metric}"] = df[f"full_{metric}"] - df[f"lora_{metric}"]

    rng = np.random.default_rng(args.seed)
    summary = {"n_rows": len(df), "n_exps": df.experiment.nunique(), "seeds": seeds, "by_tier": {}}
    for tier, g in df.groupby("tier"):
        t = {"n": len(g)}
        for metric in ("auroc", "auprc"):
            for cmp in ("full_minus_bce", "lora_minus_bce", "full_minus_lora"):
                v = g[f"{cmp}_{metric}"].to_numpy()
                # average over seeds per task then bootstrap over tasks
                taskmeans = g.groupby(["experiment", "track"])[f"{cmp}_{metric}"].mean().to_numpy()
                boots = np.array([rng.choice(taskmeans, len(taskmeans), replace=True).mean() for _ in range(args.boot)])
                t[f"{cmp}_{metric}"] = {"mean": float(v.mean()), "taskmean": float(taskmeans.mean()),
                                        "ci95": [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))]}
        summary["by_tier"][tier] = t
    json.dump(summary, open(f"{args.out}/r3_verdict.json", "w"), indent=2)
    print(json.dumps(summary, indent=2))
    print("R3_VERDICT_DONE", args.out)


if __name__ == "__main__":
    main()