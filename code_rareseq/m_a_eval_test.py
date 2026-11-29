#!/usr/bin/env python3
"""Evaluate a saved M-A best.pt on the isolated test split (no retraining).
Used after validation-only rank/shrink selection to get the chosen config's test metrics.
CUDA required; per-task test AUROC/AUPRC + tier macro summary.
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
import torch

from e1_frozen_baselines import TaskLoader, rbp_of, load_tiers
from m_a_residual import Model, require_cuda


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", required=True, help="path to best.pt saved by m_a_residual.py --skip-test")
    ap.add_argument("--windows-dir", default="/root/rareseq/data/e0/windows")
    ap.add_argument("--neg-dir", default="/root/rareseq/data/e0/neg")
    ap.add_argument("--emb-dir", default="/root/rareseq/data/e0/emb")
    ap.add_argument("--positives-audit", default="/root/rareseq/data/e0/positives_audit.tsv")
    ap.add_argument("--split-clstr", default="/root/rareseq/data/e0/splits/clusters.id90.clstr")
    ap.add_argument("--exps-file", default="/root/rareseq/data/e0/main_exps.txt")
    ap.add_argument("--model", default="rnafm")
    ap.add_argument("--fold", type=int, default=0)
    ap.add_argument("--tracks", default="neg1c")
    ap.add_argument("--shuffle-rbp", action="store_true",
                    help="S2 permutation control: shuffle RBP->coefficient assignment; functional gain must vanish")
    ap.add_argument("--shuffle-seed", type=int, default=20261129)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    args.folds = str(args.fold)
    os.makedirs(args.out, exist_ok=True)
    dev = require_cuda()

    ck = torch.load(args.ckpt, map_location="cpu")
    rank = int(ck["rank"]); rbps = ck["rbps"]
    rbp_idx = {r: i for i, r in enumerate(rbps)}
    if args.shuffle_rbp:
        perm = np.random.default_rng(args.shuffle_seed).permutation(len(rbps))
        rbp_idx = {r: int(perm[i]) for r, i in rbp_idx.items()}
    dim = 640 if args.model == "rnafm" else 1280
    model = Model(dim, 256, rank, len(rbps)).to(dev)
    model.load_state_dict(ck["state_dict"])
    model.eval()

    loader = TaskLoader(args)
    tasks = list(loader.tasks())
    tiers = load_tiers(args.positives_audit)
    from sklearn.metrics import roc_auc_score, average_precision_score
    rows = []
    for ti, t in enumerate(tasks):
        ids, y = t["splits"][2]
        emb = loader.embeddings(t["experiment"], ids)
        r = np.full(len(ids), rbp_idx[rbp_of(t["experiment"])])
        xt = torch.from_numpy(emb)
        with torch.no_grad():
            z = torch.cat([model(xt[s:s + 8192].to(dev), torch.from_numpy(r[s:s + 8192]).to(dev)).cpu()
                           for s in range(0, len(xt), 8192)]).numpy()
        if len(np.unique(y)) < 2:
            continue
        rows.append({"experiment": t["experiment"], "rbp": rbp_of(t["experiment"]),
                     "tier": tiers[rbp_of(t["experiment"])], "track": t["track"], "fold": args.fold,
                     "auroc": roc_auc_score(y, z), "auprc": average_precision_score(y, z), "n_eval": len(y)})
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(args.out, "test_metrics.tsv"), sep="\t", index=False)
    summ = df.groupby(["track", "tier"])[["auroc", "auprc"]].mean().round(6)
    summ.to_csv(os.path.join(args.out, "test_summary.tsv"), sep="\t")
    json.dump({"ckpt": args.ckpt, "rank": rank, "shrink": ck.get("shrink"), "fold": args.fold,
               "best_epoch": ck.get("best_epoch"), "n_tasks": len(df),
               "shuffle_rbp": bool(args.shuffle_rbp), "shuffle_seed": args.shuffle_seed if args.shuffle_rbp else None},
              open(os.path.join(args.out, "eval_meta.json"), "w"), indent=2)
    print("M_A_EVAL_DONE\n" + summ.to_string(), flush=True)


if __name__ == "__main__":
    main()