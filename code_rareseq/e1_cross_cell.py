#!/usr/bin/env python3
"""E1 跨细胞系：源系 train/val，目标系同折 test；复用 frozen/kNN 实现。"""
import argparse
import os

from pathlib import Path

from e1_frozen_baselines import TaskLoader, read_exps, require_cuda, run_knn, run_modern
from e1_locked_logger import E1RunLogger as RunLogger
from log_run import sha256_file


class CrossCellLoader(TaskLoader):
    def cell_pairs(self):
        for source in read_exps(self.args.exps_file):
            rbp, cell = source.rsplit("_", 1)
            if cell not in ("K562", "HepG2"):
                raise ValueError(source)
            target = rbp + ("_HepG2" if cell == "K562" else "_K562")
            for src, dst in zip(super().tasks([source]), super().tasks([target]), strict=True):
                if (src["fold"], src["track"]) != (dst["fold"], dst["track"]):
                    raise ValueError(f"Unpaired tasks for {source} and {target}")
                yield src, dst

    def tasks(self):
        for src, dst in self.cell_pairs():
            source, target = src["experiment"], dst["experiment"]
            yield {**src, "experiment": f"{source}->{target}", "source_experiment": source,
                   "target_experiment": target, "eval_protocol": "cross_cell",
                   "splits": [*src["splits"][:2], dst["splits"][2]],
                   "fold_counts": [*src["fold_counts"][:2], dst["fold_counts"][2]]}

    def arrays(self, task):
        owners = [task["source_experiment"], task["source_experiment"], task["target_experiment"]]
        return [(ids, self.embeddings(owner, ids), y)
                for owner, (ids, y) in zip(owners, task["splits"])]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("command", choices=["modern", "knn"])
    ap.add_argument("--windows-dir", required=True)
    ap.add_argument("--neg-dir", required=True)
    ap.add_argument("--emb-dir", required=True)
    ap.add_argument("--positives-audit", required=True)
    ap.add_argument("--split-clstr", required=True)
    ap.add_argument("--exps-file", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--model", default="rnafm")
    ap.add_argument("--folds", default="0")
    ap.add_argument("--tracks", default="neg1c,neg2")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--loss", choices=["bce", "focal"], default="bce")
    ap.add_argument("--epochs", type=int, default=1000)
    ap.add_argument("--patience", type=int, default=20)
    ap.add_argument("--min-delta", type=float, default=1e-4)
    ap.add_argument("--batch", type=int, default=512)
    ap.add_argument("--lr", type=float, default=1e-3)
    ap.add_argument("--weight-decay", type=float, default=1e-4)
    ap.add_argument("--hidden", type=int, default=256)
    ap.add_argument("--dropout", type=float, default=0.1)
    ap.add_argument("--label-smoothing", type=float, default=0.02)
    ap.add_argument("--focal-gamma", type=float, default=2.0)
    ap.add_argument("--ks", default="5,10,20")
    ap.add_argument("--log", default="/root/rareseq/logs/experiments.jsonl")
    ap.add_argument("--data-version", default="e0-v1-id90-frozen")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    lg = RunLogger(args.log, stage="E1", kind=f"cross-cell-{args.command}")
    config = vars(args).copy()
    config["code_sha256"] = sha256_file(os.path.abspath(__file__))
    config["helper_sha256"] = sha256_file(str(Path(__file__).with_name("e1_frozen_baselines.py")))
    lg.start(config=config, seed=args.seed, data_version=args.data_version,
             inputs=[args.split_clstr, args.exps_file], code_version=config["code_sha256"])
    try:
        loader = CrossCellLoader(args)
        _, device_info = require_cuda()
        result = (run_modern(loader, args, lg, device_info) if args.command == "modern"
                  else run_knn(loader, args, device_info))
        lg.finish(metrics=result, outputs=[args.out])
    except Exception as exc:
        lg.finish(status="failed", notes=f"{type(exc).__name__}: {exc}", outputs=[args.out])
        raise
    print("CROSS_CELL_DONE", result, flush=True)


if __name__ == "__main__":
    main()
