#!/usr/bin/env python3
"""M-A Stage 2: shared proxy + low-rank functional residual (mechanism-driven, strict3train).

z_r(x) = g(h(x)) + a_r^T U h(x)
  g: shared proxy MLP; U: shared low-rank directions; a_r: per-RBP coefficients (shrunk).
Motivated by P0 (proxy!=function); differs from failed M1 by mechanism evidence + strict3train.
Validation-only rank/shrinkage selection; test isolated. CUDA required.
"""
import argparse
import json
import os
import time

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F

from e1_frozen_baselines import TaskLoader, read_exps, rbp_of, load_tiers, metrics
from e1_locked_logger import E1RunLogger
from log_run import sha256_file

_LG = None


def require_cuda():
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA required; CPU fallback forbidden")
    dev = torch.device("cuda:0")
    x = torch.tensor([1.25, -2.0], device=dev, requires_grad=True)
    y = torch.tensor([2.0, 3.0], device=dev)
    p = x * y
    assert np.array_equal(p.detach().cpu().numpy(), np.array([2.5, -6.0], dtype=np.float32))
    p.sum().backward()
    assert torch.equal(x.grad, y)
    print("DEVICE_PROBE cuda:0 passed", flush=True)
    return dev


class Model(torch.nn.Module):
    def __init__(self, dim, hidden, rank, n_rbp):
        super().__init__()
        self.g = torch.nn.Sequential(torch.nn.Linear(dim, hidden), torch.nn.GELU(),
                                     torch.nn.Dropout(0.1), torch.nn.Linear(hidden, 1))
        self.U = torch.nn.Linear(dim, rank, bias=False)
        self.a = torch.nn.Embedding(n_rbp, rank)
        torch.nn.init.zeros_(self.a.weight)

    def forward(self, x, rbp):
        proxy = self.g(x).squeeze(-1)
        resid = (self.U(x) * self.a(rbp)).sum(-1)
        return proxy + resid


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--windows-dir", default="/root/rareseq/data/e0/windows")
    ap.add_argument("--neg-dir", default="/root/rareseq/data/e0/neg")
    ap.add_argument("--emb-dir", default="/root/rareseq/data/e0/emb")
    ap.add_argument("--positives-audit", default="/root/rareseq/data/e0/positives_audit.tsv")
    ap.add_argument("--split-clstr", default="/root/rareseq/data/e0/splits/clusters.id90.clstr")
    ap.add_argument("--exps-file", default="/root/rareseq/data/e0/main_exps.txt")
    ap.add_argument("--model", default="rnafm")
    ap.add_argument("--fold", type=int, default=0)
    ap.add_argument("--tracks", default="neg1c,neg2")
    ap.add_argument("--rank", type=int, default=8)
    ap.add_argument("--shrink", type=float, default=1.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--epochs", type=int, default=1000)
    ap.add_argument("--patience", type=int, default=20)
    ap.add_argument("--min-delta", type=float, default=1e-4)
    ap.add_argument("--batch", type=int, default=4096)
    ap.add_argument("--out", required=True)
    ap.add_argument("--skip-test", action="store_true")
    ap.add_argument("--log", default="/home/ProxyFunctionGap/logs/experiments.jsonl")
    args = ap.parse_args()
    args.folds = str(args.fold)
    os.makedirs(args.out, exist_ok=True)
    global _LG
    lg = E1RunLogger(args.log, "M_A", "functional-calibration")
    lg.start(config=vars(args), seed=args.seed, data_version="e0-v2-id90-strict3train-main",
             inputs=[args.windows_dir, args.neg_dir, args.emb_dir],
             code_version=sha256_file(os.path.abspath(__file__)))
    _LG = lg
    dev = require_cuda()
    torch.manual_seed(args.seed)
    np.random.seed(args.seed)

    loader = TaskLoader(args)
    tasks = list(loader.tasks())
    rbps = sorted({rbp_of(t["experiment"]) for t in tasks})
    rbp_idx = {r: i for i, r in enumerate(rbps)}
    tiers = load_tiers(args.positives_audit)
    dim = 640 if args.model == "rnafm" else 1280

    # load train/val arrays per task (mmap embeddings)
    def collect(split_idx):
        Xs, ys, rs, tids = [], [], [], []
        for ti, t in enumerate(tasks):
            ids, y = t["splits"][split_idx]
            emb = loader.embeddings(t["experiment"], ids)
            Xs.append(emb)
            ys.append(y)
            rs.append(np.full(len(ids), rbp_idx[rbp_of(t["experiment"])]))
            tids.append(np.full(len(ids), ti))
        return (np.concatenate(Xs), np.concatenate(ys), np.concatenate(rs), np.concatenate(tids))

    Xtr, ytr, rtr, tidtr = collect(0)
    Xva, yva, rva, tidva = collect(1)
    Xtr_t = torch.from_numpy(Xtr)  # CPU resident; batches moved to GPU (avoid OOM)
    ytr_t = torch.from_numpy(ytr.astype(np.float32))
    rtr_t = torch.from_numpy(rtr)
    Xva_t = torch.from_numpy(Xva)
    yva_np = yva.astype(np.float32)
    print(f"DATA train={len(Xtr)} val={len(Xva)} rbps={len(rbps)} dim={dim}", flush=True)

    model = Model(dim, 256, args.rank, len(rbps)).to(dev)
    opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-4)
    best_auc, best_state, best_epoch, stale = -1, None, 0, 0
    history = []
    gen = torch.Generator(device=dev).manual_seed(args.seed)
    for epoch in range(1, args.epochs + 1):
        model.train()
        order = torch.randperm(len(Xtr_t), device=dev, generator=gen).cpu()
        loss_sum = 0.0
        for s in range(0, len(order), args.batch):
            ii = order[s:s + args.batch]
            xb = Xtr_t[ii].to(dev); rb = rtr_t[ii].to(dev); yb = ytr_t[ii].to(dev)
            z = model(xb, rb)
            loss = F.binary_cross_entropy_with_logits(z, yb)
            loss = loss + args.shrink * model.a.weight.pow(2).mean()
            opt.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
            loss_sum += float(loss.detach()) * len(ii)
        model.eval()
        with torch.no_grad():
            zva = torch.cat([model(Xva_t[s:s + 8192].to(dev), torch.from_numpy(rva[s:s + 8192]).to(dev)).cpu()
                             for s in range(0, len(Xva_t), 8192)]).numpy()
        # tail pooled validation AUPRC (macro over tail tasks)
        va_auc = []
        for ti, t in enumerate(tasks):
            if tiers[rbp_of(t["experiment"])] != "tail":
                continue
            m = tidva == ti
            if m.sum() > 0 and len(np.unique(yva_np[m])) > 1:
                from sklearn.metrics import roc_auc_score, average_precision_score
                va_auc.append(average_precision_score(yva_np[m], zva[m]))
        val_metric = float(np.mean(va_auc)) if va_auc else 0.0
        history.append({"epoch": epoch, "train_loss": loss_sum / len(order), "val_tail_auprc": val_metric})
        if val_metric > best_auc + args.min_delta:
            best_auc, best_epoch, stale = val_metric, epoch, 0
            best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
        else:
            stale += 1
        if epoch % 10 == 0 or stale == 0:
            print(f"epoch={epoch} loss={loss_sum/len(order):.5f} val_tail_auprc={val_metric:.5f} best={best_epoch} stale={stale}", flush=True)
        if stale >= args.patience:
            break
    model.load_state_dict(best_state)
    model.eval()
    if args.skip_test:
        pd.DataFrame(history).to_csv(os.path.join(args.out, "history.tsv"), sep="\t", index=False)
        json.dump({"best_epoch": best_epoch, "stopped_epoch": epoch, "val_tail_auprc": best_auc, "rank": args.rank, "shrink": args.shrink, "n_train": len(Xtr)}, open(os.path.join(args.out, "train_metrics.json"), "w"), indent=2)
        torch.save({"state_dict": best_state, "rank": args.rank, "shrink": args.shrink, "seed": args.seed, "best_epoch": best_epoch, "rbps": rbps, "fold": args.fold}, os.path.join(args.out, "best.pt"))
        print(f"M_A_TRAIN_DONE best={best_epoch} stop={epoch} val_tail_auprc={best_auc:.5f} (skip-test)", flush=True)
        lg.finish(metrics={"best_epoch": best_epoch, "stopped_epoch": epoch, "val_tail_auprc": best_auc},
                  outputs=[args.out])
        return
    # per-task TEST evaluation (isolated; only after training/selection frozen)
    from sklearn.metrics import roc_auc_score, average_precision_score
    Xte, yte, rte, tidte = collect(2)
    Xte_t = torch.from_numpy(Xte)
    with torch.no_grad():
        zte = torch.cat([model(Xte_t[s:s + 8192].to(dev), torch.from_numpy(rte[s:s + 8192]).to(dev)).cpu()
                         for s in range(0, len(Xte_t), 8192)]).numpy()
    rows = []
    for ti, t in enumerate(tasks):
        m = tidte == ti
        if m.sum() == 0 or len(np.unique(yte[m])) < 2:
            continue
        rows.append({"experiment": t["experiment"], "rbp": rbp_of(t["experiment"]),
                     "tier": tiers[rbp_of(t["experiment"])], "track": t["track"], "fold": args.fold,
                     "auroc": roc_auc_score(yte[m], zte[m]), "auprc": average_precision_score(yte[m], zte[m]),
                     "n_eval": int(m.sum())})
    pd.DataFrame(rows).to_csv(os.path.join(args.out, "test_metrics.tsv"), sep="	", index=False)
    torch.save({"state_dict": best_state, "rank": args.rank, "shrink": args.shrink, "seed": args.seed,
                "best_epoch": best_epoch, "rbps": rbps, "fold": args.fold}, os.path.join(args.out, "best.pt"))
    pd.DataFrame(history).to_csv(os.path.join(args.out, "history.tsv"), sep="\t", index=False)
    json.dump({"best_epoch": best_epoch, "stopped_epoch": epoch, "val_tail_auprc": best_auc,
               "rank": args.rank, "shrink": args.shrink, "n_train": len(Xtr)},
              open(os.path.join(args.out, "train_metrics.json"), "w"), indent=2)
    print(f"M_A_TRAIN_DONE best={best_epoch} stop={epoch} val_tail_auprc={best_auc:.5f}", flush=True)
    lg.finish(metrics={"best_epoch": best_epoch, "stopped_epoch": epoch, "val_tail_auprc": best_auc,
                       "n_test_tasks": len(rows)}, outputs=[args.out])


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        if _LG is not None and _LG.rec is not None and _LG.rec.get("status") == "running":
            _LG.finish(status="failed", notes=f"{type(exc).__name__}: {exc}")
        raise