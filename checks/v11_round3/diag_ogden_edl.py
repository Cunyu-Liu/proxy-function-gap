#!/usr/bin/env python3
"""Diagnostic: Ogden EDL training trajectory (60 epochs, foreground)."""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from torch import nn
from torch.utils.data import DataLoader, TensorDataset

sys.path.insert(0, "/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_architecture_upgrade_v1/protocol")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
import run_architecture_upgrade as R  # noqa: E402

torch.backends.cudnn.deterministic = True
torch.backends.cudnn.benchmark = False

frame, tokens, mask = R.load_ogden()
labels = frame["endpoint_log2_tropism"].to_numpy(dtype=float)
train_idx = np.flatnonzero((frame["split"] == "train").to_numpy())
dev_idx = np.flatnonzero((frame["split"] == "dev").to_numpy())
y_mean, y_std = float(labels[train_idx].mean()), float(labels[train_idx].std())

torch.manual_seed(11)
np.random.seed(11)
model = R.build_model(20, tokens.shape[1], "edl").cuda()
opt = torch.optim.AdamW(model.parameters(), lr=0.001, weight_decay=0.0001)
gen = torch.Generator().manual_seed(11)
loader = DataLoader(
    TensorDataset(torch.from_numpy(tokens[train_idx]), torch.from_numpy(mask[train_idx]),
                  torch.from_numpy(((labels[train_idx] - y_mean) / y_std)).float()),
    batch_size=512, shuffle=True, generator=gen)
dev_t, dev_m = torch.from_numpy(tokens[dev_idx]).cuda(), torch.from_numpy(mask[dev_idx]).cuda()
dev_y = torch.from_numpy(((labels[dev_idx] - y_mean) / y_std)).float().cuda()

for epoch in range(1, 121):
    model.train()
    total = 0.0
    for bt, bm, by in loader:
        bt, bm, by = bt.cuda(), bm.cuda(), by.cuda()
        opt.zero_grad(set_to_none=True)
        out = model(bt, bm)
        g, nr, ar, br = out[:, 0], out[:, 1], out[:, 2], out[:, 3]
        nu = nn.functional.softplus(nr) + 1e-3
        al = nn.functional.softplus(ar) + 1 + 1e-3
        be = nn.functional.softplus(br) + 1e-3
        loss = R.nig_nll(g, nu, al, be, by)
        loss.backward()
        opt.step()
        total += float(loss) * len(by)
    model.eval()
    with torch.no_grad():
        chunks = []
        for start in range(0, len(dev_t), 512):
            chunks.append(model(dev_t[start:start + 512], dev_m[start:start + 512]))
        o = torch.cat(chunks)
        g, nr, ar, br = o[:, 0], o[:, 1], o[:, 2], o[:, 3]
        nu = nn.functional.softplus(nr) + 1e-3
        al = nn.functional.softplus(ar) + 1 + 1e-3
        be = nn.functional.softplus(br) + 1e-3
        dev_loss = float(R.nig_nll(g, nu, al, be, dev_y))
    if epoch % 10 == 0 or epoch <= 3:
        print(f"epoch {epoch}: train {total / len(train_idx):.6f} dev {dev_loss:.6f}", flush=True)
