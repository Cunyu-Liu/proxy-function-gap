"""Measure the CUDA operations used by a CAFA3 frozen-feature baseline combination."""
import argparse
import json
from pathlib import Path
import resource

import numpy as np
import torch
from torch.nn import functional as F

from cafa3_esmc_baselines import Cafa3Run


def main():
    root = Path("/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ontology", nargs="?", default="BPO")
    parser.add_argument("--data-dir", default=str(root/"external_benchmarks/cafa/cafa3_timeholdout_v1"))
    parser.add_argument("--emb-dir", default=str(root/"cafa3_timeholdout_esmc300m_p20_v1/embeddings"))
    parser.add_argument("--out", default="/home/ProxyFunctionGap/logs/cafa3_esmc300m_p20/resource_probe_out")
    parser.add_argument("--fold", type=int, default=0)
    parser.add_argument("--track", default="id50")
    args = parser.parse_args()
    args.batch, args.k = 512, 20
    Path(args.out).mkdir(parents=True, exist_ok=True)
    run = Cafa3Run(args, None, None)
    device = torch.device("cuda:0")
    x = torch.as_tensor(np.asarray(run.x["t0"][run.train_index], dtype=np.float32), device=device)
    n_active = int(run.active.sum())
    # The third seed is fitted with the first two heads still resident.
    heads = [torch.nn.Linear(960, n_active).to(device) for _ in range(3)]
    opt = torch.optim.AdamW(heads[-1].parameters(), lr=1e-3, weight_decay=1e-4)
    order = torch.randperm(len(x), device=device)[:args.batch]
    # y_train already uses local training-row order; the full label matrix remains on the host.
    y = torch.as_tensor(run.y_train[order.cpu().numpy()][:,run.active].toarray().astype(np.float32), device=device)
    loss = F.binary_cross_entropy_with_logits(heads[-1](x[order]), y)
    loss.backward()
    opt.step()
    norm = F.normalize(x, dim=1)
    (norm[:args.batch] @ norm.T).topk(args.k, dim=1)
    torch.cuda.synchronize()
    report = {"ontology":args.ontology,"fold":args.fold,"track":args.track,"n_train":len(x),
              "n_active":n_active,"n_labels":len(run.labels),"batch":args.batch,"device":torch.cuda.get_device_name(),
              "finite_loss":bool(torch.isfinite(loss).item()),
              "gpu_peak_mib":torch.cuda.max_memory_allocated()/1048576,
              "gpu_reserved_mib":torch.cuda.max_memory_reserved()/1048576,
              "total_peak_rss_gib":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1048576}
    if not report["finite_loss"]:
        raise RuntimeError("Nonfinite training batch")
    print(json.dumps(report), flush=True)
    (Path(args.out)/f"resource_probe_{args.ontology}.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
