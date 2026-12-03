"""Measure rank-16 RNA-FM training and compare activation recomputation on actual E1 rows."""

import argparse
import gc
import json
import tempfile
from contextlib import contextmanager, nullcontext
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import torch
from torch.nn import functional as F

from e1_finetune import (
    SequenceLoader,
    build_model,
    cached_tasks,
    checkpoint_lora_layers,
    encode,
    load_tokenizer,
    pooled_logits,
    require_cuda,
)
from e1_frozen_baselines import stable_seed


@contextmanager
def store_reference_activations(directory):
    # The reference keeps the ordinary, uncheckpointed gradient graph. Spill
    # each saved tensor separately so the comparison also fits in host RAM.
    with tempfile.TemporaryFile(dir=directory) as store:

        def pack(tensor):
            data = tensor.detach().contiguous().cpu().reshape(-1).view(torch.uint8).numpy()
            offset = store.seek(0, 2)
            data.tofile(store)
            return offset, data.size, tensor.shape, tensor.dtype, tensor.device

        def unpack(record):
            offset, size, shape, dtype, device = record
            store.seek(offset)
            data = np.fromfile(store, dtype=np.uint8, count=size)
            return torch.from_numpy(data).view(dtype).reshape(shape).to(device)

        with torch.autograd.graph.saved_tensors_hooks(pack, unpack):
            yield


def two_steps(cfg, task, seqs, labels, tok, fast, batch, recompute, device, trace):
    seed = stable_seed(1, task)
    torch.manual_seed(seed)
    model, head = build_model(cfg, cfg.model, device)
    if recompute:
        checkpoint_lora_layers(model)
    model.train()
    head.train()
    encoder = [p for p in model.parameters() if p.requires_grad]
    params = encoder + list(head.parameters())
    opt = torch.optim.AdamW(
        [{"params": encoder, "lr": cfg.encoder_lr}, {"params": head.parameters(), "lr": cfg.head_lr}],
        weight_decay=cfg.weight_decay,
    )
    rng = torch.Generator(device=device).manual_seed(seed)
    order = torch.randperm(len(labels), generator=rng, device=device)
    y = torch.from_numpy(labels.astype(np.float32)).to(device)
    evidence, losses = [], []
    for i in range(2):
        indices = order[i * batch : (i + 1) * batch]
        x = encode(tok, fast, [seqs[j] for j in indices.tolist()], device)
        logits = pooled_logits(model, head, x)
        target = y[indices] * (1 - cfg.label_smoothing) + 0.5 * cfg.label_smoothing
        loss = F.binary_cross_entropy_with_logits(logits, target)
        opt.zero_grad(set_to_none=True)
        loss.backward()
        norm = torch.nn.utils.clip_grad_norm_(params, 1.0)
        if not torch.isfinite(norm) or not torch.isfinite(loss) or any(p.grad is None for p in params):
            raise ValueError("Incomplete gradient or nonfinite training step")
        if trace:
            evidence.extend([logits.detach().cpu(), *[p.grad.detach().cpu() for p in params]])
        opt.step()
        if trace:
            evidence.extend([p.detach().cpu() for p in params])
        losses.append(loss.item())
    torch.cuda.synchronize()
    return {
        "status": "passed",
        "batch": batch,
        "checkpointing": recompute,
        "losses": losses,
        "peak_allocated_mib": torch.cuda.max_memory_allocated() / 2**20,
        "peak_reserved_mib": torch.cuda.max_memory_reserved() / 2**20,
    }, evidence


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--experiment", choices=["memory", "batch-parity"], default="memory")
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    cfg = SimpleNamespace(**json.loads(args.config.read_text())["args"])
    device, info = require_cuda()
    free, total = torch.cuda.mem_get_info()
    # A probe shares this device with actual training. Preserve 768 MiB outside our allocator.
    available = free - 768 * 2**20
    if available <= 0:
        raise RuntimeError("No available device memory for the probe")
    torch.cuda.set_per_process_memory_fraction(available / total, device)
    loader = SequenceLoader(cfg)
    task = next(
        t for t in cached_tasks(loader, cfg) if t["experiment"] == "AGGF1_K562" and t["track"] == "neg2"
    )
    (_, seqs, y), _ = loader.arrays(task)
    tok, fast, _ = load_tokenizer(cfg.model)
    report = dict(
        cuda=info,
        source=task["experiment"],
        fold=task["fold"],
        track=task["track"],
        available_allocator_mib=available / 2**20,
        runs=[],
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    standard = None
    full_parity = args.experiment == "batch-parity"
    runs = [(cfg.batch, False), (cfg.batch, True)]
    if not full_parity:
        runs = [(32, False), (32, True)] + runs
    for batch, ckpt in runs:
        gc.collect()
        torch.cuda.empty_cache()
        torch.cuda.reset_peak_memory_stats()
        try:
            offload = full_parity and not ckpt
            # Spill reference activations to a temporary file. Both branches run
            # CUDA forward and backward at the original full batch size.
            with store_reference_activations(args.out.parent) if offload else nullcontext():
                run, traced = two_steps(
                    cfg, task, seqs, y, tok, fast, batch, ckpt, device, full_parity or batch == 32
                )
            run["reference_activation_storage"] = "temporary_file" if offload else "cuda"
        except torch.OutOfMemoryError:
            run = {
                "status": "allocator_oom",
                "batch": batch,
                "checkpointing": ckpt,
                "peak_reserved_mib": torch.cuda.max_memory_reserved() / 2**20,
            }
            traced = []
        report["runs"].append(run)
        if (full_parity or batch == 32) and not ckpt:
            standard = traced
        elif (full_parity or batch == 32) and standard and traced:
            if len(standard) != len(traced):
                raise ValueError("Checkpoint comparison has different trainable parameters")
            report["parity"] = {
                "tensors": len(traced),
                "exact": all(torch.equal(a, b) for a, b in zip(standard, traced)),
                "max_absolute_error": max(
                    (a.float() - b.float()).abs().max().item() for a, b in zip(standard, traced)
                ),
            }
            del standard
        print(json.dumps(run), flush=True)
        args.out.write_text(json.dumps(report, indent=2) + "\n")
    if full_parity and not report.get("parity", {}).get("exact"):
        raise ValueError("Full-batch CUDA outputs, gradients and updates did not all match")


if __name__ == "__main__":
    main()
