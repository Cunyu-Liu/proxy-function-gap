import argparse
import importlib.machinery
import json
import sys
import types
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import roc_auc_score

from e1_frozen_baselines import require_cuda
from e5_spidr_frozen_heads import sequences_from_inputs, summarize


MODELS = {
    "pen0": "NewRBPNet_7M_Penalty-0.0_20250107.pt",
    "pen10": "NewRBPNet_7M_Penalty-10.0_20250107.pt",
}


def load_parnet(code_root, weight_path, device):
    sys.modules["tensorflow"] = types.ModuleType("tensorflow")
    sys.modules["tensorflow"].__spec__ = importlib.machinery.ModuleSpec("tensorflow", loader=None)
    package = types.ModuleType("parnet")
    package.__path__ = [str(code_root / "parnet")]
    sys.modules["parnet"] = package
    import gin
    from parnet.utils import sequence_to_onehot

    gin.parse_config_file(str(code_root / "configs" / "config.gin"), skip_unknown=True)
    model = torch.load(weight_path, map_location=device, weights_only=False)
    model.eval()
    mapping = torch.load(code_root / "parnet" / "assets" / "ENCODE.idx2symbol-cell.pt", map_location="cpu", weights_only=False)
    task_map = {value: key for key, value in mapping.items()}
    return model, sequence_to_onehot, task_map


def score_model(model, onehot, task_index, seqs, device, batch=64):
    output = np.zeros(len(seqs), dtype=np.float32)
    with torch.no_grad():
        for start in range(0, len(seqs), batch):
            chunk = seqs[start : start + batch]
            x = torch.stack([onehot(sequence.replace("U", "T")) for sequence in chunk]).float().to(device)
            pred = model({"sequence": x})["total"][:, task_index, x.shape[-1] // 2]
            output[start : start + len(chunk)] = pred.cpu().numpy()
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--code-root", type=Path, required=True)
    parser.add_argument("--model-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    device, hardware = require_cuda()
    work = args.root / "e1_multiresbind_cross_cell_20261204"
    tiles = pd.read_csv(work / "tiles.tsv.gz", sep="\t")
    seqs, indices = sequences_from_inputs(work / "inputs.npy")
    rows = []
    for model_name, filename in MODELS.items():
        model, onehot, task_map = load_parnet(args.code_root, args.model_dir / filename, device)
        for rbp in ("DDX52", "LARP7", "SSB"):
            scores = {}
            for cell in ("HepG2", "K562"):
                task_index = task_map[(rbp, cell)]
                full = np.full(len(tiles), np.nan, dtype=np.float32)
                full[indices] = score_model(model, onehot, task_index, seqs, device)
                scores[f"parnet_{model_name}_{cell}"] = full
            np.savez_compressed(args.out / f"{rbp}_parnet_{model_name}.npz", **scores)
            with np.load(args.out / f"{rbp}.npz") as base:
                target, igg, empty, enrichment = base["target"], base["igg"], base["empty"], base["enrichment"]
                scores = {**scores, **{f"multiresbind_{cell}": base[cell] for cell in ("HepG2", "K562")}}
            rows.extend(summarize(args.out, tiles, indices, rbp, target, igg, empty, enrichment, scores))
            print("SCORED", model_name, rbp, flush=True)
        del model
        torch.cuda.empty_cache()
    pd.DataFrame(rows).to_csv(args.out / "parnet_summary.tsv", sep="\t", index=False)
    (args.out / "parnet_evaluation.json").write_text(json.dumps(dict(status="passed", tiles=len(tiles), valid_sequences=len(indices), models=list(MODELS), cuda=hardware), indent=2) + "\n")


if __name__ == "__main__":
    main()
