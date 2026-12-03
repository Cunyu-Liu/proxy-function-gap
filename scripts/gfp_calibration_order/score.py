"""Score the predeclared GFP pressure bridge on CUDA, without reading test labels."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from evaluate import CACHE, GFP, OUT as OUTPUT

PROJECT = Path("/home/proxy-function-gap")
sys.path.insert(0, str(PROJECT / "checks/scenario_gfp_v1"))
from train_and_freeze import SmallCNN


def tokens(seqs):
    array = np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8).reshape(len(seqs), len(seqs[0]))
    alphabet = np.full(256, -1, dtype=np.int64)
    alphabet[list(b"ACDEFGHIKLMNPQRSTVWY")] = range(20)
    indices = alphabet[array]
    assert indices.min() >= 0
    return torch.from_numpy(indices).cuda()


def onehot(indices, dtype):
    return torch.nn.functional.one_hot(indices, 20).to(dtype)


def cnn(indices):
    members = []
    for seed in (11, 23, 37, 51, 73):
        path = GFP / "training/cnn_c32_k9_lr0.001_wd0.001_do0.1" / f"seed_{seed}/best.pt"
        ck = torch.load(path, weights_only=True, map_location="cuda")
        model = SmallCNN(ck["channels"], ck["kernel_size"], ck["dropout"]).cuda().eval()
        model.load_state_dict(ck["state_dict"])
        with torch.inference_mode():
            batches = [model(onehot(batch, torch.float32)).cpu().numpy() for batch in indices.split(256)]
        members.append(np.concatenate(batches) * ck["label_std"] + ck["label_mean"])
    return np.mean(members, axis=0)


def ridge(train, indices):
    x = onehot(tokens(train.mutated_sequence.tolist()), torch.float64).flatten(1)
    y = torch.tensor(train.DMS_score.to_numpy(), dtype=torch.float64, device="cuda")
    gram = x.T @ x
    gram.diagonal().add_(0.1)
    rhs = x.T @ y
    weights = torch.linalg.solve(gram, rhs)
    residual = ((gram @ weights - rhs).norm() / rhs.norm()).item()
    assert residual < 1e-10
    return torch.cat([onehot(batch, torch.float64).flatten(1) @ weights for batch in indices.split(256)]).cpu().numpy()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("arm", choices=["cnn", "ridge"])
    arm = parser.parse_args().arm
    OUTPUT.mkdir(parents=True, exist_ok=True)
    assert torch.cuda.is_available(), "CUDA required"
    torch.backends.cudnn.benchmark = False
    torch.backends.cudnn.deterministic = True
    low = pd.read_csv(GFP / "learner/low_order_labeled.csv")
    train, dev = low.query("role == 'train'"), low.query("role == 'dev'")
    mid = pd.read_csv(GFP / "evaluator/pressure_excluded_manifest.csv")
    sequences = pd.read_csv(GFP / "raw/GFP_AEQVI_Sarkisyan_2016.csv", usecols=["mutant", "mutated_sequence"])
    mid = mid.merge(sequences.rename(columns={"mutant": "variant_id"}), validate="one_to_one", on="variant_id")
    high = pd.read_csv(GFP / "learner/high_order_sequences.csv")
    assert mid.order.value_counts().to_dict() == {3: 12336, 4: 9387}
    assert len(train) == 7046 and len(dev) == 1410 and len(high) == 16000
    used = set(low.mutated_sequence) | set(high.mutated_sequence)
    assert len(set(mid.mutated_sequence) & used) == 0 and mid.mutated_sequence.is_unique
    fields = pd.concat([dev, mid], ignore_index=True)
    idx = tokens(fields.mutated_sequence.tolist())
    scores = cnn(idx) if arm == "cnn" else ridge(train, idx)
    assert np.isfinite(scores).all()
    with np.load(CACHE) as z:
        mask = z["split"] == "dev"
        assert np.array_equal(z["id"][mask], dev.variant_id.to_numpy())
        expected = z["proxy" if arm == "cnn" else "ridge"][mask]
    diff = float(np.max(np.abs(scores[:len(dev)] - expected)))
    print(json.dumps({"arm":arm, "device":torch.cuda.get_device_name(), "dev_max_abs":diff}), flush=True)
    assert diff <= (1e-4 if arm == "cnn" else 1e-7), "Frozen dev reconstruction failed"
    np.savez_compressed(OUTPUT / f"{arm}.npz", variant_id=mid.variant_id.to_numpy(dtype=str),
                        order=mid.order.to_numpy(), score=scores[len(dev):])
    audit = dict(arm=arm, dev_max_abs=diff, calibration_rows=len(mid), seed_models=5 if arm=="cnn" else 1,
                 gpu=torch.cuda.get_device_name(), cuda=torch.version.cuda, torch=torch.__version__,
                 gpu_peak_allocated_bytes=torch.cuda.max_memory_allocated(), cross_role_sequence_overlap=0)
    (OUTPUT / f"{arm}_audit.json").write_text(json.dumps(audit, indent=2)+"\n")


if __name__ == "__main__":
    main()
