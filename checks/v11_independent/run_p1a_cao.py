#!/usr/bin/env python3
"""P1a: Cao endogenous TE independent evaluation with the frozen 4-mer MLP ensemble.

Pre-registered in paper1_independent_cao_v1/protocol/p1a_cao_frozen_protocol.json (frozen
before any Cao scoring). Usage: python run_p1a_cao.py --pool pc3 [--cds-strip]
"""
import argparse
import gzip
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_independent_cao_v1")
PROTOCOL_PATH = ROOT / "protocol/p1a_cao_frozen_protocol.json"
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def kmer_features(sequence):
    values = np.zeros(259, dtype=np.float32)
    for index in range(len(sequence) - 3):
        code = 0
        for base in sequence[index:index + 4]:
            code = code * 4 + BASES[base]
        values[code] += 1
    values[:256] /= len(sequence) - 3
    values[256] = (sequence.count("G") + sequence.count("C")) / len(sequence)
    values[257] = float("ATG" in sequence)
    values[258] = max((len(part) for part in sequence.replace("A", " ").replace("C", " ").replace("G", " ").split()), default=0) / 50
    return values


def model_hash(model):
    digest = hashlib.sha256()
    digest.update(model.__class__.__name__.encode())
    state = hashlib.sha256()
    for name, tensor in sorted(model.state_dict().items()):
        value = tensor.detach().cpu()
        state.update(name.encode())
        state.update(str(value.dtype).encode())
        state.update(str(tuple(value.shape)).encode())
        state.update(value.numpy().tobytes())
    digest.update(state.hexdigest().encode())
    return digest.hexdigest()


def verify_protocol(protocol):
    digest = sha256(PROTOCOL_PATH)
    recorded = (ROOT / "protocol/p1a_protocol_sha256.txt")
    if recorded.exists():
        assert recorded.read_text().strip() == digest, "protocol hash changed after freezing"
    else:
        recorded.write_text(digest + "\n")
    for spec in protocol["model"]["checkpoints"]:
        assert sha256(spec["path"]) == spec["sha256"], f"checkpoint hash mismatch: {spec['path']}"


def cuda_predict(protocol, sequences, tag):
    os.environ["CUDA_VISIBLE_DEVICES"] = "0"
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    import torch
    from torch import nn
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA required")
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    torch.manual_seed(protocol["model"]["cuda"]["seed"])
    torch.cuda.manual_seed_all(protocol["model"]["cuda"]["seed"])
    device = torch.device("cuda:0")
    features = np.stack([kmer_features(s) for s in sequences])
    member_predictions = []
    reports = []
    for spec in protocol["model"]["checkpoints"]:
        checkpoint = torch.load(spec["path"], map_location="cpu", weights_only=False)
        if checkpoint["seed"] != spec["seed"]:
            raise ValueError("Checkpoint seed mismatch")

        class KmerRegressor(nn.Module):
            def __init__(self):
                super().__init__()
                self.layers = nn.Sequential(nn.Linear(259, 32), nn.ReLU(), nn.Linear(32, 1))

            def forward(self, x):
                return self.layers(x).squeeze(1)

        wrapped = KmerRegressor()
        wrapped.load_state_dict(checkpoint["model_state"])
        wrapped = wrapped.to(device=device, dtype=torch.float32).eval()
        if model_hash(wrapped) != spec["model_hash"]:
            raise ValueError("Frozen model hash mismatch")
        if any(not p.is_cuda for p in wrapped.parameters()):
            raise RuntimeError("CPU model fallback")
        x = torch.from_numpy(features).to(device=device, dtype=torch.float32)
        if x.device != device:
            raise RuntimeError("CPU input fallback")
        with torch.inference_mode():
            normalized = wrapped(x)
            if normalized.device != device:
                raise RuntimeError("CPU output fallback")
            output = normalized * checkpoint["scaler"]["scale"] + checkpoint["scaler"]["mean"]
            if output.device != device:
                raise RuntimeError("CPU scaler fallback")
            member_predictions.append(output.detach().cpu().numpy())
        torch.cuda.synchronize(device)
        reports.append({"seed": spec["seed"], "model_hash": spec["model_hash"],
                        "input_device": str(x.device), "output_device": str(output.device),
                        "item_forwards": len(sequences)})
    values = np.stack(member_predictions)
    gpu = {
        "tag": tag,
        "requested_device": "cuda:0",
        "actual_device": str(device),
        "gpu_name": torch.cuda.get_device_name(device),
        "torch_version": torch.__version__,
        "torch_cuda_version": torch.version.cuda,
        "dtype": "torch.float32",
        "deterministic_algorithms": True,
        "tf32": False,
        "cpu_fallback": False,
        "labels_read": False,
        "members": reports,
        "max_memory_allocated_bytes": torch.cuda.max_memory_allocated(device),
    }
    return values, gpu


def order_for_seed(n, seed):
    return np.random.default_rng(seed).permutation(n)


def oracle_index(labels, ids):
    return sorted(range(len(labels)), key=lambda i: (-labels[i], ids[i], i))[0]


def choose(order, scores, ids, cap=None):
    candidates = order if cap is None else order[:cap]
    return sorted(candidates, key=lambda i: (-scores[i], ids[i], int(i)))[0]


def run_proposals(labels, scores, ids, seeds, seed_offset=None, perms=None):
    """Paired BoN-16 vs Random proposals. The oracle is seed-independent (global argmax
    with the tie rule) and is computed once; per-seed permutations are precomputable."""
    n = len(labels)
    oracle_value = labels[oracle_index(labels, ids)]
    if perms is None:
        perms = []
        for seed in seeds:
            actual_seed = seed if seed_offset is None else [seed_offset[0], seed_offset[1], seed]
            perms.append(order_for_seed(n, actual_seed))
    records = []
    for order in perms:
        random_index = int(order[0])
        bon_index = choose(order, scores, ids, 16)
        random_regret = oracle_value - labels[random_index]
        bon_regret = oracle_value - labels[bon_index]
        records.append((random_regret, bon_regret, bon_regret - random_regret,
                        float(labels[random_index] == oracle_value), float(labels[bon_index] == oracle_value)))
    return np.asarray(records)


def metric_values(labels, scores):
    return np.asarray([stats.spearmanr(scores, labels).statistic,
                       stats.pearsonr(scores, labels).statistic,
                       np.mean(np.abs(scores - labels))])


def tail_recall_decile(labels, scores):
    n = len(labels)
    k = int(np.ceil(0.1 * n))
    proxy_top = set(np.argsort(-scores, kind="stable")[:k].tolist())
    true_top = set(np.argsort(-labels, kind="stable")[:k].tolist())
    return len(proxy_top & true_top) / k, k


def top1pct_recall(labels, scores):
    n = len(labels)
    k = max(1, int(np.ceil(0.01 * n)))
    proxy_top = set(np.argsort(-scores, kind="stable")[:k].tolist())
    true_top = set(np.argsort(-labels, kind="stable")[:k].tolist())
    return len(proxy_top & true_top) / k


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pool", required=True, choices=["pc3", "HEK_Andrev2015", "Muscle"])
    parser.add_argument("--cds-strip", action="store_true",
                        help="sensitivity: strip the last 15bp (CDS portion) before scoring")
    args = parser.parse_args()
    protocol = json.loads(PROTOCOL_PATH.read_text())
    verify_protocol(protocol)
    tag = f"{args.pool}{'_cdsstrip' if args.cds_strip else ''}"
    run_dir = ROOT / f"results/{tag}"
    run_dir.mkdir(parents=True, exist_ok=True)

    pool_path = ROOT / f"protocol/cao_{args.pool}_eligible.tsv.gz"
    frame = pd.read_csv(pool_path, sep="\t")
    if args.cds_strip:
        frame["sequence"] = frame["sequence"].astype(str).str[:-15]
        frame = frame.loc[frame["sequence"].str.len() >= 30].reset_index(drop=True)
    sequences = frame["sequence"].astype(str).tolist()
    labels = frame["endpoint_te"].to_numpy(dtype=float)
    ids = frame["transcript_id"].astype(str).tolist()
    genes = frame["gene_symbol"].astype(str).tolist()
    print(f"[{tag}] constructs={len(frame)} genes={len(set(genes))}", flush=True)

    member_values, gpu = cuda_predict(protocol, sequences, tag)
    scores = member_values.mean(axis=0)
    member_std = member_values.std(axis=0, ddof=1)
    dump_json(gpu, run_dir / "cuda_inference.json")
    pred = frame[["transcript_id", "gene_symbol", "sequence", "endpoint_te"]].copy()
    pred["prediction"] = scores
    pred["member_std"] = member_std
    for index, spec in enumerate(protocol["model"]["checkpoints"]):
        pred[f"member_{spec['seed']}"] = member_values[index]
    pred.to_csv(run_dir / "predictions.tsv", sep="\t", index=False, float_format="%.17g")

    seeds = list(range(20261129, 20261329))
    base_perms = [order_for_seed(len(labels), seed) for seed in seeds]
    base = run_proposals(labels, scores, ids, seeds, perms=base_perms)
    pd.DataFrame({"algorithm_seed": seeds, "random_regret": base[:, 0], "bon_regret": base[:, 1],
                  "delta": base[:, 2], "random_oracle_coverage": base[:, 3],
                  "bon_oracle_coverage": base[:, 4]}).to_csv(
        run_dir / "per_seed.tsv", sep="\t", index=False, float_format="%.17g")

    gene_list = sorted(set(genes))
    gene_rows = [np.asarray([i for i, g in enumerate(genes) if g == gene], dtype=int) for gene in gene_list]
    rng = np.random.default_rng(20261130)
    replicates = 10000
    bootstrap = np.empty((replicates, 8), dtype=float)
    for b in range(replicates):
        sampled = rng.integers(0, len(gene_list), size=len(gene_list))
        indices = np.concatenate([gene_rows[i] for i in sampled])
        b_labels = labels[indices]
        b_scores = scores[indices]
        b_ids = [f"{ids[i]}#{rank}" for rank, i in enumerate(indices)]
        proposals = run_proposals(b_labels, b_scores, b_ids, seeds, (20261131, b))
        bootstrap[b, 0] = proposals[:, 2].mean()
        bootstrap[b, 1:4] = metric_values(b_labels, b_scores)
        bootstrap[b, 4:] = proposals[:, [0, 1, 3, 4]].mean(axis=0)
        if (b + 1) % 1000 == 0:
            print(f"[{tag}] bootstrap {b + 1}/{replicates}", flush=True)
    np.save(run_dir / "bootstrap_replicates.npy", bootstrap)

    def interval(column):
        return [float(x) for x in np.percentile(bootstrap[:, column], [2.5, 97.5])]

    delta = bootstrap[:, 0]
    p_value = min(1.0, 2 * min(((delta >= 0).sum() + 1) / 10001, ((delta <= 0).sum() + 1) / 10001))
    ci = interval(0)
    base_metrics = metric_values(labels, scores)
    recall_decile, k_decile = tail_recall_decile(labels, scores)
    random_regret_mean = float(base[:, 0].mean())
    bon_regret_mean = float(base[:, 1].mean())
    relative_reduction = 100.0 * (random_regret_mean - bon_regret_mean) / random_regret_mean if random_regret_mean > 0 else None
    success_rule = protocol["primary"]["success_rule"]
    min_magnitude = protocol["primary"]["success_rule"]
    summary = {
        "analysis_id": protocol["analysis_id"],
        "tag": tag,
        "pool": args.pool,
        "cds_stripped": bool(args.cds_strip),
        "evidence_boundary": protocol["evidence_boundary"],
        "endpoint": protocol["source"]["endpoint"],
        "constructs": len(frame),
        "gene_clusters": len(gene_list),
        "unique_sequences": int(frame["sequence"].nunique()),
        "algorithm_seeds": len(seeds),
        "bootstrap_replicates": replicates,
        "primary": {
            "bon_minus_random_regret": float(base[:, 2].mean()),
            "random_regret_mean": random_regret_mean,
            "bon_regret_mean": bon_regret_mean,
            "relative_regret_reduction_pct": relative_reduction,
            "ci95": ci,
            "p_two_sided_sign": float(p_value),
            "significant_benefit": bool(ci[1] < 0 and p_value < 0.05),
            "meets_preregistered_magnitude": bool(relative_reduction is not None and relative_reduction >= 10.0),
            "pre_registered_success_rule": success_rule,
            "pre_registered_min_magnitude_note": min_magnitude,
            "direction": "BoN favored" if base[:, 2].mean() < 0 else "Random favored" if base[:, 2].mean() > 0 else "Tie",
        },
        "secondary": {
            "spearman": {"value": float(base_metrics[0]), "ci95": interval(1)},
            "pearson": {"value": float(base_metrics[1]), "ci95": interval(2)},
            "mae": {"value": float(base_metrics[2]), "ci95": interval(3)},
            "random_top1_regret": {"value": random_regret_mean, "ci95": interval(4)},
            "bon_top1_regret": {"value": bon_regret_mean, "ci95": interval(5)},
            "random_oracle_coverage": {"value": float(base[:, 3].mean()), "ci95": interval(6)},
            "bon_oracle_coverage": {"value": float(base[:, 4].mean()), "ci95": interval(7)},
        },
        "unified_tail_diagnostic": {
            "tail_recall_decile": recall_decile,
            "k_decile": k_decile,
            "global_spearman": float(base_metrics[0]),
            "top1pct_recall": top1pct_recall(labels, scores),
            "member_std_mean": float(member_std.mean()),
        },
        "statistical_compute": "CPU only; CUDA was used exclusively for frozen model inference",
        "outer_tuning": False,
        "negative_results_retained": True,
    }
    dump_json(summary, run_dir / "summary.json")
    print(json.dumps({"tag": tag, "primary": summary["primary"]}, indent=1), flush=True)


if __name__ == "__main__":
    sys.exit(main())
