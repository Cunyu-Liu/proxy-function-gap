#!/usr/bin/env python3
"""HEK N50 v3 verification round 3: independent paths.

- CNN / ceiling re-inference from saved state_dict on GPU (bitwise equality required);
- one-hot / k-mer / ensemble recomputed from saved weights and z-stats;
- frozen proxy re-score of the original 1024 v2 sequences at batch 256 (independent
  batch path) vs stored v1 proxy_mean and vs v3 scores (tolerance 1e-4);
- surface labels re-derived from the raw file for 1000 random rows;
- tie ceiling via value_counts, oracle-B via vectorized max;
- third cluster-bootstrap seed 20261264.
"""
import gzip
import hashlib
import importlib.util
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_hek_n50_v3"
SRC = TEAMS / "paper1_v3_strict_h1_retry1"
REPO = Path("/home/proxy-function-gap")
SEEDS = list(range(20261129, 20261329))
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
SEED_SPLIT = 20261252


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def order_for_seed(n, seed):
    return np.random.default_rng(seed).permutation(n)


def oracle_index(labels, ids):
    return sorted(range(len(labels)), key=lambda i: (-labels[i], ids[i], i))[0]


def choose(order, scores, ids, cap=16):
    return sorted(order[:cap], key=lambda i: (-scores[i], ids[i], int(i)))[0]


def selected_regrets(labels, scores, ids, perms, cap=16):
    oracle_value = labels[oracle_index(labels, ids)]
    regrets = np.empty(len(perms))
    for k, order in enumerate(perms):
        index = int(order[0]) if scores is None else choose(order, scores, ids, cap)
        regrets[k] = oracle_value - labels[index]
    return regrets


def onehot_features(sequence, maxlen=50):
    values = np.zeros(4 * maxlen, dtype=np.float32)
    for j, ch in enumerate(sequence):
        values[j * 4 + BASES[ch]] = 1.0
    return values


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
    values[258] = max((len(p) for p in sequence.replace("A", " ").replace("C", " ").replace("G", " ").split()), default=0) / 50
    return values


def make_small_cnn():
    import torch
    from torch import nn

    class SmallCNN(nn.Module):
        def __init__(self):
            super().__init__()
            self.conv1 = nn.Conv1d(4, 32, kernel_size=5, padding=2)
            self.conv2 = nn.Conv1d(32, 32, kernel_size=3, padding=1)
            self.act = nn.GELU()
            self.head = nn.Linear(32, 1)

        def forward(self, x):
            h = nn.functional.one_hot(x, num_classes=4).float().transpose(1, 2)
            h = self.act(self.conv1(h))
            h = self.act(self.conv2(h))
            h = h.mean(dim=2)
            return self.head(h).squeeze(-1)

    return SmallCNN


def cnn_reinfer(tokens, tag, device):
    import torch
    SmallCNN = make_small_cnn()
    members = []
    for seed in (11, 23, 37):
        ck = torch.load(ROOT / "models" / f"{tag}_seed_{seed}.pt", map_location="cpu", weights_only=False)
        model = SmallCNN()
        model.load_state_dict(ck["state_dict"])
        model.to(device).eval()
        chunks = []
        with torch.inference_mode():
            for start in range(0, len(tokens), 512):
                chunks.append(model(torch.from_numpy(tokens[start:start + 512]).to(device)).detach().cpu().numpy())
        members.append(np.concatenate(chunks) * ck["y_std"] + ck["y_mean"])
        del model
    return np.stack(members).mean(axis=0)


def main():
    t0 = time.time()
    protocol_path = REPO / "checks/v11_methods/hek_n50_v3_frozen_protocol.json"
    protocol = json.loads(protocol_path.read_text())
    digest = sha256(protocol_path)
    assert digest == (ROOT / "protocol/hek_n50_v3_protocol_sha256.txt").read_text().strip()
    summary = json.loads((ROOT / "results/summary.json").read_text())
    assert summary["protocol_sha256"] == digest
    run_dir = ROOT / "results"
    report = {"round": 3, "protocol_sha256": digest, "checks": {}}

    os.environ["CUDA_VISIBLE_DEVICES"] = "0"
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    import torch
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    device = torch.device("cuda:0")
    assert torch.cuda.is_available(), "true CUDA required"

    surface = pd.read_csv(ROOT / "surface/labels.tsv.gz", sep="\t", float_precision="round_trip")
    scores = pd.read_csv(run_dir / "all_scores.tsv.gz", sep="\t", float_precision="round_trip")
    seqs = surface["utr50"].tolist()
    tokens = np.asarray([[BASES[c] for c in s] for s in seqs], dtype=np.int64)

    # ---- CNN / ceiling re-inference (float32 bitwise; CSV round-trip is sub-ulp) ----
    cnn_report = {}
    test_mask_cnn = scores["split"].eq("test").to_numpy()
    test_labels_cnn = scores["label"].to_numpy(dtype=float)[test_mask_cnn]
    test_ids_cnn = [scores["id"].iloc[i] for i in np.flatnonzero(test_mask_cnn)]
    test_perms_cnn = [order_for_seed(len(test_labels_cnn), s) for s in SEEDS]
    ref_regrets_cnn = np.load(run_dir / "test_arm_regrets.npz")
    for tag, col in [("cnn_trainonly", "cnn_trainonly"), ("ceiling_cnn", "ceiling_cnn_trainplusdev")]:
        sc = cnn_reinfer(tokens, tag, device)
        ref = scores[col].to_numpy()
        diff = float(np.max(np.abs(sc.astype(np.float64) - ref)))
        bitwise_f32 = bool(np.array_equal(sc.astype(np.float32), ref.astype(np.float32)))
        reg = selected_regrets(test_labels_cnn, sc[test_mask_cnn], test_ids_cnn, test_perms_cnn)
        reg_diff = float(np.max(np.abs(reg - ref_regrets_cnn[col])))
        cnn_report[col] = {"max_abs_diff_vs_csv": diff, "bitwise_equal_float32": bitwise_f32,
                           "per_seed_regret_max_diff": reg_diff,
                           "pass": bool(bitwise_f32 and reg_diff == 0.0)}
    report["checks"]["cnn_gpu_reinference"] = cnn_report
    assert all(v["pass"] for v in cnn_report.values())
    print("CNN re-inference float32-bitwise pass", flush=True)

    # ---- one-hot / k-mer / ensemble from saved weights ----
    labels_all = scores["label"].to_numpy(dtype=float)
    train_mask = scores["split"].eq("train").to_numpy()
    oh = np.stack([onehot_features(s) for s in seqs])
    km = np.stack([kmer_features(s) for s in seqs])
    w_oh = np.load(ROOT / "models/onehot_ridge_weights.npy")
    w_km = np.load(ROOT / "models/kmer_ridge_weights.npy")
    oh_sc = oh @ w_oh
    km_sc = km @ w_km
    z = np.load(ROOT / "models/ensemble_zstats.npz")
    ens_sc = 0.5 * ((oh_sc - z["oh_mean"]) / z["oh_std"]) + 0.5 * ((scores["cnn_trainonly"].to_numpy() - z["cnn_mean"]) / z["cnn_std"])
    weight_report = {}
    for name, sc in [("onehot_ridge", oh_sc), ("kmer_ridge", km_sc), ("ensemble_fallback", ens_sc)]:
        diff = float(np.max(np.abs(sc - scores[name].to_numpy())))
        weight_report[name] = {"max_abs_diff": diff, "pass": bool(diff < 1e-6)}
    report["checks"]["weights_recompute"] = weight_report
    assert all(v["pass"] for v in weight_report.values())

    # ---- proxy re-score original 1024 at batch 256 ----
    spec = importlib.util.spec_from_file_location("proxy_function_gap.trainer.model",
                                                  REPO / "src/proxy_function_gap/trainer/model.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    old_records = {}
    for path in sorted((SRC / "n50_hek293t_r1/cnn_scores").glob("castillo_*.json")):
        for record in json.loads(path.read_text())["records"]:
            old_records[record["sequence_id"]] = (record["utr50"], float(record["proxy_mean"]))
    old_seqs = [v[0] for v in old_records.values()]
    members = []
    for member in protocol["frozen_proxy"]["members"]:
        ck = torch.load(member["checkpoint"], map_location="cpu", weights_only=False)
        model = module.FreshSampleCNN()
        model.load_state_dict(ck["model_state"])
        model.to(device).eval()
        preds = []
        with torch.inference_mode():
            for start in range(0, len(old_seqs), 256):
                batch = old_seqs[start:start + 256]
                x = np.zeros((len(batch), 4, 50), dtype=np.float32)
                for i, s in enumerate(batch):
                    for j, b in enumerate(s):
                        x[i, BASES[b], j] = 1.0
                out = model(torch.from_numpy(x).to(device)).detach().cpu().numpy()
                preds.append(out * float(ck["scaler"]["scale"]) + float(ck["scaler"]["mean"]))
        members.append(np.concatenate(preds))
        del model
    proxy_old = np.stack(members).mean(axis=0)
    ref_old = np.array([v[1] for v in old_records.values()])
    diff_v1 = float(np.max(np.abs(proxy_old - ref_old)))
    new_map = dict(zip(scores["id"], scores["blind_proxy"]))
    diff_v3 = max(abs(proxy_old[i] - new_map[sid]) for i, sid in enumerate(old_records))
    report["checks"]["proxy_batch256"] = {"max_abs_diff_vs_v1": diff_v1, "max_abs_diff_vs_v3": float(diff_v3),
                                         "tolerance": 1e-4, "pass": bool(diff_v1 <= 1e-4 and diff_v3 <= 1e-4)}
    assert report["checks"]["proxy_batch256"]["pass"]

    # ---- labels re-derived from raw file for 1000 random rows ----
    rng = np.random.default_rng(20261130)
    pick = set(rng.choice(len(surface), size=1000, replace=False).tolist())
    pick_seqs = {seqs[i]: i for i in pick}
    found = {}
    with gzip.open(protocol["data"]["raw_file"], "rt", newline="") as handle:
        import csv
        for row in csv.DictReader(handle):
            s = row["UTR"]
            if s in pick_seqs:
                found[s] = float(row["rl"])
    label_diffs = [abs(found[s] - float(surface.iloc[i]["measured_rl"])) for s, i in pick_seqs.items()]
    report["checks"]["labels_raw_rederive"] = {"n": len(found), "max_abs_diff": float(max(label_diffs)),
                                              "pass": bool(len(found) == 1000 and max(label_diffs) == 0.0)}
    assert report["checks"]["labels_raw_rederive"]["pass"]

    # ---- tie ceiling via value_counts; oracle-B vectorized ----
    test_mask = scores["split"].eq("test").to_numpy()
    test_labels = labels_all[test_mask]
    test_ids = [scores["id"].iloc[i] for i in np.flatnonzero(test_mask)]
    n = len(test_labels)
    k = max(3, int(np.ceil(0.1 * n)))
    vc = pd.Series(test_labels).value_counts().sort_index(ascending=False)
    cum = 0
    ceiling = None
    for value, count in vc.items():
        if cum + count >= k:
            need = k - cum
            ceiling = (cum + need * (need / count)) / k
            break
        cum += count
    ref_ceiling = summary["tie_aware_recall_ceiling_test"]
    perms = np.stack([order_for_seed(n, s) for s in SEEDS])
    oracle_value = test_labels[oracle_index(test_labels, test_ids)]
    budget_report = {}
    gate_arm = summary["gate"]["selected_arm"]
    rgs_sc = scores[gate_arm].to_numpy()[test_mask]
    test_perms = [order_for_seed(n, s) for s in SEEDS]
    random_regret = float(np.load(run_dir / "test_arm_regrets.npz")["random"].mean())
    for cap in (1, 4, 16, 64):
        oracle_b = oracle_value - test_labels[perms[:, :cap]].max(axis=1)
        ref = summary["budget_sweep_descriptive"][str(cap)]
        diff = float(np.max(np.abs(oracle_b - np.full(len(SEEDS), ref["oracle_B_mean_regret"]))))
        sel = selected_regrets(test_labels, rgs_sc, test_ids, test_perms, cap=cap)
        budget_report[str(cap)] = {"oracle_mean_abs_diff_vs_summary_mean": diff,
                                   "rgs_mean_regret": float(sel.mean()),
                                   "rgs_mean_diff_vs_summary": float(abs(sel.mean() - ref["rgs_v3_mean_regret"])),
                                   "pass": bool(abs(sel.mean() - ref["rgs_v3_mean_regret"]) < 1e-9)}
    tie_pass = bool(abs(ceiling - ref_ceiling) < 1e-12)
    report["checks"]["tie_ceiling_value_counts"] = {"value": float(ceiling), "ref": ref_ceiling, "pass": tie_pass}
    report["checks"]["budget_vectorized"] = budget_report
    assert tie_pass and all(v["pass"] for v in budget_report.values())

    # ---- third cluster bootstrap seed ----
    test_clusters = scores["cluster"].to_numpy()[test_mask]
    cluster_list = sorted(set(test_clusters))
    cluster_rows = [np.asarray([i for i, c in enumerate(test_clusters) if c == cl], dtype=int) for cl in cluster_list]
    arm_cols = {"random": None, "blind_proxy": scores["blind_proxy"].to_numpy(),
                "onehot_ridge": scores["onehot_ridge"].to_numpy(), "kmer_ridge": scores["kmer_ridge"].to_numpy(),
                "cnn_trainonly": scores["cnn_trainonly"].to_numpy(),
                "ensemble_fallback": scores["ensemble_fallback"].to_numpy(),
                "ceiling_cnn_trainplusdev": scores["ceiling_cnn_trainplusdev"].to_numpy()}
    arm_cols["rgs_v3"] = arm_cols[gate_arm]
    rng = np.random.default_rng(20261264)
    replicates = 5000
    boot = {name: np.empty(replicates) for name in arm_cols}
    for b in range(replicates):
        sampled = rng.integers(0, len(cluster_list), size=len(cluster_list))
        indices = np.concatenate([cluster_rows[i] for i in sampled])
        b_labels = test_labels[indices]
        b_ids = [f"{test_ids[i]}#{rank}" for rank, i in enumerate(indices)]
        b_perms = [order_for_seed(len(b_labels), s) for s in SEEDS]
        for name, sc_full in arm_cols.items():
            sc = None if sc_full is None else sc_full[indices]
            boot[name][b] = selected_regrets(b_labels, sc, b_ids, b_perms).mean()
        if (b + 1) % 1000 == 0:
            print(f"R3 BOOT cluster {b + 1}/{replicates} elapsed={time.time() - t0:.1f}s", flush=True)
    np.savez(run_dir / "verify_round3_bootstrap_cluster.npz", **boot)

    def sign_p(values, replicates):
        return min(1.0, 2 * min(((values >= 0).sum() + 1) / (replicates + 1),
                                ((values <= 0).sum() + 1) / (replicates + 1)))

    agree = {}
    for name in arm_cols:
        if name == "random":
            continue
        dist = boot[name] - boot["random"]
        ci = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
        p = float(sign_p(dist, replicates))
        sig = bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)
        ref = summary["primary_cluster_bootstrap"]["contrasts"][f"{name}_minus_random"]
        agree[name] = {"r3_p": p, "main_p": ref["p"], "significance_agrees": bool(sig == ref["significant"])}
    rgs_sig = agree["rgs_v3"]["significance_agrees"]
    verdict_r3 = "success_repair" if (boot["rgs_v3"].mean() < boot["random"].mean() and
                                     (np.percentile(boot["rgs_v3"] - boot["random"], 97.5) < 0) and
                                     sign_p(boot["rgs_v3"] - boot["random"], replicates) < 0.05) else None
    report["checks"]["bootstrap_seed3"] = {"agree": agree,
                                           "pass": bool(all(a["significance_agrees"] for a in agree.values()))}
    report["pass"] = bool(all(c["pass"] for c in report["checks"].values() if isinstance(c, dict) and "pass" in c))
    report["elapsed_seconds"] = float(time.time() - t0)
    dump_json(report, run_dir / "verify_round3.json")
    print(json.dumps({"pass": report["pass"], "rgs_r3_p": agree["rgs_v3"]["r3_p"],
                      "main_p": agree["rgs_v3"]["main_p"]}, indent=1), flush=True)
    assert report["pass"]


if __name__ == "__main__":
    sys.exit(main())