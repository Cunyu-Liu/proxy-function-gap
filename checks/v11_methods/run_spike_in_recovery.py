#!/usr/bin/env python3
"""Spike-in signal recovery on four boundary surfaces (pre-registered diagnostic).

Protocol: checks/v11_methods/spike_in_recovery_frozen_protocol.json (SHA-256 frozen
BEFORE any donor/scoring/evaluation computation; digest recorded at
paper1_spike_in_recovery_v1/protocol/protocol_sha256.txt).

Injects measured top-effect source-family variants (real labels, disclosed non-blind)
into each boundary surface's frozen test pool; runs the frozen per-surface estimator
(BoN-16 + cluster bootstrap, fresh perms per replicate, surface tie caliber) on the
augmented pool; decomposes recovery into scoring / selection / evaluation stages and
issues pre-registered verdicts: intrinsic null (RC1) vs pipeline blind spot (RC7).
Diagnostic only: no headline backfill, no pipeline modification, no post-hoc tuning.

Commands:
  freeze                 fill input hashes (read-only) + record protocol digest
  audit                  input hashes + estimator selftest + frozen anchor reproduction
  donors --surface S     deterministic donor selection + label regimes + moments
  score --surface S      spike scoring (real CUDA where required) + identity re-score
  evaluate --surface S   augmented-pool evaluation + NC1 + sensitivity + verdict
  summarize              PC gate + aggregate summary.json (one-shot)
  verify-inputs          re-verify all input hashes (after run)

Surfaces: hek, cao_pc3, gse349290, rbm20_splice, pc1_tcell_r1, pc2_gba1.
"""
import argparse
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
ROOT = TEAMS / "paper1_spike_in_recovery_v1"
REPO = Path("/home/proxy-function-gap")
PROTO_REPO = REPO / "checks/v11_methods/spike_in_recovery_frozen_protocol.json"
PROTO_ROOT = ROOT / "protocol/spike_in_recovery_frozen_protocol.json"
SHA_RECORD = ROOT / "protocol/protocol_sha256.txt"
RES = ROOT / "results"

BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
AA = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INT = {a: i for i, a in enumerate(AA)}
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
ROUND = 9
MAX_LEN_CAO = 256
RBM20_OFFSET = 838
RBM20_DOMAIN_LEN = 107
RBM20_SALT = "20261201rbm20v2"

SURF_SEEDS = {
    "hek": list(range(20261129, 20262129)),
    "cao_pc3": list(range(20261129, 20262129)),
    "gse349290": list(range(20261129, 20262129)),
    "rbm20_splice": list(range(20261400, 20262400)),
    "pc1_tcell_r1": list(range(20261129, 20262129)),
    "pc2_gba1": list(range(20261130, 20262130)),
}
SURF_BOOT = {
    "hek": (20261262, 5000, "str"),
    "cao_pc3": (20261212, 10000, "str"),
    "gse349290": (20261241, 10000, "str"),
    "rbm20_splice": (20261201, 5000, "num"),
    "pc1_tcell_r1": (20261260, 5000, "str"),
    "pc2_gba1": (20261131, 5000, "num"),
}
ROUND9_SURFACES = {"gse349290", "rbm20_splice", "pc2_gba1"}
PRIMARY = {"hek": "cnn_trainonly", "cao_pc3": "transformer_edl", "gse349290": "frozen_mlp",
           "rbm20_splice": "esm", "pc1_tcell_r1": "blind_proxy", "pc2_gba1": "esm"}
NC_SURFACES = {"hek", "cao_pc3", "gse349290", "rbm20_splice"}
BOUNDARY = ["hek", "cao_pc3", "gse349290", "rbm20_splice"]
PCS = ["pc1_tcell_r1", "pc2_gba1"]
ALL_SURFACES = BOUNDARY + PCS
HEK_ARMS = ["blind_proxy", "onehot_ridge", "kmer_ridge", "cnn_trainonly",
            "ensemble_fallback", "ceiling_cnn_trainplusdev"]
NC_PERM_SEED = 20261204
S1_THRESHOLD = 0.80
S3_TOL = 0.05
PCT_LOW = 0.75
PCT_HIGH = 0.90
POWER_MIN = 30


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1, sort_keys=True) + "\n")


def load_protocol():
    protocol = json.loads(PROTO_REPO.read_text())
    assert PROTO_ROOT.exists(), "protocol copy missing in results dir; run freeze first"
    assert sha256(PROTO_REPO) == sha256(PROTO_ROOT), "protocol copies diverge"
    digest = sha256(PROTO_REPO)
    assert SHA_RECORD.exists(), "protocol freeze record missing; freeze BEFORE compute"
    assert SHA_RECORD.read_text().strip() == digest, "protocol changed after freeze"
    return protocol, digest


def input_files(protocol):
    return protocol["inputs_readonly"]["files"]


def verify_inputs(protocol, tag):
    manifest = {}
    for rel, expected in input_files(protocol).items():
        path = TEAMS / rel
        if isinstance(expected, dict):
            got = {name: sha256(path / name) for name in sorted(expected)}
            assert got == expected, f"dir hash mismatch: {rel}"
            manifest[rel] = got
        else:
            got = sha256(path)
            assert got == expected, f"input hash mismatch: {rel}"
            manifest[rel] = got
    dump_json(manifest, RES / f"input_manifest_{tag}.json")
    return manifest


# ---------------- vectorized tie-robust estimator (frozen GSE-v2 family) ----------------

def id_ranks(ids):
    return np.unique(np.asarray(ids, dtype=str), return_inverse=True)[1]


def select_batch(scores, irank, perms, cap=16):
    prefix = perms[:, :cap]
    keys = (prefix, irank[prefix], -scores[prefix])
    order = np.lexsort(keys, axis=1)
    return prefix[np.arange(len(perms)), order[:, 0]]


def oracle_row(labels, irank):
    return int(np.lexsort((np.arange(len(labels)), irank, -labels))[0])


def perms_matrix(n, seeds):
    return np.stack([np.random.default_rng(s).permutation(n) for s in seeds])


def cluster_index(clusters, numeric=False):
    vals = np.asarray(clusters)
    if numeric:
        cl_list = sorted(set(vals.tolist()))
    else:
        cl_list = sorted(set(vals.astype(str).tolist()))
    rows_map = {}
    for i, c in enumerate(vals.tolist()):
        rows_map.setdefault(c, []).append(i)
    rows = [np.asarray(rows_map[c], dtype=int) for c in cl_list]
    sizes = np.asarray([len(r) for r in rows], dtype=int)
    offsets = np.concatenate([[0], np.cumsum(sizes)[:-1]])
    flat = np.concatenate(rows)
    return cl_list, sizes, offsets, flat


def resample_indices(rng, sizes, offsets, flat):
    n_cl = len(sizes)
    sampled = rng.integers(0, n_cl, size=n_cl)
    sz = sizes[sampled]
    total = int(sz.sum())
    within = np.arange(total) - np.repeat(np.concatenate([[0], np.cumsum(sz)[:-1]]), sz)
    return flat[np.repeat(offsets[sampled], sz) + within]


def boot_id_ranks(ids, indices):
    b_ids = np.char.add(np.char.add(np.asarray(ids, dtype=str)[indices], "#"),
                        np.arange(len(indices)).astype(str))
    return np.unique(b_ids, return_inverse=True)[1]


def selection_selftest():
    rng = np.random.default_rng(20261201)
    for _ in range(200):
        n = int(rng.integers(20, 300))
        scores = np.round(rng.integers(0, 5, size=n).astype(float), 9)
        ids = [f"id{int(rng.integers(0, 30))}" for _ in range(n)]
        irank = id_ranks(ids)
        perms = np.stack([rng.permutation(n) for _ in range(7)])
        got = select_batch(scores, irank, perms)
        for k, order in enumerate(perms):
            want = sorted(order[:16].tolist(), key=lambda i: (-scores[i], ids[i], int(i)))[0]
            assert int(got[k]) == want, "lexsort selection != sorted-key"
    return "PASS (200 random tied cases, duplicate ids)"


def point_eval(labels, scores, irank, perms):
    """scores=None -> RandomN. Returns (mean_regret, per_seed, chosen)."""
    ov = float(labels.max())
    if scores is None:
        chosen = perms[:, 0]
    else:
        chosen = select_batch(scores, irank, perms)
    per_seed = ov - labels[chosen]
    return float(per_seed.mean()), per_seed, chosen


def run_bootstrap(labels, ids, clusters, arm_scores, seeds, boot_seed, replicates, numeric=False):
    """Frozen scheme: resample clusters, FRESH perms per replicate, '#rank' ids."""
    cl_list, sizes, offsets, flat = cluster_index(clusters, numeric)
    rng = np.random.default_rng(boot_seed)
    boot = {a: np.empty(replicates) for a in arm_scores}
    t0 = time.time()
    for b in range(replicates):
        idx = resample_indices(rng, sizes, offsets, flat)
        bl = labels[idx]
        birank = boot_id_ranks(ids, idx)
        bperms = perms_matrix(len(bl), seeds)
        bov = float(bl.max())
        for a, sc in arm_scores.items():
            if sc is None:
                boot[a][b] = float((bov - bl[bperms[:, 0]]).mean())
            else:
                boot[a][b] = float((bov - bl[select_batch(sc[idx], birank, bperms)]).mean())
        if (b + 1) % 1000 == 0:
            print(f"  boot {b + 1}/{replicates} elapsed={time.time() - t0:.0f}s", flush=True)
    return boot


def sign_p(values, replicates):
    return min(1.0, 2 * min(((values >= 0).sum() + 1) / (replicates + 1),
                            ((values <= 0).sum() + 1) / (replicates + 1)))


def contrast_from(regs, boot, a, b, replicates):
    point = float(regs[b] - regs[a])
    dist = boot[b] - boot[a]
    ci = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
    p = float(sign_p(dist, replicates))
    return {"delta": point, "ci95": ci, "p_two_sided_sign": p,
            "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}


def caliber(scores, surface):
    s = np.asarray(scores, dtype=float)
    return np.round(s, ROUND) if surface in ROUND9_SURFACES else s


def score_percentiles(spike_scores, pool_scores):
    pool = np.asarray(pool_scores, dtype=float)
    out = []
    for s in spike_scores:
        less = float((pool < s).sum())
        eq = float((pool == s).sum())
        out.append((less + 0.5 * eq) / len(pool))
    return np.asarray(out)


def degeneracy(scores):
    r9 = np.round(np.asarray(scores, dtype=float), 9)
    vals, counts = np.unique(r9, return_counts=True)
    return {"n_unique9": int(len(vals)), "max_tie_group9": int(counts.max()),
            "max_tie_frac9": float(counts.max() / len(r9)),
            "score_span": float(np.ptp(np.asarray(scores, dtype=float))),
            "degenerate": bool(counts.max() / len(r9) >= 0.5)}


def ridge_fit(features, labels, alpha):
    gram = features.T @ features + alpha * np.eye(features.shape[1])
    return np.linalg.solve(gram, features.T @ labels)


# ---------------- feature encoders (frozen definitions, verbatim) ----------------

def onehot50(sequence, maxlen=50):
    values = np.zeros(4 * maxlen, dtype=np.float32)
    for j, ch in enumerate(sequence):
        values[j * 4 + BASES[ch]] = 1.0
    return values


def kmer259_f32(sequence):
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


def kmer_k_f64(sequence, k):
    dim = 4 ** k
    values = np.zeros(dim + 3, dtype=np.float64)
    for index in range(len(sequence) - k + 1):
        code = 0
        for base in sequence[index:index + k]:
            code = code * 4 + BASES[base]
        values[code] += 1
    values[:dim] /= len(sequence) - k + 1
    values[dim] = (sequence.count("G") + sequence.count("C")) / len(sequence)
    values[dim + 1] = float("ATG" in sequence)
    values[dim + 2] = max((len(p) for p in sequence.replace("A", " ").replace("C", " ").replace("G", " ").split()), default=0) / 50
    return values


def encode_4xL(sequences):
    lens = [len(s) for s in sequences]
    assert len(set(lens)) == 1, "encode_4xL requires equal lengths"
    out = np.zeros((len(sequences), 4, lens[0]), dtype=np.float32)
    for i, seq in enumerate(sequences):
        assert set(seq) <= set(BASES)
        for j, b in enumerate(seq):
            out[i, BASES[b], j] = 1.0
    return out


def gpu_setup():
    os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    import torch
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA required; CPU fallback forbidden")
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    return torch, torch.device("cuda:0")


def hek_small_cnn(torch):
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

    return SmallCNN()


def gse_surface_cnn(torch, dropout):
    from torch import nn

    class SurfaceCNN(nn.Module):
        def __init__(self):
            super().__init__()
            self.features = nn.Sequential(
                nn.Conv1d(4, 32, kernel_size=9, padding=4), nn.ReLU(), nn.MaxPool1d(2),
                nn.Conv1d(32, 64, kernel_size=5, padding=2), nn.ReLU(), nn.MaxPool1d(2),
                nn.Conv1d(64, 64, kernel_size=3, padding=1), nn.ReLU(), nn.AdaptiveAvgPool1d(1))
            self.head = nn.Sequential(nn.Flatten(), nn.Linear(64, 32), nn.ReLU(),
                                      nn.Dropout(dropout), nn.Linear(32, 1))

        def forward(self, x):
            return self.head(self.features(x)).squeeze(1)

    return SurfaceCNN()


def kmer_regressor(torch):
    from torch import nn

    class KmerRegressor(nn.Module):
        def __init__(self):
            super().__init__()
            self.layers = nn.Sequential(nn.Linear(259, 32), nn.ReLU(), nn.Linear(32, 1))

        def forward(self, x):
            return self.layers(x).squeeze(1)

    return KmerRegressor()


def cao_transformer(torch, head, vocab=4, max_len=MAX_LEN_CAO):
    from torch import nn

    class Block(nn.Module):
        def __init__(self):
            super().__init__()
            self.layer = nn.TransformerEncoderLayer(d_model=128, nhead=4, dim_feedforward=256,
                                                    dropout=0.1, activation="gelu",
                                                    batch_first=True, norm_first=True)
            self.norm = nn.LayerNorm(128)

        def forward(self, x, key_padding_mask):
            return self.norm(self.layer(x, src_key_padding_mask=key_padding_mask))

    class Model(nn.Module):
        def __init__(self):
            super().__init__()
            self.embedding = nn.Embedding(vocab + 1, 128, padding_idx=vocab)
            self.position = nn.Embedding(max_len, 128)
            self.blocks = nn.ModuleList([Block() for _ in range(2)])
            self.head_kind = head
            if head == "mse":
                self.out = nn.Linear(128, 1)
            else:
                self.out = nn.Linear(128, 4)

        def forward(self, tokens, mask):
            positions = torch.arange(tokens.shape[1], device=tokens.device).unsqueeze(0).expand(tokens.shape[0], -1)
            x = self.embedding(tokens) + self.position(positions)
            key_padding = ~mask
            for block in self.blocks:
                x = block(x, key_padding)
            valid = mask.unsqueeze(-1).float()
            pooled = (x * valid).sum(1) / valid.sum(1).clamp(min=1.0)
            return self.out(pooled)

    return Model()


def load_fresh_sample_cnn():
    path = REPO / "src/proxy_function_gap/trainer/model.py"
    spec = importlib.util.spec_from_file_location("proxy_function_gap.trainer.model", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def tokens_for(seqs, length):
    tok = np.zeros((len(seqs), length), dtype=np.int64)
    mask = np.zeros((len(seqs), length), dtype=bool)
    for i, s in enumerate(seqs):
        enc = [BASES[b] for b in s[:length]]
        tok[i, :len(enc)] = enc
        mask[i, :len(enc)] = True
    return tok, mask# ---------------- frozen frames ----------------

def load_hek():
    scores = pd.read_csv(TEAMS / "paper1_hek_n50_v3/results/all_scores.tsv.gz",
                         sep="\t", float_precision="round_trip")
    labels = pd.read_csv(TEAMS / "paper1_hek_n50_v3/surface/labels.tsv.gz",
                         sep="\t", float_precision="round_trip")
    assert len(scores) == 65536 and len(labels) == 65536
    assert scores["id"].tolist() == labels["sequence_id"].tolist()
    assert scores["cluster"].tolist() == labels["pool_id"].tolist()
    assert float(np.max(np.abs(scores["label"].to_numpy() - labels["measured_rl"].to_numpy()))) == 0.0
    clusters_sorted = sorted(scores["cluster"].unique(),
                             key=lambda c: hashlib.sha256(f"20261252:{c}".encode()).hexdigest())
    train_c, dev_c = set(clusters_sorted[:8]), set(clusters_sorted[8:12])
    split = np.where(scores["cluster"].isin(train_c), "train",
                     np.where(scores["cluster"].isin(dev_c), "dev", "test"))
    assert (split == scores["split"].to_numpy()).all(), "HEK split recomputation mismatch"
    test = scores.loc[scores["split"] == "test"].reset_index(drop=True)
    seq_map = dict(zip(labels["sequence_id"], labels["utr50"]))
    td_seqs = set(labels.loc[labels["sequence_id"].isin(
        scores.loc[scores["split"] != "test", "id"]), "utr50"])
    return {
        "ids": test["id"].astype(str).tolist(),
        "labels": test["label"].to_numpy(dtype=float),
        "clusters": test["cluster"].astype(str).tolist(),
        "seqs": [seq_map[i] for i in test["id"]],
        "arm_scores": {a: test[a].to_numpy(dtype=float) for a in HEK_ARMS},
        "train_dev_seqs": td_seqs,
        "full_scores": scores,
    }


def load_cao():
    eligible = pd.read_csv(TEAMS / "paper1_independent_cao_v1/protocol/cao_pc3_eligible.tsv.gz",
                           sep="\t", float_precision="round_trip")
    pred = pd.read_csv(TEAMS / "paper1_independent_cao_v1/results/pc3/predictions.tsv",
                       sep="\t", float_precision="round_trip")
    merged = eligible.merge(pred, on="transcript_id", validate="one_to_one", suffixes=("", "_p"))
    genes_sorted = sorted(merged["gene_symbol"].unique(),
                          key=lambda g: hashlib.sha256(f"20261210:{g}".encode()).hexdigest())
    n_total = len(merged)
    train_target = int(round(n_total * 0.70))
    dev_target = int(round(n_total * 0.15))
    counts = {"train": 0, "dev": 0, "test": 0}
    split_map = {}
    gene_rows = merged.groupby("gene_symbol").size().to_dict()
    for gene in genes_sorted:
        size = gene_rows[gene]
        if counts["train"] < train_target:
            split_map[gene] = "train"; counts["train"] += size
        elif counts["dev"] < dev_target:
            split_map[gene] = "dev"; counts["dev"] += size
        else:
            split_map[gene] = "test"; counts["test"] += size
    merged["split"] = merged["gene_symbol"].map(split_map)
    test = merged.loc[merged["split"] == "test"].reset_index(drop=True)
    assert len(test) == 2138 and test["gene_symbol"].nunique() == 707, "Cao arch split anchors"
    tok, mask = tokens_for(merged["sequence"].astype(str).tolist(), MAX_LEN_CAO)
    td_seqs = set(merged.loc[merged["split"] != "test", "sequence"])
    return {
        "merged": merged, "tokens": tok, "mask": mask,
        "ids": test["transcript_id"].astype(str).tolist(),
        "labels": test["endpoint_te"].to_numpy(dtype=float),
        "clusters": test["gene_symbol"].astype(str).tolist(),
        "seqs": test["sequence"].astype(str).tolist(),
        "incumbent": test["prediction"].to_numpy(dtype=float),
        "test_idx": np.flatnonzero((merged["split"] == "test").to_numpy()),
        "train_dev_seqs": td_seqs,
    }


def load_gse():
    z = np.load(TEAMS / "paper1_gse349290_v2/results/scores_all.npz")
    frame = pd.read_csv(TEAMS / "paper1_gse349290_v2/derived/v2_frame.tsv.gz",
                        sep="\t", float_precision="round_trip")
    assert frame["construct_id"].tolist() == z["id"].tolist()
    assert frame["tile"].tolist() == z["tile"].tolist()
    assert frame["half"].tolist() == z["half"].tolist()
    assert np.array_equal(frame["endpoint_mrl"].to_numpy(), z["label"])
    test = z["half"] == "test"
    assert int(test.sum()) == 841
    tids = z["id"][test]
    assert len(set(z["tile"][test].tolist())) == 314
    dev_seqs = set(frame.loc[frame["half"] == "dev", "construct"])
    return {
        "z": z, "frame": frame, "test_mask": test,
        "ids": tids.tolist(),
        "labels": z["label"][test],
        "clusters": z["tile"][test].tolist(),
        "seqs": frame.loc[frame["half"] == "test", "construct"].tolist(),
        "arm_scores": {"frozen_mlp": z["s_frozen_raw"][test],
                       "kmer_ridge": z["s_ridge_raw"][test],
                       "cnn": z["s_cnn_raw"][test]},
        "train_dev_seqs": dev_seqs,
    }


def rbm20_ref():
    lines = (TEAMS / "paper1_rbm20_esm_v1/derived/raw/Q5T481.fasta").read_text().splitlines()
    ref = "".join(l.strip() for l in lines if l and not l.startswith(">"))
    assert len(ref) == 1227
    return ref


def load_rbm20():
    frame = pd.read_csv(TEAMS / "paper1_rbm20_esm_v1/derived/rbm20_splice_derived.tsv.gz",
                        sep="\t", float_precision="round_trip")
    assert len(frame) == 1867 and frame["pos"].nunique() == 103
    positions = sorted(frame["pos"].unique(),
                       key=lambda p: hashlib.sha256(f"{RBM20_SALT}:{p}".encode()).hexdigest())
    n = len(positions)
    train_p = set(positions[:int(round(n * 0.6))])
    dev_p = set(positions[int(round(n * 0.6)):int(round(n * 0.6)) + int(round(n * 0.2))])
    train_mask = frame["pos"].isin(train_p).to_numpy()
    dev_mask = frame["pos"].isin(dev_p).to_numpy()
    test_mask = ~(train_mask | dev_mask)
    assert int(train_mask.sum()) == 1092 and int(dev_mask.sum()) == 396 and int(test_mask.sum()) == 379
    union = pd.read_csv(TEAMS / "paper1_rbm20_esm_v1/derived/rbm20_union_sequences.tsv.gz", sep="\t")
    emb = np.load(TEAMS / "paper1_rbm20_esm_v1/results/embeddings_union.npz")
    assert np.array_equal(emb["hgvs"], union["hgvs"].to_numpy(dtype=str))
    umap = {h: i for i, h in enumerate(emb["hgvs"].tolist())}
    uidx = np.asarray([umap[h] for h in frame["hgvs"]], dtype=int)
    X_esm = emb["X_esm"][uidx].astype(np.float64)
    ref = rbm20_ref()
    dom_wt = ref[RBM20_OFFSET:RBM20_OFFSET + RBM20_DOMAIN_LEN]
    X_oh = np.zeros((len(frame), RBM20_DOMAIN_LEN * 20), dtype=np.float64)
    for i, r in enumerate(frame.itertuples()):
        lp = int(r.pos_local)
        s = dom_wt[:lp - 1] + r.alt + dom_wt[lp:]
        for j, ch in enumerate(s):
            X_oh[i, j * 20 + AA_TO_INT[ch]] = 1.0
    y = frame["score"].to_numpy(dtype=float)
    train_pos = frame.loc[train_mask, "pos"].tolist()

    def select_alpha(features, labels):
        rank = np.asarray([hashlib.sha256(f"{RBM20_SALT}_sub:{p}".encode()).hexdigest() for p in train_pos])
        order = np.argsort(rank, kind="stable")
        cut = int(0.8 * len(order))
        best_alpha, best_mse = None, float("inf")
        for alpha in ALPHAS:
            w = ridge_fit(features[order[:cut]], labels[order[:cut]], alpha)
            mse = float(np.mean((features[order[cut:]] @ w - labels[order[cut:]]) ** 2))
            if mse < best_mse:
                best_mse, best_alpha = mse, alpha
        return best_alpha, best_mse

    a_esm, mse_esm = select_alpha(X_esm[train_mask], y[train_mask])
    a_oh, mse_oh = select_alpha(X_oh[train_mask], y[train_mask])
    assert a_esm == 10.0 and a_oh == 0.1, f"RBM20 alpha mismatch {a_esm}/{a_oh}"
    w_esm = ridge_fit(X_esm[train_mask], y[train_mask], a_esm)
    w_oh = ridge_fit(X_oh[train_mask], y[train_mask], a_oh)
    frozen = np.load(TEAMS / "paper1_rbm20_splice_v2/results/splice_test_scores.npz")
    rec_esm = np.round(X_esm[test_mask] @ w_esm, ROUND)
    rec_oh = np.round(X_oh[test_mask] @ w_oh, ROUND)
    diff_esm = float(np.max(np.abs(rec_esm - frozen["s_esm"])))
    diff_oh = float(np.max(np.abs(rec_oh - frozen["s_onehot"])))
    assert diff_esm <= 1e-9 and diff_oh <= 1e-9, f"RBM20 ridge identity {diff_esm}/{diff_oh}"
    assert frozen["test_ids"].tolist() == frame.loc[test_mask, "hgvs"].tolist()
    assert np.array_equal(frozen["test_labels"], y[test_mask])
    return {
        "frame": frame, "test_mask": test_mask, "w_esm": w_esm, "w_oh": w_oh,
        "alphas": {"esm": a_esm, "onehot": a_oh}, "subval_mse": {"esm": mse_esm, "onehot": mse_oh},
        "identity_maxdiff": {"esm": diff_esm, "onehot": diff_oh},
        "ids": frozen["test_ids"].tolist(), "labels": frozen["test_labels"],
        "clusters": frozen["test_pos"].tolist(),
        "arm_scores": {"esm": frozen["s_esm"], "onehot": frozen["s_onehot"]},
    }


def load_pc1():
    eval_dir = TEAMS / "data/derived/castillo_fixed_pools_v3_strict_h1_retry1/defined_tcell_r1/evaluator"
    labels = pd.read_csv(eval_dir / "labels.tsv.gz", sep="\t", float_precision="round_trip")
    records = []
    for path in sorted((TEAMS / "paper1_v3_strict_h1_retry1/defined_tcell_r1/cnn_scores").glob("castillo_*.json")):
        payload = json.loads(path.read_text())
        for record in payload["records"]:
            record = dict(record)
            record["pool_id"] = path.stem
            records.append(record)
    scores = pd.DataFrame(records)
    merged = labels.merge(scores, on="sequence_id", validate="one_to_one")
    merged = merged.rename(columns={"utr50_x": "sequence"})
    frame = pd.DataFrame({"id": merged["sequence_id"], "sequence": merged["sequence"],
                          "label": merged["measured_rl"], "proxy": merged["proxy_mean"],
                          "cluster": merged["pool_id"]})
    clusters_sorted = sorted(frame["cluster"].unique(),
                             key=lambda c: hashlib.sha256(f"20261250:{c}".encode()).hexdigest())
    n_cl = len(clusters_sorted)
    n_train = int(round(n_cl * 0.5))
    n_dev = int(round(n_cl * 0.25))
    train_c = set(clusters_sorted[:n_train])
    dev_c = set(clusters_sorted[n_train:n_train + n_dev])
    test_mask = ~(frame["cluster"].isin(train_c) | frame["cluster"].isin(dev_c)).to_numpy()
    test = frame.loc[test_mask].reset_index(drop=True)
    return {
        "ids": test["id"].astype(str).tolist(),
        "labels": test["label"].to_numpy(dtype=float),
        "clusters": test["cluster"].astype(str).tolist(),
        "seqs": test["sequence"].astype(str).tolist(),
        "arm_scores": {"blind_proxy": test["proxy"].to_numpy(dtype=float)},
        "n_test": int(test_mask.sum()),
    }


def load_pc2():
    z = np.load(TEAMS / "paper1_gba1_esm_v1/results/test_scores.npz")
    return {
        "ids": z["test_ids"].tolist(), "labels": z["test_labels"],
        "clusters": z["test_pos"].tolist(),
        "arm_scores": {"esm": z["s_esm"]},
    }


LOADERS = {"hek": load_hek, "cao_pc3": load_cao, "gse349290": load_gse,
           "rbm20_splice": load_rbm20, "pc1_tcell_r1": load_pc1, "pc2_gba1": load_pc2}


# ---------------- freeze ----------------

def cmd_freeze():
    protocol = json.loads(PROTO_REPO.read_text())
    files = protocol["inputs_readonly"]["files"]
    # resolve fasta path to the actual frozen location
    if "paper1_rbm20_esm_v1/reference/Q5T481.fasta" in files:
        files["paper1_rbm20_esm_v1/derived/raw/Q5T481.fasta"] = files.pop(
            "paper1_rbm20_esm_v1/reference/Q5T481.fasta")
    if "paper1_gse349290_v2/derived/v2_frame.tsv.gz" not in files:
        files["paper1_gse349290_v2/derived/v2_frame.tsv.gz"] = "TO_FILL"
    for rel, expected in list(files.items()):
        path = TEAMS / rel
        if expected == "TO_FILL":
            files[rel] = sha256(path)
        elif expected == "DIR_HASH_LIST":
            files[rel] = {p.name: sha256(p) for p in sorted(path.glob("castillo_*.json"))}
        else:
            assert sha256(path) == expected, f"pre-pinned hash mismatch at freeze: {rel}"
    PROTO_ROOT.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(protocol, indent=1, sort_keys=True) + "\n"
    PROTO_REPO.write_text(text)
    PROTO_ROOT.write_text(text)
    digest = sha256(PROTO_REPO)
    if SHA_RECORD.exists():
        assert SHA_RECORD.read_text().strip() == digest, "protocol already frozen with different digest"
    else:
        SHA_RECORD.write_text(digest + "\n")
    print(json.dumps({"freeze": "OK", "protocol_sha256": digest,
                      "n_inputs": len(files)}, indent=1))


# ---------------- audit (anchors) ----------------

def anchor_regrets(surface, data, seeds, k_anchor=200):
    seeds_a = seeds[:k_anchor]
    ids = data["ids"]
    labels = np.asarray(data["labels"], dtype=float)
    irank = id_ranks(ids)
    perms = perms_matrix(len(labels), seeds_a)
    regs = {}
    arms = dict(data["arm_scores"])
    arms["random"] = None
    for a, sc in arms.items():
        s = None if sc is None else caliber(sc, surface)
        m, _, _ = point_eval(labels, s, irank, perms)
        regs[a] = m
    return regs


def cmd_audit():
    protocol, digest = load_protocol()
    t0 = time.time()
    verify_inputs(protocol, "before")
    selftest = selection_selftest()
    audits = {"protocol_sha256": digest, "selection_selftest": selftest, "surfaces": {}}
    print(f"INPUT hashes verified; selftest {selftest}", flush=True)

    # HEK: bitwise v3 per-seed regret rebuild + ridge/ensemble identity
    hek = load_hek()
    frozen_reg = np.load(TEAMS / "paper1_hek_n50_v3/results/test_arm_regrets.npz")
    seeds_v3 = list(range(20261129, 20261329))
    perms = perms_matrix(len(hek["labels"]), seeds_v3)
    irank = id_ranks(hek["ids"])
    arm_names = HEK_ARMS + ["random", "rgs_v3"]
    diffs = {}
    for a in arm_names:
        sc = None if a == "random" else hek["arm_scores"]["cnn_trainonly" if a == "rgs_v3" else a]
        _, per_seed, _ = point_eval(hek["labels"], sc, irank, perms)
        diffs[a] = float(np.max(np.abs(per_seed - frozen_reg[a])))
    assert all(d == 0.0 for d in diffs.values()), f"HEK v3 bitwise rebuild failed: {diffs}"
    models = TEAMS / "paper1_hek_n50_v3/models"
    w_oh = np.load(models / "onehot_ridge_weights.npy")
    w_km = np.load(models / "kmer_ridge_weights.npy")
    oh = np.stack([onehot50(s) for s in hek["seqs"]])
    km = np.stack([kmer259_f32(s) for s in hek["seqs"]])
    oh_sc = (oh @ w_oh).astype(np.float64)
    km_sc = (km @ w_km).astype(np.float64)
    d_oh = float(np.max(np.abs(oh_sc - hek["arm_scores"]["onehot_ridge"])))
    d_km = float(np.max(np.abs(km_sc - hek["arm_scores"]["kmer_ridge"])))
    zs = np.load(models / "ensemble_zstats.npz")
    cnn_sc = hek["arm_scores"]["cnn_trainonly"]
    ens = 0.5 * (oh_sc - float(zs["oh_mean"])) / float(zs["oh_std"]) + \
          0.5 * (cnn_sc - float(zs["cnn_mean"])) / float(zs["cnn_std"])
    d_ens = float(np.max(np.abs(ens - hek["arm_scores"]["ensemble_fallback"])))
    assert d_oh <= 1e-6 and d_km <= 1e-6 and d_ens <= 1e-6, f"HEK ridge identity {d_oh}/{d_km}/{d_ens}"
    audits["surfaces"]["hek"] = {"v3_per_seed_bitwise_maxdiff": diffs,
                                 "ridge_identity_maxdiff": {"onehot": d_oh, "kmer": d_km, "ensemble": d_ens},
                                 "pass": True}
    print("HEK audit PASS (v3 bitwise + ridge identity)", flush=True)

    # Cao: GPU re-score + frozen summary anchors at K=200
    cao = load_cao()
    torch, device = gpu_setup()
    arch_res = TEAMS / "paper1_architecture_upgrade_v1/results/cao_pc3"
    frozen_summary = json.loads((arch_res / "summary.json").read_text())
    new_scores = {}
    for head in ("mse", "edl"):
        members = []
        for seed in (11, 23, 37):
            ck_path = arch_res / head / f"seed_{seed}" / "best.pt"
            ck = torch.load(ck_path, map_location="cpu", weights_only=False)
            meta = json.loads((ck_path.parent / "result.json").read_text())
            assert sha256(ck_path) == meta["checkpoint_sha256"], f"cao ck hash {head}/{seed}"
            model = cao_transformer(torch, head).to(device).eval()
            model.load_state_dict(ck["state_dict"])
            chunks = []
            with torch.inference_mode():
                for start in range(0, len(cao["tokens"]), 1024):
                    x = torch.from_numpy(cao["tokens"][start:start + 1024]).to(device)
                    m = torch.from_numpy(cao["mask"][start:start + 1024]).to(device)
                    chunks.append(model(x, m).detach().cpu().numpy())
            out = np.concatenate(chunks)
            members.append(out[:, 0] * ck["y_std"] + ck["y_mean"])
            del model
        new_scores[f"transformer_{head}"] = np.stack(members).mean(axis=0)
    tidx = cao["test_idx"]
    cao_audit_data = {"ids": cao["ids"], "labels": cao["labels"],
                      "arm_scores": {"transformer_mse": new_scores["transformer_mse"][tidx],
                                     "transformer_edl": new_scores["transformer_edl"][tidx],
                                     "frozen_incumbent": cao["incumbent"]}}
    regs = anchor_regrets("cao_pc3", cao_audit_data, SURF_SEEDS["cao_pc3"])
    anchor_diffs = {}
    cao_key = {"random": "random_n", "transformer_mse": "transformer_mse", "transformer_edl": "transformer_edl"}
    for a in ("random", "transformer_mse", "transformer_edl"):
        frozen_mean = frozen_summary["arms"][cao_key[a]]["mean_regret"]
        anchor_diffs[a] = abs(regs[a] - frozen_mean)
    assert all(d <= 1e-6 for d in anchor_diffs.values()), f"Cao anchors {anchor_diffs}"
    audits["surfaces"]["cao_pc3"] = {"anchor_mean_regret_absdiff": anchor_diffs,
                                     "rebuilt_means": regs, "pass": True}
    np.savez(RES / "cao_pool_rescored.npz",
             transformer_mse=new_scores["transformer_mse"][tidx],
             transformer_edl=new_scores["transformer_edl"][tidx])
    print(f"CAO audit PASS anchors {anchor_diffs}", flush=True)

    # GSE: ridge refit identity + anchors
    gse = load_gse()
    ridge_audit = json.loads((TEAMS / "paper1_gse349290_v2/results/ridge_audit.json").read_text())
    bk, ba = int(ridge_audit["selected_k"]), float(ridge_audit["selected_alpha"])
    seqs_all = gse["frame"]["construct"].astype(str).tolist()
    feats = np.stack([kmer_k_f64(s, bk) for s in seqs_all])
    dev_mask = (gse["frame"]["half"] == "dev").to_numpy()
    ydev = gse["frame"]["endpoint_mrl"].to_numpy()[dev_mask]
    w = ridge_fit(feats[dev_mask], ydev, ba)
    rec_ridge = feats @ w
    d_ridge = float(np.max(np.abs(rec_ridge - gse["z"]["s_ridge_raw"])))
    assert d_ridge <= 1e-9, f"GSE ridge identity {d_ridge}"
    regs = anchor_regrets("gse349290", gse, SURF_SEEDS["gse349290"])
    gse_summary = json.loads((TEAMS / "paper1_gse349290_v2/results/summary.json").read_text())
    anchor_diffs = {}
    for a, key in [("frozen_mlp", "frozen_bon"), ("kmer_ridge", "kmer_ridge_bon"), ("cnn", "cnn_bon"), ("random", "random_n")]:
        anchor_diffs[a] = abs(regs[a] - gse_summary["arms"][key]["mean_regret"])
    assert all(d <= 1e-9 for d in anchor_diffs.values()), f"GSE anchors {anchor_diffs}"
    audits["surfaces"]["gse349290"] = {"ridge_refit_maxdiff": d_ridge,
                                       "selected_k": bk, "selected_alpha": ba,
                                       "anchor_mean_regret_absdiff": anchor_diffs, "pass": True}
    np.save(RES / "gse_ridge_weights.npy", w)
    print(f"GSE audit PASS ridge={d_ridge:.2e} anchors={anchor_diffs}", flush=True)

    # RBM20: identity inside loader + anchors
    rbm = load_rbm20()
    regs = anchor_regrets("rbm20_splice", rbm, SURF_SEEDS["rbm20_splice"])
    rbm_summary = json.loads((TEAMS / "paper1_rbm20_splice_v2/results/splice_summary.json").read_text())
    anchor_diffs = {a: abs(regs[a] - rbm_summary["arms"][a]["mean_regret"]) for a in ("esm", "onehot", "random")}
    assert all(d <= 1e-9 for d in anchor_diffs.values()), f"RBM20 anchors {anchor_diffs}"
    audits["surfaces"]["rbm20_splice"] = {"ridge_identity_maxdiff": rbm["identity_maxdiff"],
                                          "alphas": rbm["alphas"],
                                          "anchor_mean_regret_absdiff": anchor_diffs, "pass": True}
    np.savez(RES / "rbm20_ridge_weights.npz", w_esm=rbm["w_esm"], w_oh=rbm["w_oh"])
    print(f"RBM20 audit PASS anchors={anchor_diffs}", flush=True)

    # PC1 / PC2 anchors
    pc1 = load_pc1()
    regs1 = anchor_regrets("pc1_tcell_r1", pc1, SURF_SEEDS["pc1_tcell_r1"])
    ms = json.loads((TEAMS / "paper1_rgs_multisurface_v1/results/summary.json").read_text())
    t1 = ms["surfaces"]["defined_tcell_r1"]
    d1 = abs(regs1["blind_proxy"] - t1["arms"]["blind_proxy"]["mean_regret"])
    d1r = abs(regs1["random"] - t1["arms"]["random"]["mean_regret"])
    assert d1 <= 1e-9 and d1r <= 1e-9, f"PC1 anchor {d1}/{d1r}"
    audits["surfaces"]["pc1_tcell_r1"] = {"n_test": pc1["n_test"],
                                          "anchor_absdiff": {"blind_proxy": d1, "random": d1r}, "pass": True}
    pc2 = load_pc2()
    regs2 = anchor_regrets("pc2_gba1", pc2, SURF_SEEDS["pc2_gba1"])
    gb = json.loads((TEAMS / "paper1_gba1_esm_v1/results/summary.json").read_text())
    d2 = abs(regs2["esm"] - gb["arms"]["esm"]["mean_regret"])
    assert d2 <= 1e-9, f"PC2 anchor {d2}"
    audits["surfaces"]["pc2_gba1"] = {"anchor_absdiff": {"esm": d2}, "pass": True}
    print(f"PC1/PC2 audit PASS ({d1:.2e}/{d2:.2e})", flush=True)

    audits["all_pass"] = all(v["pass"] for v in audits["surfaces"].values())
    audits["elapsed_s"] = time.time() - t0
    assert audits["all_pass"]
    dump_json(audits, RES / "identity_audits.json")
    print("AUDIT ALL PASS", flush=True)# ---------------- donors ----------------

def mrna_source_population():
    eval_root = TEAMS / "data/derived/castillo_fixed_pools_v3_strict_h1_retry1"
    parts = []
    for ctx in ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1"]:
        d = pd.read_csv(eval_root / ctx / "evaluator/labels.tsv.gz", sep="\t", float_precision="round_trip")
        d["source_tag"] = ctx
        parts.append(d)
    pop = pd.concat(parts, ignore_index=True)
    assert len(pop) == 3072
    return pop


def train_seq_set():
    tr = np.load(TEAMS / "data/derived/fresh_proxy_cnn_v2/build_a/production/train.npz")
    return set(tr["utr50"].tolist())


def apply_bands(ordered, bands, surface):
    rows = []
    for tier, key in [("A", "tierA_ranks"), ("B", "tierB_ranks"), ("C", "tierC_ranks")]:
        lo, hi = bands[key]
        assert hi <= len(ordered), f"{surface}: band {key} exceeds population {len(ordered)}"
        for rank in range(lo, hi + 1):
            r = ordered.iloc[rank - 1]
            rows.append({"tier": tier, "rank": rank, "source_tag": r["source_tag"],
                         "orig_id": str(r["sequence_id"]), "sequence": str(r["utr50"]),
                         "label_raw": float(r["measured_rl"])})
    return rows


def cmd_donors(surface):
    protocol, digest = load_protocol()
    bands = protocol["donor_selection"]["bands"][surface]
    out_json = RES / f"donors_{surface}.json"
    assert not out_json.exists(), f"one-shot guard: {out_json.name} exists"
    train_set = train_seq_set()
    info = {"surface": surface, "protocol_sha256": digest, "bands": bands}

    if surface in ("hek", "cao_pc3", "gse349290"):
        pop = mrna_source_population()
        info["source_population_n"] = len(pop)
        in_train = pop["utr50"].isin(train_set)
        data = LOADERS[surface]()
        td = data["train_dev_seqs"]
        in_td = pop["utr50"].isin(td)
        if surface == "gse349290":
            assert not any(len(s) == 50 for s in td), "GSE constructs must be 155nt"
        clean = pop.loc[~(in_train | in_td)].copy()
        info["exclusions"] = {"in_frozen_train": int(in_train.sum()),
                              "in_target_train_dev": int(in_td.sum()),
                              "remaining": len(clean)}
        clean["r9"] = clean["measured_rl"].round(ROUND)
        ordered = clean.sort_values(["r9", "sequence_id"], ascending=[False, True]).reset_index(drop=True)
        rows = apply_bands(ordered, bands, surface)
        src_labels = pop["measured_rl"].to_numpy(dtype=float)
        tgt_labels = np.asarray(data["labels"], dtype=float)
        for r in rows:
            r["id"] = f"spike|{r['source_tag']}|{r['orig_id']}"
            r["cluster"] = f"spikecluster|{r['source_tag']}|{r['orig_id']}"
        seqs = [r["sequence"] for r in rows]
        np.savez(RES / f"donors_{surface}.npz", seqs=np.asarray(seqs, dtype=str))
    elif surface == "rbm20_splice":
        z = np.load(TEAMS / "paper1_gba1_esm_v1/results/test_scores.npz")
        lab, ids = z["test_labels"], z["test_ids"]
        order = sorted(range(len(ids)), key=lambda i: (-round(float(lab[i]), ROUND), str(ids[i])))
        assert len(ids) == 1509
        rows = []
        for tier, key in [("A", "tierA_ranks"), ("B", "tierB_ranks"), ("C", "tierC_ranks")]:
            lo, hi = bands[key]
            for rank in range(lo, hi + 1):
                i = order[rank - 1]
                rows.append({"tier": tier, "rank": rank, "source_tag": "gba1",
                             "orig_id": str(ids[i]), "label_raw": float(lab[i]),
                             "id": f"spike|gba1|{ids[i]}", "cluster": f"spikecluster|gba1|{ids[i]}"})
        emb = np.load(TEAMS / "paper1_gba1_esm_v1/results/embeddings.npz")
        emap = {h: i for i, h in enumerate(emb["hgvs"].tolist())}
        assert all(r["orig_id"] in emap for r in rows)
        X = emb["X_esm"][[emap[r["orig_id"]] for r in rows]].astype(np.float64)
        assert X.shape == (30, 640)
        np.savez(RES / f"donors_{surface}.npz", X_esm=X,
                 hgvs=np.asarray([r["orig_id"] for r in rows], dtype=str))
        src_labels = lab
        rbm = LOADERS[surface]()
        tgt_labels = np.asarray(rbm["labels"], dtype=float)
        info["exclusions"] = {"note": "GBA1 test held out from GBA1 ridge; disjoint protein from RBM20; id prefix prevents collisions"}
    elif surface in ("pc1_tcell_r1", "pc2_gba1"):
        data = LOADERS[surface]()
        lab = np.asarray(data["labels"], dtype=float)
        ids = data["ids"]
        order = sorted(range(len(ids)), key=lambda i: (-round(float(lab[i]), ROUND), str(ids[i])))
        rows = []
        for tier, key in [("A", "tierA_ranks"), ("B", "tierB_ranks"), ("C", "tierC_ranks")]:
            lo, hi = bands[key]
            assert hi <= len(ids)
            for rank in range(lo, hi + 1):
                i = order[rank - 1]
                rows.append({"tier": tier, "rank": rank, "source_tag": "self",
                             "orig_id": str(ids[i]), "label_raw": float(lab[i]),
                             "id": f"spike|self|{ids[i]}", "cluster": f"spikecluster|self|{ids[i]}",
                             "pool_row_index": int(i)})
        src_labels = lab
        tgt_labels = lab
        info["exclusions"] = {"note": "in-distribution positive control; donors are own frozen test rows"}
    else:
        raise ValueError(surface)

    mu_src, sd_src = float(np.mean(src_labels)), float(np.std(src_labels, ddof=0))
    mu_tgt, sd_tgt = float(np.mean(tgt_labels)), float(np.std(tgt_labels, ddof=0))
    assert sd_src > 0 and sd_tgt > 0
    info["z_transfer_moments"] = {"mu_source_pop": mu_src, "sd_source_pop": sd_src,
                                  "mu_target_test": mu_tgt, "sd_target_test": sd_tgt}
    for r in rows:
        r["label_harmonized"] = mu_tgt + sd_tgt * (r["label_raw"] - mu_src) / sd_src
    rows.sort(key=lambda r: (r["tier"], r["source_tag"], r["orig_id"]))
    info["donors"] = rows
    info["n_spikes"] = len(rows)
    info["tier_label_means_raw"] = {t: float(np.mean([r["label_raw"] for r in rows if r["tier"] == t])) for t in "ABC"}
    dump_json(info, out_json)
    print(json.dumps({"donors": surface, "n": len(rows),
                      "tier_raw_means": info["tier_label_means_raw"],
                      "exclusions": info.get("exclusions")}, indent=1), flush=True)


# ---------------- spike scoring ----------------

def score_hek_spikes(seqs, torch, device):
    module = load_fresh_sample_cnn()
    x = encode_4xL(seqs)
    tokens = np.asarray([[BASES[c] for c in s] for s in seqs], dtype=np.int64)
    out = {}
    proto = json.loads((TEAMS / "paper1_hek_n50_v3/protocol/hek_n50_v3_frozen_protocol.json").read_text())
    members = []
    for member in proto["frozen_proxy"]["members"]:
        ck_path = Path(member["checkpoint"])
        assert sha256(ck_path) == member["sha256"]
        ck = torch.load(ck_path, map_location="cpu", weights_only=False)
        model = module.FreshSampleCNN()
        model.load_state_dict(ck["model_state"])
        model.to(device).eval()
        preds = []
        with torch.inference_mode():
            for start in range(0, len(x), 1024):
                xb = torch.from_numpy(x[start:start + 1024]).to(device)
                preds.append((model(xb) * float(ck["scaler"]["scale"]) + float(ck["scaler"]["mean"])).detach().cpu().numpy())
        members.append(np.concatenate(preds))
        del model
    out["blind_proxy"] = np.stack(members).mean(axis=0)
    models = TEAMS / "paper1_hek_n50_v3/models"
    for tag, arm in [("cnn_trainonly", "cnn_trainonly"), ("ceiling_cnn", "ceiling_cnn_trainplusdev")]:
        members = []
        for seed in (11, 23, 37):
            ck = torch.load(models / f"{tag}_seed_{seed}.pt", map_location="cpu", weights_only=False)
            model = hek_small_cnn(torch).to(device).eval()
            model.load_state_dict(ck["state_dict"])
            chunks = []
            with torch.inference_mode():
                for start in range(0, len(tokens), 512):
                    xb = torch.from_numpy(tokens[start:start + 512]).to(device)
                    chunks.append((model(xb) * ck["y_std"] + ck["y_mean"]).detach().cpu().numpy())
            members.append(np.concatenate(chunks))
            del model
        out[arm] = np.stack(members).mean(axis=0)
    return out


def cmd_score(surface):
    protocol, digest = load_protocol()
    out_npz = RES / f"spike_scores_{surface}.npz"
    assert not out_npz.exists(), f"one-shot guard: {out_npz.name} exists"
    donors = json.loads((RES / f"donors_{surface}.json").read_text())
    rows = donors["donors"]
    audits = {}
    t0 = time.time()

    if surface == "hek":
        d = np.load(RES / f"donors_{surface}.npz")
        seqs = d["seqs"].tolist()
        torch, device = gpu_setup()
        out = score_hek_spikes(seqs, torch, device)
        models = TEAMS / "paper1_hek_n50_v3/models"
        w_oh = np.load(models / "onehot_ridge_weights.npy")
        w_km = np.load(models / "kmer_ridge_weights.npy")
        oh = np.stack([onehot50(s) for s in seqs])
        km = np.stack([kmer259_f32(s) for s in seqs])
        out["onehot_ridge"] = (oh @ w_oh).astype(np.float64)
        out["kmer_ridge"] = (km @ w_km).astype(np.float64)
        zs = np.load(models / "ensemble_zstats.npz")
        out["ensemble_fallback"] = 0.5 * (out["onehot_ridge"] - float(zs["oh_mean"])) / float(zs["oh_std"]) + \
                                   0.5 * (out["cnn_trainonly"] - float(zs["cnn_mean"])) / float(zs["cnn_std"])
        # identity: GPU re-score of frozen pool test rows
        data = load_hek()
        pool_seqs = data["seqs"]
        re = score_hek_spikes(pool_seqs, torch, device)
        diffs = {a: float(np.max(np.abs(re[a] - data["arm_scores"][a])))
                 for a in ("blind_proxy", "cnn_trainonly", "ceiling_cnn_trainplusdev")}
        assert all(v <= 1e-4 for v in diffs.values()), f"HEK GPU identity {diffs}"
        audits["gpu_pool_rescore_maxdiff"] = diffs
        np.savez(out_npz, **{a: out[a] for a in HEK_ARMS})
    elif surface == "cao_pc3":
        d = np.load(RES / f"donors_{surface}.npz")
        seqs = d["seqs"].tolist()
        torch, device = gpu_setup()
        tok, mask = tokens_for(seqs, MAX_LEN_CAO)
        arch_res = TEAMS / "paper1_architecture_upgrade_v1/results/cao_pc3"
        out = {}
        for head in ("mse", "edl"):
            members = []
            for seed in (11, 23, 37):
                ck = torch.load(arch_res / head / f"seed_{seed}" / "best.pt", map_location="cpu", weights_only=False)
                model = cao_transformer(torch, head).to(device).eval()
                model.load_state_dict(ck["state_dict"])
                chunks = []
                with torch.inference_mode():
                    for start in range(0, len(tok), 1024):
                        x = torch.from_numpy(tok[start:start + 1024]).to(device)
                        m = torch.from_numpy(mask[start:start + 1024]).to(device)
                        chunks.append(model(x, m).detach().cpu().numpy())
                o = np.concatenate(chunks)
                members.append(o[:, 0] * ck["y_std"] + ck["y_mean"])
                del model
            out[f"transformer_{head}"] = np.stack(members).mean(axis=0)
        out["frozen_incumbent"] = score_kmer_mlp(seqs, torch, device)
        # identity: incumbent re-score of pool test rows vs frozen predictions.tsv
        data = load_cao()
        re_inc = score_kmer_mlp(data["seqs"], torch, device)
        d_inc = float(np.max(np.abs(re_inc - data["incumbent"])))
        assert d_inc <= 1e-4, f"Cao incumbent identity {d_inc}"
        audits["incumbent_pool_rescore_maxdiff"] = d_inc
        np.savez(out_npz, **out)
    elif surface == "gse349290":
        d = np.load(RES / f"donors_{surface}.npz")
        seqs = d["seqs"].tolist()
        torch, device = gpu_setup()
        out = {}
        out["frozen_mlp"] = score_kmer_mlp(seqs, torch, device)
        ridge_audit = json.loads((TEAMS / "paper1_gse349290_v2/results/ridge_audit.json").read_text())
        bk = int(ridge_audit["selected_k"])
        w = np.load(RES / "gse_ridge_weights.npy")
        feats = np.stack([kmer_k_f64(s, bk) for s in seqs])
        out["kmer_ridge"] = feats @ w
        cnn_audit = json.loads((TEAMS / "paper1_gse349290_v2/results/cnn_audit.json").read_text())
        dp = float(cnn_audit["dropout"])
        x = encode_4xL(seqs)  # native 50nt, length adaptation disclosed
        members = []
        for seed in (20261401, 20261402, 20261403):
            ck_path = TEAMS / f"paper1_gse349290_v2/results/cnn_checkpoints/seed_{seed}/final.pt"
            ck = torch.load(ck_path, map_location="cpu", weights_only=False)
            assert sha256(ck_path) == cnn_audit["final_checkpoints"][str(seed)]["checkpoint_sha256"]
            model = gse_surface_cnn(torch, dp).to(device).eval()
            model.load_state_dict(ck["model_state"])
            chunks = []
            with torch.inference_mode():
                for start in range(0, len(x), 2048):
                    xb = torch.from_numpy(x[start:start + 2048]).to(device)
                    chunks.append((model(xb) * ck["scaler"]["scale"] + ck["scaler"]["mean"]).detach().cpu().numpy())
            members.append(np.concatenate(chunks))
            del model
        out["cnn"] = np.stack(members).mean(axis=0)
        # identity: pool test re-score (155nt) for cnn + frozen mlp
        data = load_gse()
        pool_seqs = data["seqs"]
        xp = encode_4xL(pool_seqs)
        members = []
        for seed in (20261401, 20261402, 20261403):
            ck = torch.load(TEAMS / f"paper1_gse349290_v2/results/cnn_checkpoints/seed_{seed}/final.pt",
                            map_location="cpu", weights_only=False)
            model = gse_surface_cnn(torch, dp).to(device).eval()
            model.load_state_dict(ck["model_state"])
            chunks = []
            with torch.inference_mode():
                for start in range(0, len(xp), 2048):
                    xb = torch.from_numpy(xp[start:start + 2048]).to(device)
                    chunks.append((model(xb) * ck["scaler"]["scale"] + ck["scaler"]["mean"]).detach().cpu().numpy())
            members.append(np.concatenate(chunks))
            del model
        re_cnn = np.stack(members).mean(axis=0)
        d_cnn = float(np.max(np.abs(re_cnn - data["arm_scores"]["cnn"])))
        re_frozen = score_kmer_mlp(pool_seqs, torch, device)
        d_frozen = float(np.max(np.abs(re_frozen - data["arm_scores"]["frozen_mlp"])))
        assert d_cnn <= 1e-4 and d_frozen <= 1e-4, f"GSE identity {d_cnn}/{d_frozen}"
        audits["gpu_pool_rescore_maxdiff"] = {"cnn": d_cnn, "frozen_mlp": d_frozen}
        np.savez(out_npz, **out)
    elif surface == "rbm20_splice":
        d = np.load(RES / f"donors_{surface}.npz")
        X = d["X_esm"]
        w = np.load(RES / "rbm20_ridge_weights.npz")
        esm = np.round(X @ w["w_esm"], ROUND)
        onehot = np.zeros(len(X), dtype=np.float64)  # zero features by construction (pre-registered)
        audits["onehot_zero_features_by_construction"] = True
        np.savez(out_npz, esm=esm, onehot=onehot)
    elif surface in ("pc1_tcell_r1", "pc2_gba1"):
        data = LOADERS[surface]()
        arm = PRIMARY[surface]
        sc = np.asarray(data["arm_scores"][arm], dtype=float)
        idx = [r["pool_row_index"] for r in rows]
        np.savez(out_npz, **{arm: sc[idx]})
        audits["frozen_scores_reused"] = True
    else:
        raise ValueError(surface)

    audits["elapsed_s"] = time.time() - t0
    audits["protocol_sha256"] = digest
    dump_json(audits, RES / f"score_audit_{surface}.json")
    print(json.dumps({"score": surface, "audits": audits}, indent=1), flush=True)


def score_kmer_mlp(seqs, torch, device):
    feats = np.stack([kmer259_f32(s) for s in seqs])
    members = []
    for seed in (101, 202, 303):
        ck_path = TEAMS / f"kmer_proxy_v1_retry1/training/seed_{seed}/best.pt"
        ck = torch.load(ck_path, map_location="cpu", weights_only=False)
        model = kmer_regressor(torch).to(device).eval()
        model.load_state_dict(ck["model_state"])
        chunks = []
        with torch.inference_mode():
            for start in range(0, len(feats), 4096):
                xb = torch.from_numpy(feats[start:start + 4096]).to(device)
                chunks.append((model(xb) * ck["scaler"]["scale"] + ck["scaler"]["mean"]).detach().cpu().numpy())
        members.append(np.concatenate(chunks).astype(np.float64))
        del model
        torch.cuda.synchronize(device)
    return np.stack(members).mean(axis=0)# ---------------- evaluation ----------------

def tier_metrics(perms, chosen, spike_idx_by_tier, scores_aug, labels_aug, k_seeds):
    prefix = perms[:, :16]
    out = {}
    for t in ("A", "B", "C"):
        idx = np.asarray(spike_idx_by_tier[t], dtype=int)
        present = np.isin(prefix, idx).any(axis=1)
        selected = np.isin(chosen, idx)
        n_present = int(present.sum())
        n_sel = int(selected.sum())
        pct = score_percentiles(scores_aug[idx], scores_aug)
        out[t] = {"n_spikes": int(len(idx)), "n_present_seeds": n_present,
                  "n_selected_seeds": n_sel,
                  "conditional_selection_rate": (n_sel / n_present) if n_present else None,
                  "unconditional_share": n_sel / k_seeds,
                  "median_score_percentile": float(np.median(pct)),
                  "mean_score_percentile": float(np.mean(pct)),
                  "mean_label": float(labels_aug[idx].mean())}
    return out


def make_verdict(tm, contrast):
    present_a = tm["A"]["n_present_seeds"]
    cond_a = tm["A"]["conditional_selection_rate"]
    pct_a = tm["A"]["median_score_percentile"]
    s1 = bool(cond_a is not None and cond_a >= S1_THRESHOLD)
    s2 = bool(contrast["significant"] and contrast["delta"] < 0)
    rates = [tm[t]["conditional_selection_rate"] for t in ("A", "B", "C")]
    if any(r is None for r in rates):
        s3 = False
    else:
        s3 = bool(rates[0] >= rates[1] - S3_TOL and rates[1] >= rates[2] - S3_TOL)
    if present_a < POWER_MIN:
        verdict = "POWER_LIMITED"
    elif s1 and s2:
        verdict = "RECOVERED"
    elif (not s1) and pct_a < PCT_LOW:
        verdict = "SCORING_BLINDSPOT"
    elif (not s1) and pct_a >= PCT_HIGH:
        verdict = "SELECTION_BLINDSPOT"
    elif s1 and (not s2):
        verdict = "EVALUATION_BLINDSPOT"
    else:
        verdict = "MIXED_INCONCLUSIVE"
    return verdict, {"S1_selection": s1, "S2_regret": s2, "S3_monotonicity": s3,
                     "cond_rate_A": cond_a, "median_score_pct_A": pct_a,
                     "n_present_A": present_a}


def cmd_evaluate(surface):
    protocol, digest = load_protocol()
    out_json = RES / f"results_{surface}.json"
    assert not out_json.exists(), f"one-shot guard: {out_json.name} exists"
    t0 = time.time()
    data = LOADERS[surface]()
    donors = json.loads((RES / f"donors_{surface}.json").read_text())
    rows = donors["donors"]
    spike_sc = np.load(RES / f"spike_scores_{surface}.npz")
    arms = list(spike_sc.keys())
    seeds = SURF_SEEDS[surface]
    boot_seed, replicates, sort_mode = SURF_BOOT[surface]
    numeric = sort_mode == "num"
    k_seeds = len(seeds)

    pool_ids = list(data["ids"])
    pool_labels = np.asarray(data["labels"], dtype=float)
    pool_clusters = list(data["clusters"])
    if surface == "cao_pc3":
        pr = np.load(RES / "cao_pool_rescored.npz")
        pool_scores = {"transformer_mse": pr["transformer_mse"].astype(np.float64),
                       "transformer_edl": pr["transformer_edl"].astype(np.float64),
                       "frozen_incumbent": np.asarray(data["incumbent"], dtype=float)}
    else:
        pool_scores = {a: np.asarray(data["arm_scores"][a], dtype=float) for a in arms}
    if surface in PCS:
        keep = np.ones(len(pool_ids), dtype=bool)
        keep[[r["pool_row_index"] for r in rows]] = False
        pool_ids = [x for x, k in zip(pool_ids, keep) if k]
        pool_labels = pool_labels[keep]
        pool_clusters = [x for x, k in zip(pool_clusters, keep) if k]
        pool_scores = {a: v[keep] for a, v in pool_scores.items()}

    spike_ids = [r["id"] for r in rows]
    assert not (set(spike_ids) & set(pool_ids)), "spike/pool id collision"
    spike_clusters = [r["cluster"] for r in rows]
    raw = np.asarray([r["label_raw"] for r in rows], dtype=float)
    harm = np.asarray([r["label_harmonized"] for r in rows], dtype=float)
    primary_regime = {"hek": "raw", "gse349290": "raw", "cao_pc3": "harmonized",
                      "rbm20_splice": "harmonized", "pc1_tcell_r1": "raw", "pc2_gba1": "raw"}[surface]
    sens_regime = {"cao_pc3": "raw", "rbm20_splice": "raw", "gse349290": "harmonized"}.get(surface)
    spike_labels = raw if primary_regime == "raw" else harm

    ids = pool_ids + spike_ids
    labels = np.concatenate([pool_labels, spike_labels])
    clusters = pool_clusters + spike_clusters
    scores_aug = {a: np.concatenate([pool_scores[a], spike_sc[a]]) for a in arms}
    n = len(ids)
    n_pool = len(pool_ids)
    spike_idx = np.arange(n_pool, n)
    spike_idx_by_tier = {t: [n_pool + i for i, r in enumerate(rows) if r["tier"] == t] for t in "ABC"}
    irank = id_ranks(ids)
    perms = perms_matrix(n, seeds)
    print(f"[{surface}] augmented n={n} (pool {n_pool} + spikes {len(rows)}), K={k_seeds}, "
          f"regime={primary_regime}, boot={boot_seed}/{replicates}", flush=True)

    regs, per_seed, chosens, tms = {}, {}, {}, {}
    arm_scores_cal = {a: caliber(scores_aug[a], surface) for a in arms}
    for a in arms + ["random"]:
        sc = None if a == "random" else arm_scores_cal[a]
        m, ps, ch = point_eval(labels, sc, irank, perms)
        regs[a], per_seed[a], chosens[a] = m, ps, ch
        if a != "random":
            tms[a] = tier_metrics(perms, ch, spike_idx_by_tier, scores_aug[a], labels, k_seeds)
    random_mean = regs["random"]
    orow = oracle_row(labels, irank)
    oracle_info = {"oracle_is_spike": bool(orow >= n_pool),
                   "oracle_label": float(labels[orow]),
                   "oracle_id": ids[orow]}

    boot = run_bootstrap(labels, ids, clusters, {**arm_scores_cal, "random": None},
                         seeds, boot_seed, replicates, numeric)
    contrasts = {a: contrast_from(regs, boot, "random", a, replicates) for a in arms}
    arm_summary = {a: {"mean_regret": regs[a],
                       "relative_regret_reduction_pct": 100.0 * (random_mean - regs[a]) / random_mean,
                       "regret_ci95": [float(x) for x in np.percentile(boot[a], [2.5, 97.5])]}
                   for a in arms + ["random"]}

    primary = PRIMARY[surface]
    verdict, flags = make_verdict(tms[primary], contrasts[primary])
    recovered_others = [a for a in arms if a != primary
                        and tms[a]["A"]["conditional_selection_rate"] is not None
                        and tms[a]["A"]["conditional_selection_rate"] >= S1_THRESHOLD
                        and contrasts[a]["significant"] and contrasts[a]["delta"] < 0]
    qualifier = None
    if verdict not in ("RECOVERED", "POWER_LIMITED") and recovered_others:
        qualifier = f"arm-specific blind spot; evaluation machinery intact (recovered by {recovered_others})"

    # NC1: label permutation negative control (boundary surfaces)
    nc1 = None
    if surface in NC_SURFACES:
        perm_labels = labels[np.random.default_rng(NC_PERM_SEED).permutation(n)]
        nc_regs, nc_ps, nc_ch = {}, {}, {}
        for a in (primary, "random"):
            sc = None if a == "random" else arm_scores_cal[a]
            m, ps, ch = point_eval(perm_labels, sc, irank, perms)
            nc_regs[a], nc_ps[a], nc_ch[a] = m, ps, ch
        assert np.array_equal(nc_ch[primary], chosens[primary]), "NC1 selections must be label-independent"
        nc_boot = run_bootstrap(perm_labels, ids, clusters,
                                {primary: arm_scores_cal[primary], "random": None},
                                seeds, boot_seed, replicates, numeric)
        nc_contrast = contrast_from(nc_regs, nc_boot, "random", primary, replicates)
        nc1 = {"perm_seed": NC_PERM_SEED,
               "delta": nc_contrast["delta"], "ci95": nc_contrast["ci95"],
               "p_two_sided_sign": nc_contrast["p_two_sided_sign"],
               "significant": nc_contrast["significant"],
               "pass_expectation_ns": bool(not nc_contrast["significant"]),
               "selections_unchanged": True}
        if nc_contrast["significant"]:
            verdict = "MIXED_INCONCLUSIVE"
            qualifier = (qualifier + "; " if qualifier else "") + "NC1 significant: false-positive machinery evidence"
        print(f"[{surface}] NC1 delta={nc_contrast['delta']:.4f} p={nc_contrast['p_two_sided_sign']:.4f}", flush=True)

    # sensitivity regime: point estimates only (pre-registered descriptive)
    sens = None
    if sens_regime:
        s_labels = np.concatenate([pool_labels, raw if sens_regime == "raw" else harm])
        s_regs = {}
        for a in (primary, "random"):
            sc = None if a == "random" else arm_scores_cal[a]
            m, _, _ = point_eval(s_labels, sc, irank, perms)
            s_regs[a] = m
        sens = {"regime": sens_regime, "primary_mean_regret": s_regs[primary],
                "random_mean_regret": s_regs["random"],
                "rel_pct": 100.0 * (s_regs["random"] - s_regs[primary]) / s_regs["random"],
                "point_estimates_only": True}

    # tie-robust jitter guard (primary arm, descriptive)
    u = np.array([int(hashlib.sha256(f"spike-jitter:{i}".encode()).hexdigest()[:16], 16) / 2**64 for i in ids])
    jitter = {}
    for eps in (1e-10, 1e-12):
        pert = caliber(scores_aug[primary] + u * eps, surface)
        m, _, _ = point_eval(labels, pert, irank, perms)
        jitter[f"rel_pct_jitter_{eps:g}"] = 100.0 * (random_mean - m) / random_mean
    gaps = np.diff(np.sort(np.unique(scores_aug[primary])))
    nz = gaps[gaps > 0]
    jitter["min_nonzero_raw_gap"] = float(nz.min()) if len(nz) else 0.0

    result = {
        "analysis_id": protocol["analysis_id"], "surface": surface,
        "protocol_sha256": digest, "role": "boundary" if surface in NC_SURFACES else "positive_control",
        "primary_arm": primary, "arms": arms,
        "n_pool": n_pool, "n_spikes": len(rows), "n_augmented": n,
        "K_seeds": k_seeds, "seed_range": [seeds[0], seeds[-1]],
        "bootstrap": {"seed": boot_seed, "replicates": replicates, "unit": "cluster",
                      "numeric_cluster_sort": numeric, "fresh_perms_per_replicate": True},
        "label_regime_primary": primary_regime,
        "z_transfer_moments": donors["z_transfer_moments"],
        "caliber_round9": surface in ROUND9_SURFACES,
        "oracle": oracle_info,
        "arm_summary": arm_summary, "contrasts_arm_minus_random": contrasts,
        "tier_metrics": tms,
        "verdict": verdict, "criteria_flags": flags, "arm_specific_qualifier": qualifier,
        "recovered_other_arms": recovered_others,
        "nc1_label_permutation": nc1, "sensitivity_regime": sens, "jitter_guard": jitter,
        "donor_exclusions": donors.get("exclusions"),
        "elapsed_s": time.time() - t0,
    }
    np.savez(RES / f"eval_{surface}.npz",
             **{f"reg_{a}": per_seed[a] for a in per_seed},
             **{f"chosen_{a}": chosens[a] for a in chosens},
             **{f"boot_{a}": boot[a] for a in boot},
             **({f"nc1_boot_{a}": nc_boot[a] for a in nc_boot} if nc1 else {}),
             labels=labels, spike_idx=spike_idx)
    dump_json(result, out_json)
    print(json.dumps({"surface": surface, "verdict": verdict,
                      "primary_rel_pct": arm_summary[primary]["relative_regret_reduction_pct"],
                      "primary_contrast": contrasts[primary],
                      "cond_rates": {t: tms[primary][t]["conditional_selection_rate"] for t in "ABC"},
                      "flags": flags}, indent=1), flush=True)


def cmd_summarize():
    protocol, digest = load_protocol()
    out = RES / "summary.json"
    assert not out.exists(), "one-shot guard: summary.json exists"
    results = {}
    for s in ALL_SURFACES:
        p = RES / f"results_{s}.json"
        assert p.exists(), f"missing results for {s}; evaluate all surfaces first"
        results[s] = json.loads(p.read_text())
    pc_pass = all(results[s]["verdict"] == "RECOVERED" for s in PCS)
    boundary_verdicts = {}
    for s in BOUNDARY:
        v = results[s]["verdict"]
        boundary_verdicts[s] = v if pc_pass else "INVALID_HARNESS"
    recovered = [s for s in BOUNDARY if boundary_verdicts[s] == "RECOVERED"]
    blindspots = [s for s in BOUNDARY if boundary_verdicts[s] in
                  ("SCORING_BLINDSPOT", "SELECTION_BLINDSPOT", "EVALUATION_BLINDSPOT")]
    nc1_pass = [s for s in BOUNDARY if results[s]["nc1_label_permutation"]
                and results[s]["nc1_label_permutation"]["pass_expectation_ns"]]
    try:
        import subprocess
        head = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"],
                              capture_output=True, text=True, timeout=30).stdout.strip()
    except Exception:
        head = "unknown"
    summary = {
        "analysis_id": protocol["analysis_id"],
        "protocol_sha256": digest,
        "git_head": head,
        "positive_control_gate": {"pc1_tcell_r1": results["pc1_tcell_r1"]["verdict"],
                                  "pc2_gba1": results["pc2_gba1"]["verdict"], "pass": pc_pass},
        "boundary_verdicts": boundary_verdicts,
        "n_recovered": len(recovered), "recovered_surfaces": recovered,
        "blindspot_surfaces": blindspots,
        "nc1_ns_surfaces": nc1_pass,
        "per_surface": {s: {"verdict": boundary_verdicts.get(s, results[s]["verdict"]),
                            "primary_arm": results[s]["primary_arm"],
                            "primary_rel_pct": results[s]["arm_summary"][results[s]["primary_arm"]]["relative_regret_reduction_pct"],
                            "primary_contrast": results[s]["contrasts_arm_minus_random"][results[s]["primary_arm"]],
                            "cond_rates": {t: results[s]["tier_metrics"][results[s]["primary_arm"]][t]["conditional_selection_rate"] for t in "ABC"},
                            "median_score_pct_A": results[s]["tier_metrics"][results[s]["primary_arm"]]["A"]["median_score_percentile"],
                            "criteria_flags": results[s]["criteria_flags"],
                            "arm_specific_qualifier": results[s]["arm_specific_qualifier"]}
                        for s in ALL_SURFACES},
        "nature": "retrospective disclosed non-blind diagnostic; NO headline backfill; verdicts relative to tested frozen arms + cross-assay transfer assumption",
        "disclosures": protocol["nature_and_disclosures"],
        "frozen_utc": protocol["frozen_utc"],
    }
    verify_inputs(protocol, "after")
    dump_json(summary, out)
    print(json.dumps({"boundary_verdicts": boundary_verdicts, "pc_gate": pc_pass,
                      "n_recovered": len(recovered)}, indent=1), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("command", choices=["freeze", "audit", "donors", "score", "evaluate",
                                        "summarize", "verify-inputs"])
    ap.add_argument("--surface", choices=ALL_SURFACES)
    args = ap.parse_args()
    RES.mkdir(parents=True, exist_ok=True)
    if args.command == "freeze":
        cmd_freeze()
        return
    if args.command in ("audit", "score"):
        last_err = None
        for attempt in range(5):
            try:
                if args.command == "audit":
                    cmd_audit()
                else:
                    assert args.surface, "--surface required"
                    cmd_score(args.surface)
                return
            except RuntimeError as e:
                if "out of memory" in str(e).lower() or "CUDA" in str(e):
                    last_err = e
                    print(f"GPU OOM/CUDA error attempt {attempt + 1}/5: {e}; sleep 60s", flush=True)
                    time.sleep(60)
                else:
                    raise
        raise RuntimeError(f"GPU retries exhausted: {last_err}")
    if args.command == "donors":
        assert args.surface, "--surface required"
        cmd_donors(args.surface)
    elif args.command == "evaluate":
        assert args.surface, "--surface required"
        cmd_evaluate(args.surface)
    elif args.command == "summarize":
        cmd_summarize()
    elif args.command == "verify-inputs":
        protocol, _ = load_protocol()
        verify_inputs(protocol, "after")
        print("INPUT hashes re-verified OK")


if __name__ == "__main__":
    main()