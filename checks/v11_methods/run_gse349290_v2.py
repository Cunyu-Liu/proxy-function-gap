#!/usr/bin/env python3
"""GSE349290 v2 surface-specific representation repair (pre-registered).

Protocol: protocol/gse349290_v2_frozen_protocol.json (SHA-256 frozen before any
v2 training or test statistic). Reuses the v1 frozen split/sequences READ-ONLY.
Arms: train-only small CNN (primary) + k-mer ridge k in {2,3,4} (fallback)
+ frozen 4-mer MLP zero-shot control; RGS v3.1 degeneracy-aware gate; BoN-16,
tile-cluster bootstrap, tie-robust v3.1 caliber. Endpoint = polysome MRL.

Commands: audit | train | test | all
"""
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_gse349290_v2"
V1 = TEAMS / "paper1_gse349290_quasiprospective_v1"
KMER = TEAMS / "kmer_proxy_v1_retry1/training"
PROTOCOL_PATH = ROOT / "protocol/gse349290_v2_frozen_protocol.json"
SEEDS = list(range(20261129, 20261329))
REPLICATES = 10000
BOOT_SEED = 20261241
CNN_SEEDS = [20261401, 20261402, 20261403]
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
WD_GRID = [0.0001, 0.01]
DROPOUT_GRID = [0.1, 0.3]
MAX_EPOCHS = 200
PATIENCE = 20
BATCH = 64


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1, sort_keys=True) + "\n")


def load_protocol():
    protocol = json.loads(PROTOCOL_PATH.read_text())
    recorded = ROOT / "protocol/gse349290_v2_protocol_sha256.txt"
    digest = sha256(PROTOCOL_PATH)
    assert recorded.read_text().strip() == digest, "protocol digest mismatch (frozen before compute)"
    return protocol


def kmer_features(sequence, k):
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


def kmer_features_v1_f32(sequence):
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


def encode_155(sequences):
    out = np.zeros((len(sequences), 4, 155), dtype=np.float32)
    for row, seq in enumerate(sequences):
        assert len(seq) == 155 and set(seq) <= set(BASES)
        for col, base in enumerate(seq):
            out[row, BASES[base], col] = 1.0
    return out


# ---- vectorized tie-robust estimator (identical to frozen eTIS / run_rgs_v3 helpers) ----
def id_ranks(ids):
    return np.unique(np.asarray(ids, dtype=str), return_inverse=True)[1]


def select_batch(scores9, irank, perms, cap=16):
    prefix = perms[:, :cap]
    keys = (prefix, irank[prefix], -scores9[prefix])
    order = np.lexsort(keys, axis=1)
    return prefix[np.arange(len(perms)), order[:, 0]]


def oracle_value(labels, irank):
    idx = int(np.lexsort((np.arange(len(labels)), irank, -labels))[0])
    return float(labels[idx])


def perms_matrix(n, seeds):
    return np.stack([np.random.default_rng(s).permutation(n) for s in seeds])


def cluster_index(clusters):
    cl_list = sorted(set(np.asarray(clusters).astype(str).tolist()))
    rows_map = {}
    for i, c in enumerate(clusters):
        rows_map.setdefault(str(c), []).append(i)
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


def boot_id_ranks(test_ids, indices):
    b_ids = np.char.add(np.char.add(np.asarray(test_ids, dtype=str)[indices], "#"),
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


def mean_regret(labels, scores9, irank, perms):
    ov = oracle_value(labels, irank)
    if scores9 is None:
        chosen = perms[:, 0]
    else:
        chosen = select_batch(scores9, irank, perms)
    return float((ov - labels[chosen]).mean()), ov - labels[chosen]


def tail_recall(labels, scores9, ids):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    proxy_top = set(sorted(range(n), key=lambda i: (-scores9[i], ids[i], i))[:k])
    true_top = set(sorted(range(n), key=lambda i: (-labels[i], ids[i], i))[:k])
    return len(proxy_top & true_top) / k, k


def degeneracy(scores):
    raw = np.asarray(scores, dtype=float)
    r9 = np.round(raw, 9)
    uniq, counts = np.unique(r9, return_counts=True)
    return {"n_unique_raw": int(len(np.unique(raw))), "n_unique_round9": int(len(uniq)),
            "max_tie_group9": int(counts.max()), "max_tie_frac9": float(counts.max() / len(r9)),
            "score_span": float(raw.max() - raw.min()),
            "degenerate": bool(counts.max() / len(r9) >= 0.5)}


def sign_p(values, replicates):
    return min(1.0, 2 * min(((values >= 0).sum() + 1) / (replicates + 1),
                            ((values <= 0).sum() + 1) / (replicates + 1)))


def ridge_fit(features, labels, alpha):
    gram = features.T @ features + alpha * np.eye(features.shape[1])
    return np.linalg.solve(gram, features.T @ labels)


def state_dict_hash(state):
    h = hashlib.sha256()
    for key in sorted(state):
        h.update(key.encode())
        h.update(np.ascontiguousarray(state[key].detach().cpu().numpy()).tobytes())
    return h.hexdigest()


# ---- commands ----
def cmd_audit():
    protocol = load_protocol()
    data = protocol["data"]
    derived = V1 / "derived/gse349290_5utr_derived.tsv.gz"
    assert sha256(derived) == data["derived_sha256"], "derived table hash mismatch"
    assert sha256(V1 / "protocol/gse349290_frozen_protocol.json") == protocol["prior_evaluation_disclosure"]["v1_protocol_sha256"]
    for seed, digest in protocol["arms"]["control_frozen_proxy"]["checkpoint_sha256"].items():
        assert sha256(KMER / seed / "best.pt") == digest, f"checkpoint {seed} hash mismatch"
    frame = pd.read_csv(derived, sep="\t", float_precision="round_trip")
    frame["construct_id"] = frame["tile"] + "|" + frame["allele"] + "|" + frame["mr"]
    assert frame["construct"].str.len().eq(155).all()
    tiles_sorted = sorted(frame["tile"].unique(),
                          key=lambda t: hashlib.sha256(f"20261240:{t}".encode()).hexdigest())
    half = len(tiles_sorted) // 2
    dev_tiles = set(tiles_sorted[:half])
    frame["half"] = np.where(frame["tile"].isin(dev_tiles), "dev", "test")
    anchors = data["split"]["anchors"]
    got = {"constructs": len(frame), "tiles": len(tiles_sorted),
           "dev_constructs": int((frame["half"] == "dev").sum()),
           "dev_tiles": len(dev_tiles),
           "test_constructs": int((frame["half"] == "test").sum()),
           "test_tiles": len(tiles_sorted) - len(dev_tiles)}
    assert got == anchors, f"split anchors {got} != {anchors}"
    inner_salt = data["inner_train_split"]["salt"]
    inner_sorted = sorted(dev_tiles, key=lambda t: hashlib.sha256((inner_salt + t).encode()).hexdigest())
    cut = int(0.8 * len(inner_sorted))
    fit_tiles = set(inner_sorted[:cut])
    frame["inner"] = np.where(frame["half"] != "dev", "none",
                              np.where(frame["tile"].isin(fit_tiles), "fit", "val"))
    ia = data["inner_train_split"]["anchors"]
    igot = {"fit_tiles": cut, "val_tiles": len(inner_sorted) - cut,
            "fit_rows": int((frame["inner"] == "fit").sum()),
            "val_rows": int((frame["inner"] == "val").sum())}
    assert igot == ia, f"inner anchors {igot} != {ia}"
    (ROOT / "derived").mkdir(parents=True, exist_ok=True)
    frame[["construct_id", "tile", "allele", "gene", "mr", "construct", "endpoint_mrl", "half", "inner"]].to_csv(
        ROOT / "derived/v2_frame.tsv.gz", sep="\t", index=False)
    manifest = {"derived_table": {"path": str(derived), "sha256": sha256(derived)},
                "v1_protocol_sha256": protocol["prior_evaluation_disclosure"]["v1_protocol_sha256"],
                "checkpoints": {s: {"path": str(KMER / s / "best.pt"), "sha256": sha256(KMER / s / "best.pt")}
                                for s in ["seed_101", "seed_202", "seed_303"]},
                "split_counts": got, "inner_counts": igot,
                "duplicate_construct_ids": int(frame["construct_id"].duplicated().sum()),
                "duplicate_sequences": int(frame["construct"].duplicated().sum())}
    dump_json(manifest, ROOT / "results/input_manifest.json")
    print(json.dumps({"audit": "PASS", "counts": got, "inner": igot}, indent=1), flush=True)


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


def build_cnn(torch, dropout):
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

    return SurfaceCNN().to(torch.device("cuda:0"))


def cnn_predict(torch, model, X, scaler, device, batch=2048):
    model.eval()
    chunks = []
    with torch.inference_mode():
        for start in range(0, len(X), batch):
            xb = torch.from_numpy(X[start:start + batch]).to(device)
            out = model(xb)
            chunks.append((out * scaler["scale"] + scaler["mean"]).detach().cpu().numpy())
    return np.concatenate(chunks).astype(np.float64)


def train_cnn(torch, X, y, seed, wd, dropout, scaler, device,
              Xval=None, yval=None, fixed_epochs=None):
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)
    model = build_cnn(torch, dropout)
    opt = torch.optim.Adam(model.parameters(), lr=1e-3, weight_decay=wd)
    yz = torch.from_numpy(((y - scaler["mean"]) / scaler["scale"]).astype(np.float32))
    n = len(X)
    best_mse, best_epoch, bad = float("inf"), 0, 0
    best_state = None
    history = []
    max_ep = fixed_epochs if fixed_epochs is not None else MAX_EPOCHS
    for epoch in range(1, max_ep + 1):
        model.train()
        perm = np.random.default_rng(seed * 100000 + epoch).permutation(n)
        for start in range(0, n, BATCH):
            idx = perm[start:start + BATCH]
            xb = torch.from_numpy(X[idx]).to(device)
            yb = yz[idx].to(device)
            opt.zero_grad()
            loss = torch.nn.functional.mse_loss(model(xb), yb)
            loss.backward()
            opt.step()
        if Xval is not None:
            pred = cnn_predict(torch, model, Xval, scaler, device)
            mse = float(np.mean((pred - yval) ** 2))
            history.append(mse)
            if mse < best_mse:
                best_mse, best_epoch, bad = mse, epoch, 0
                best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
            else:
                bad += 1
                if bad >= PATIENCE:
                    break
    if Xval is not None:
        model.load_state_dict(best_state)
        return model, best_epoch, best_mse, history
    return model, max_ep, None, history


def cmd_train():
    protocol = load_protocol()
    assert (ROOT / "results/input_manifest.json").exists(), "audit must precede train"
    frame = pd.read_csv(ROOT / "derived/v2_frame.tsv.gz", sep="\t", float_precision="round_trip")
    labels_all = frame["endpoint_mrl"].to_numpy(dtype=float)
    seqs = frame["construct"].astype(str).tolist()
    X_all = encode_155(seqs)
    dev_mask = (frame["half"] == "dev").to_numpy()
    fit_mask = (frame["inner"] == "fit").to_numpy()
    val_mask = (frame["inner"] == "val").to_numpy()
    torch, device = gpu_setup()

    # ---- CNN inner config selection (train-internal only) ----
    yfit, yval = labels_all[fit_mask], labels_all[val_mask]
    scaler_fit = {"mean": float(yfit.mean()), "scale": float(yfit.std(ddof=0))}
    inner = {}
    for wd in WD_GRID:
        for dp in DROPOUT_GRID:
            key = f"wd{wd}_dp{dp}"
            per_seed = {}
            for seed in CNN_SEEDS:
                model, best_epoch, best_mse, history = train_cnn(
                    torch, X_all[fit_mask], yfit, seed, wd, dp, scaler_fit, device,
                    Xval=X_all[val_mask], yval=yval)
                per_seed[str(seed)] = {"best_epoch": int(best_epoch), "val_mse": best_mse,
                                       "epochs_run": len(history)}
                print(f"inner {key} seed {seed}: epoch {best_epoch} mse {best_mse:.6f}", flush=True)
            inner[key] = {"weight_decay": wd, "dropout": dp, "per_seed": per_seed,
                          "mean_val_mse": float(np.mean([v["val_mse"] for v in per_seed.values()]))}
    configs = sorted(inner.items(), key=lambda kv: (kv[1]["mean_val_mse"], kv[1]["weight_decay"], kv[1]["dropout"]))
    sel_key, sel_cfg = configs[0]
    val_var = float(np.var(yval))
    for key in inner:
        inner[key]["val_r2"] = 1.0 - inner[key]["mean_val_mse"] / val_var
    # ---- final CNN training on ALL dev rows, fixed per-seed epoch counts ----
    ydev = labels_all[dev_mask]
    scaler_dev = {"mean": float(ydev.mean()), "scale": float(ydev.std(ddof=0))}
    members, ck_info = [], {}
    ck_dir = ROOT / "results/cnn_checkpoints"
    for seed in CNN_SEEDS:
        epochs = sel_cfg["per_seed"][str(seed)]["best_epoch"]
        model, _, _, _ = train_cnn(torch, X_all[dev_mask], ydev, seed,
                                   sel_cfg["weight_decay"], sel_cfg["dropout"], scaler_dev, device,
                                   fixed_epochs=epochs)
        state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
        sdh = state_dict_hash(state)
        ck_path = ck_dir / f"seed_{seed}" / "final.pt"
        ck_path.parent.mkdir(parents=True, exist_ok=True)
        torch.save({"model_state": state, "model_state_sha256": sdh, "scaler": scaler_dev,
                    "epochs": epochs, "weight_decay": sel_cfg["weight_decay"],
                    "dropout": sel_cfg["dropout"], "seed": seed}, ck_path)
        ck_info[str(seed)] = {"epochs": epochs, "checkpoint_sha256": sha256(ck_path),
                              "model_state_sha256": sdh}
        members.append(cnn_predict(torch, model, X_all, scaler_dev, device))
        torch.cuda.synchronize(device)
    scores_cnn = np.stack(members).mean(axis=0)
    cnn_audit = {"selected_config": sel_key, "weight_decay": sel_cfg["weight_decay"],
                 "dropout": sel_cfg["dropout"], "inner_configs": inner,
                 "scaler_fit": scaler_fit, "scaler_dev": scaler_dev,
                 "final_checkpoints": ck_info, "val_label_var": val_var,
                 "train_only": True, "gpu": torch.cuda.get_device_name(0),
                 "torch": torch.__version__, "cpu_fallback": False}
    dump_json(cnn_audit, ROOT / "results/cnn_audit.json")

    # ---- k-mer ridge k in {2,3,4}, alpha selected on the SAME inner split ----
    ridge_table, best = {}, None
    for k in [2, 3, 4]:
        feats = np.stack([kmer_features(s, k) for s in seqs])
        for alpha in ALPHAS:
            w = ridge_fit(feats[fit_mask], yfit, alpha)
            mse = float(np.mean((feats[val_mask] @ w - yval) ** 2))
            key = f"k{k}_a{alpha}"
            ridge_table[key] = {"k": k, "alpha": alpha, "val_mse": mse, "val_r2": 1.0 - mse / val_var}
            cand = (mse, k, alpha)
            if best is None or cand < best[0]:
                best = (cand, k, alpha, feats)
    _, bk, ba, bfeats = best
    w = ridge_fit(bfeats[dev_mask], ydev, ba)
    scores_ridge = bfeats @ w
    dump_json({"grid": ridge_table, "selected_k": bk, "selected_alpha": ba,
               "selected_val_r2": ridge_table[f"k{bk}_a{ba}"]["val_r2"],
               "train_rows": int(dev_mask.sum()), "fit_rows": int(fit_mask.sum()),
               "val_rows": int(val_mask.sum()), "train_only": True},
              ROOT / "results/ridge_audit.json")

    # ---- frozen proxy zero-shot control (v1 float32 features, real CUDA) ----
    from torch import nn

    class KmerRegressor(nn.Module):
        def __init__(self):
            super().__init__()
            self.layers = nn.Sequential(nn.Linear(259, 32), nn.ReLU(), nn.Linear(32, 1))

        def forward(self, x):
            return self.layers(x).squeeze(1)

    feats32 = np.stack([kmer_features_v1_f32(s) for s in seqs])
    frozen_members = []
    for seed in (101, 202, 303):
        ck_path = KMER / f"seed_{seed}/best.pt"
        assert sha256(ck_path) == protocol["arms"]["control_frozen_proxy"]["checkpoint_sha256"][f"seed_{seed}"]
        ck = torch.load(ck_path, map_location="cpu", weights_only=False)
        model = KmerRegressor().to(device).eval()
        model.load_state_dict(ck["model_state"])
        chunks = []
        with torch.inference_mode():
            for start in range(0, len(feats32), 4096):
                x = torch.from_numpy(feats32[start:start + 4096]).to(device)
                out = model(x)
                chunks.append((out * ck["scaler"]["scale"] + ck["scaler"]["mean"]).detach().cpu().numpy())
        frozen_members.append(np.concatenate(chunks).astype(np.float64))
        torch.cuda.synchronize(device)
    scores_frozen = np.stack(frozen_members).mean(axis=0)
    dump_json({"gpu": torch.cuda.get_device_name(0), "cpu_fallback": False,
               "seeds": [101, 202, 303], "zero_shot": True},
              ROOT / "results/cuda_inference.json")

    np.savez(ROOT / "results/scores_all.npz",
             id=frame["construct_id"].to_numpy(dtype=str), tile=frame["tile"].to_numpy(dtype=str),
             half=frame["half"].to_numpy(dtype=str), label=labels_all,
             s_cnn_raw=scores_cnn, s_ridge_raw=scores_ridge, s_frozen_raw=scores_frozen)

    # ---- dev gate audit (BEFORE any test derivation) ----
    dids = frame["construct_id"].to_numpy(dtype=str)[dev_mask]
    dirank = id_ranks(dids)
    dperms = perms_matrix(int(dev_mask.sum()), SEEDS)
    arms_dev = {"cnn": np.round(scores_cnn[dev_mask], 9), "ridge": np.round(scores_ridge[dev_mask], 9)}
    deg = {a: degeneracy(scores_cnn[dev_mask] if a == "cnn" else scores_ridge[dev_mask]) for a in arms_dev}
    recalls, regrets = {}, {}
    for a, s9 in arms_dev.items():
        recalls[a], k = tail_recall(ydev, s9, dids)
        regrets[a], _ = mean_regret(ydev, s9, dirank, dperms)
    dp, df_ = deg["cnn"]["degenerate"], deg["ridge"]["degenerate"]
    if dp and df_:
        trusts, rule = False, "both_degenerate_reject"
    elif dp:
        trusts, rule = False, "primary_degenerate_trust_fallback"
    elif df_:
        trusts, rule = True, "fallback_degenerate_trust_primary"
    else:
        trusts = bool(recalls["cnn"] > recalls["ridge"] and regrets["cnn"] < regrets["ridge"])
        rule = "dual_non_degenerate_frozen_conditions"
    frozen_dev_recall, _ = tail_recall(ydev, np.round(scores_frozen[dev_mask], 9), dids)
    frozen_dev_regret, _ = mean_regret(ydev, np.round(scores_frozen[dev_mask], 9), dirank, dperms)
    gate = {"n_dev": int(dev_mask.sum()), "k_decile": k, "degeneracy": deg,
            "dev_tail_recall": recalls, "dev_bon16_regret": regrets,
            "gate_trusts_primary": bool(trusts), "rule": rule,
            "selected_arm": "cnn" if trusts else "ridge",
            "frozen_control_dev_descriptive": {"tail_recall": frozen_dev_recall, "bon16_regret": frozen_dev_regret},
            "in_sample_disclosure": protocol["gate"]["in_sample_disclosure"],
            "recorded_before_test_evaluation": True}
    dump_json(gate, ROOT / "results/gate_audit.json")
    print(json.dumps({"selected_config": sel_key, "ridge_k": bk, "ridge_alpha": ba, "gate": gate}, indent=1), flush=True)


def cmd_test():
    protocol = load_protocol()
    summary_path = ROOT / "results/summary.json"
    assert not summary_path.exists(), "one-shot guard: summary.json exists, refuse re-evaluation"
    assert (ROOT / "results/gate_audit.json").exists(), "gate audit must precede test"
    gate = json.loads((ROOT / "results/gate_audit.json").read_text())
    cnn_audit = json.loads((ROOT / "results/cnn_audit.json").read_text())
    ridge_audit = json.loads((ROOT / "results/ridge_audit.json").read_text())
    selftest = selection_selftest()
    z = np.load(ROOT / "results/scores_all.npz")
    test = z["half"] == "test"
    tl = z["label"][test]
    tids = z["id"][test]
    tcl = z["tile"][test]
    cnn_raw = z["s_cnn_raw"][test]
    ridge_raw = z["s_ridge_raw"][test]
    frozen_raw = z["s_frozen_raw"][test]
    n = len(tl)
    irank = id_ranks(tids)
    perms = perms_matrix(n, SEEDS)
    selected = gate["selected_arm"]
    arms_raw = {"cnn_bon": cnn_raw, "kmer_ridge_bon": ridge_raw, "frozen_bon": frozen_raw,
                "random_n": None, "rgs": cnn_raw if selected == "cnn" else ridge_raw}
    regs, arm_regrets = {}, {}
    for name, raw in arms_raw.items():
        s9 = None if raw is None else np.round(raw, 9)
        m, per_seed = mean_regret(tl, s9, irank, perms)
        regs[name] = m
        arm_regrets[name] = per_seed
    cl_list, sizes, offsets, flat = cluster_index(tcl)
    rng = np.random.default_rng(BOOT_SEED)
    boots = {name: np.empty(REPLICATES) for name in arms_raw}
    s9map = {name: (None if raw is None else np.round(raw, 9)) for name, raw in arms_raw.items()}
    for b in range(REPLICATES):
        idx = resample_indices(rng, sizes, offsets, flat)
        bl = tl[idx]
        birank = boot_id_ranks(tids, idx)
        bperms = perms_matrix(len(bl), SEEDS)
        bov = oracle_value(bl, birank)
        for name, s9 in s9map.items():
            if s9 is None:
                boots[name][b] = float((bov - bl[bperms[:, 0]]).mean())
            else:
                boots[name][b] = float((bov - bl[select_batch(s9[idx], birank, bperms)]).mean())
        if (b + 1) % 1000 == 0:
            print(f"bootstrap {b + 1}/{REPLICATES}", flush=True)
    (ROOT / "results/boot").mkdir(parents=True, exist_ok=True)
    np.savez(ROOT / "results/boot/gse349290_v2.npz",
             **{f"boot_{name}": boots[name] for name in arms_raw},
             **{f"reg_{name}": arm_regrets[name] for name in arms_raw})
    random_mean = regs["random_n"]

    def arm_summary(name):
        entry = {"mean_regret": regs[name],
                 "regret_ci95": [float(x) for x in np.percentile(boots[name], [2.5, 97.5])],
                 "random_regret_mean": random_mean,
                 "relative_regret_reduction_pct": 100.0 * (random_mean - regs[name]) / random_mean}
        if name != "random_n":
            raw = arms_raw[name]
            s9 = np.round(raw, 9)
            entry["tail_recall_decile"], entry["k_decile"] = tail_recall(tl, s9, tids)
            entry["global_spearman"] = float(stats.spearmanr(raw, tl).statistic)
            entry["test_degeneracy"] = degeneracy(raw)
        return entry

    arm_results = {name: arm_summary(name) for name in arms_raw}

    def contrast(a, b):
        point = regs[b] - regs[a]
        dist = boots[b] - boots[a]
        ci = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
        p = sign_p(dist, REPLICATES)
        return {"delta": float(point), "ci95": ci, "p_two_sided_sign": float(p),
                "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}

    contrasts = {"cnn_minus_random": contrast("random_n", "cnn_bon"),
                 "kmer_ridge_minus_random": contrast("random_n", "kmer_ridge_bon"),
                 "frozen_minus_random": contrast("random_n", "frozen_bon"),
                 "rgs_minus_random": contrast("random_n", "rgs"),
                 "rgs_minus_frozen": contrast("frozen_bon", "rgs"),
                 "cnn_minus_kmer_ridge": contrast("kmer_ridge_bon", "cnn_bon")}
    sel_raw = cnn_raw if selected == "cnn" else ridge_raw
    gaps = np.diff(np.sort(np.unique(sel_raw)))
    min_gap = float(gaps[gaps > 0].min()) if len(gaps[gaps > 0]) else 0.0
    guard = {"selected_arm": selected, "min_nonzero_raw_gap": min_gap,
             "selection_invariance_certificate": bool(min_gap > 2e-10)}
    jitter_table = {}
    for name, raw in [("cnn", cnn_raw), ("ridge", ridge_raw), ("frozen", frozen_raw)]:
        row = {}
        for eps in [1e-10, 1e-12]:
            u = np.array([int(hashlib.sha256(f"gse349290v2-jitter:{i}".encode()).hexdigest()[:16], 16) / 2**64 for i in tids])
            pert = raw + u * eps
            m, _ = mean_regret(tl, pert, irank, perms)
            row[f"rel_pct_jitter_{eps:g}"] = 100.0 * (random_mean - m) / random_mean
        jitter_table[name] = row
    if not guard["selection_invariance_certificate"]:
        rng_j = np.random.default_rng(BOOT_SEED)
        u_sel = np.array([int(hashlib.sha256(f"gse349290v2-jitter:{i}".encode()).hexdigest()[:16], 16) / 2**64 for i in tids])
        sel_jit = sel_raw + u_sel * 1e-10
        boot_rgs_j = np.empty(REPLICATES)
        boot_rand_j = np.empty(REPLICATES)
        for b in range(REPLICATES):
            idx = resample_indices(rng_j, sizes, offsets, flat)
            bl = tl[idx]
            birank = boot_id_ranks(tids, idx)
            bperms = perms_matrix(len(bl), SEEDS)
            bov = oracle_value(bl, birank)
            boot_rgs_j[b] = float((bov - bl[select_batch(sel_jit[idx], birank, bperms)]).mean())
            boot_rand_j[b] = float((bov - bl[bperms[:, 0]]).mean())
        dist = boot_rgs_j - boot_rand_j
        ci = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
        p = sign_p(dist, REPLICATES)
        contrasts["rgs_minus_random"] = {"delta": float(boot_rgs_j.mean() - boot_rand_j.mean()),
                                          "ci95": ci, "p_two_sided_sign": float(p),
                                          "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05),
                                          "jitter_1e-10_carried": True}
        guard["full_jitter_bootstrap"] = "performed (1e-10 keyed, carried through resampling)"
        np.savez(ROOT / "results/boot/gse349290_v2_jitter.npz",
                 boot_rgs_jitter=boot_rgs_j, boot_random_jitter=boot_rand_j)
    # ---- pre-registered diagnosis (computed once, never used to re-tune) ----
    cnn_val_r2 = cnn_audit["inner_configs"][cnn_audit["selected_config"]]["val_r2"]
    ridge_val_r2 = ridge_audit["selected_val_r2"]
    max_val_r2 = max(cnn_val_r2, ridge_val_r2)
    sel_spearman = arm_results["rgs"]["global_spearman"]
    if max_val_r2 < 0.02:
        diagnosis = "D1_intrinsic_noise_or_small_effects"
    elif max_val_r2 >= 0.05 and sel_spearman < 0.10:
        diagnosis = "D2_learnable_train_signal_does_not_transfer"
    else:
        diagnosis = "D3_descriptive_mixed"
    v1_anchor = {"v1_frozen_mean_regret": 4.559841812591893,
                 "v2_frozen_mean_regret": regs["frozen_bon"],
                 "delta": regs["frozen_bon"] - 4.559841812591893,
                 "within_0.05": bool(abs(regs["frozen_bon"] - 4.559841812591893) <= 0.05),
                 "descriptive_only": True}
    s1 = bool(contrasts["rgs_minus_random"]["significant"] and contrasts["rgs_minus_random"]["delta"] < 0)
    s2 = bool(s1 and arm_results["rgs"]["relative_regret_reduction_pct"] >= 10.0)
    mechanical_better = min(["cnn_bon", "kmer_ridge_bon", "frozen_bon"], key=lambda a: regs[a])
    summary = {
        "analysis_id": protocol["analysis_id"],
        "protocol_sha256": sha256(PROTOCOL_PATH),
        "prior_evaluation_disclosure": protocol["prior_evaluation_disclosure"],
        "selection_selftest": selftest,
        "n_test": n, "test_tiles": len(cl_list),
        "gate": gate, "arms": arm_results, "contrasts": contrasts,
        "selected_arm": selected,
        "mechanical_better_arm": mechanical_better,
        "selected_better_arm_mechanical": bool(("cnn" if selected == "cnn" else "ridge") ==
                                               {"cnn_bon": "cnn", "kmer_ridge_bon": "ridge", "frozen_bon": "frozen"}[mechanical_better]),
        "perturbation_guard": guard, "jitter_point_sensitivity": jitter_table,
        "diagnosis": {"rule": diagnosis, "cnn_inner_val_r2": cnn_val_r2,
                      "ridge_inner_val_r2": ridge_val_r2, "selected_test_spearman": sel_spearman},
        "v1_frozen_anchor": v1_anchor,
        "S1_significant_benefit": s1, "S2_substantial": s2,
        "success_rules": protocol["success_failure_rules"],
        "statistical_compute": "CPU float64; CUDA used exclusively for CNN training/inference and frozen proxy inference",
        "negative_results_retained": True,
    }
    dump_json(summary, summary_path)
    print(json.dumps({"selected": selected, "S1": s1, "S2": s2, "diagnosis": diagnosis,
                      "arms": {k: {"regret": round(v["mean_regret"], 4),
                                   "rel_pct": round(v["relative_regret_reduction_pct"], 3),
                                   "ci95": [round(x, 4) for x in v["regret_ci95"]]}
                               for k, v in arm_results.items()},
                      "contrasts": {k: {"delta": round(v["delta"], 4),
                                        "ci95": [round(x, 4) for x in v["ci95"]],
                                        "p": v["p_two_sided_sign"]} for k, v in contrasts.items()}}, indent=1), flush=True)


def cmd_all():
    cmd_audit()
    cmd_train()
    cmd_test()
    manifest = json.loads((ROOT / "results/input_manifest.json").read_text())
    assert sha256(manifest["derived_table"]["path"]) == manifest["derived_table"]["sha256"]
    for seed, info in manifest["checkpoints"].items():
        assert sha256(info["path"]) == info["sha256"]
    dump_json({"input_manifest_invariance": "PASS", "rechecked_after_run": True},
              ROOT / "results/input_manifest_after.json")


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else "all"
    {"audit": cmd_audit, "train": cmd_train, "test": cmd_test, "all": cmd_all}[cmd]()


if __name__ == "__main__":
    sys.exit(main())