#!/usr/bin/env python3
"""eTIS GSE324577 quasi-prospective first evaluation (pre-registered).

Protocol: protocol/etis_frozen_protocol.json (SHA-256 frozen before any test statistic).
Frozen fresh_proxy_cnn_v2 zero-shot (read-only) + train-only 4-mer ridge fallback
+ RGS v3.1 degeneracy-aware gate + CTC v2 certificate; BoN-16 equal budget,
suffix50-cluster bootstrap, tie-robust caliber. Endpoint = TIE (mean GFP), NOT MRL.

Commands: audit | scores | test | secondary | all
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
ROOT = TEAMS / "paper1_etis_quasiprospective_v1"
REPO = Path("/home/proxy-function-gap")
WEIGHTS = TEAMS / "fresh_proxy_cnn_v2/training/formal_run1_retry1"
PROTOCOL_PATH = ROOT / "protocol/etis_frozen_protocol.json"
SEEDS = list(range(20261201, 20261401))
REPLICATES = 5000
BOOT_SEED = 20261261
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1, sort_keys=True) + "\n")


def load_protocol():
    protocol = json.loads(PROTOCOL_PATH.read_text())
    recorded = ROOT / "protocol/etis_protocol_sha256.txt"
    digest = sha256(PROTOCOL_PATH)
    assert recorded.read_text().strip() == digest, "protocol digest mismatch (frozen before compute)"
    return protocol


def kmer_features(sequence):
    values = np.zeros(259, dtype=np.float64)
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


def encode_win50(sequences):
    out = np.zeros((len(sequences), 4, 50), dtype=np.float32)
    for row, seq in enumerate(sequences):
        assert len(seq) == 50 and set(seq) <= set(BASES)
        for col, base in enumerate(seq):
            out[row, BASES[base], col] = 1.0
    return out


# ---- vectorized tie-robust estimator (identical to frozen run_rgs_v3.py V30 helpers) ----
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


def ctc_v2(labels, scores9, ids):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    m = min(k, n)
    elite = sorted(range(n), key=lambda i: (-labels[i], ids[i], i))[:m]
    order = sorted(range(n), key=lambda i: (-scores9[i], ids[i], i))
    rank = np.empty(n, dtype=int)
    for r, i in enumerate(order):
        rank[i] = r + 1
    elite_ranks = sorted(int(rank[i]) for i in elite)
    q = int(np.ceil((m + 1) * (1 - 0.05)))
    t = elite_ranks[q - 1] if q <= m else None
    return {"k": k, "m": m, "q": q, "t": t, "elite_ranks_head": elite_ranks[:5]}


def ctc_trusts(t_p, t_f):
    if t_p is None and t_f is None:
        return False
    if t_p is None:
        return False
    if t_f is None:
        return True
    return bool(t_p <= t_f)


# ---- commands ----
def cmd_audit():
    protocol = load_protocol()
    surf = protocol["surface"]
    raw_path = ROOT / "data" / surf["file"]
    assert sha256(raw_path) == surf["file_sha256"], "raw table hash mismatch"
    df = pd.read_csv(raw_path, sep="\t", float_precision="round_trip")
    assert len(df) == surf["eligibility"]["n_raw"]
    assert df.Sequence.nunique() == len(df)
    s = df.Sequence
    designed_atg = s.str[-20:-17] == "ATG"
    up_ok = s.str[:-20].str.len() >= 50
    mean_ok = df["mean"].notna()
    elig = designed_atg & up_ok & mean_ok
    e = df[elig].copy().reset_index(drop=True)
    assert len(e) == surf["eligibility"]["n_eligible_expected"], f"eligible {len(e)}"
    e["id"] = e.Sequence
    e["cluster"] = e.Sequence.str[-50:]
    e["win50"] = e.Sequence.str[-70:-20]
    e["label"] = e["mean"].astype(float)
    keys = sorted(e.cluster.unique(), key=lambda t: hashlib.sha256((surf["split"]["salt"] + t).encode()).hexdigest())
    n = len(keys)
    tr = int(0.6 * n)
    dv = int(0.2 * n)
    split_map = {}
    for i, key in enumerate(keys):
        split_map[key] = "train" if i < tr else ("dev" if i < tr + dv else "test")
    e["split"] = e.cluster.map(split_map)
    exp = surf["split"]["expected"]
    got = {"clusters_total": n,
           "train_clusters": int(e.loc[e.split == "train", "cluster"].nunique()),
           "dev_clusters": int(e.loc[e.split == "dev", "cluster"].nunique()),
           "test_clusters": int(e.loc[e.split == "test", "cluster"].nunique()),
           "train_rows": int((e.split == "train").sum()),
           "dev_rows": int((e.split == "dev").sum()),
           "test_rows": int((e.split == "test").sum())}
    assert got == exp, f"split anchors {got} != {exp}"
    (ROOT / "derived").mkdir(parents=True, exist_ok=True)
    for half in ["train", "dev", "test"]:
        sub = e[e.split == half][["id", "cluster", "win50", "label", "Sequence"]]
        sub.to_csv(ROOT / "derived" / f"{half}_frame.tsv.gz", sep="\t", index=False)
    e[["id", "cluster", "win50", "label", "split", "Sequence"]].to_csv(ROOT / "derived" / "eligible_full.tsv.gz", sep="\t", index=False)
    manifest = {"raw_table": {"path": str(raw_path), "sha256": sha256(raw_path)},
                "checkpoints": {seed: {"path": str(WEIGHTS / f"seed_{seed}/best.pt"),
                                        "sha256": sha256(WEIGHTS / f"seed_{seed}/best.pt")}
                                for seed in [11, 23, 37]},
                "trainer_model_py": {"path": str(REPO / "src/proxy_function_gap/trainer/model.py"),
                                      "sha256": sha256(REPO / "src/proxy_function_gap/trainer/model.py")},
                "split_counts": got,
                "exclusions": {"nan_mean": int((~mean_ok).sum()),
                               "non_atg_designed": int((~designed_atg).sum()),
                               "upstream_lt50": int((~up_ok).sum()),
                               "eligible": int(elig.sum())}}
    for seed in [11, 23, 37]:
        assert manifest["checkpoints"][seed]["sha256"] == protocol["arms"]["primary"]["checkpoint_sha256"][f"seed_{seed}"]
    assert manifest["trainer_model_py"]["sha256"] == protocol["arms"]["primary"]["trainer_model_py_sha256"]
    dump_json(manifest, ROOT / "results/input_manifest.json")
    print(json.dumps({"audit": "PASS", "counts": got, "exclusions": manifest["exclusions"]}, indent=1), flush=True)


def gpu_cnn_scores(win50_list, batch_size=2048):
    os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    import torch
    from proxy_function_gap.trainer.model import FreshSampleCNN, state_dict_hash
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA required; CPU fallback forbidden")
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    device = torch.device("cuda:0")
    encoded = encode_win50(win50_list)
    members, seed_info = [], {}
    for seed in [11, 23, 37]:
        ck_path = WEIGHTS / f"seed_{seed}/best.pt"
        ck = torch.load(ck_path, map_location="cpu", weights_only=False)
        assert state_dict_hash(ck["model_state"]) == ck["model_state_sha256"]
        model = FreshSampleCNN().to(device).eval()
        model.load_state_dict(ck["model_state"])
        chunks = []
        with torch.inference_mode():
            for start in range(0, len(encoded), batch_size):
                x = torch.from_numpy(encoded[start:start + batch_size]).to(device)
                out = model(x)
                chunks.append((out * ck["scaler"]["scale"] + ck["scaler"]["mean"]).detach().cpu().numpy())
        members.append(np.concatenate(chunks).astype(np.float64))
        seed_info[f"seed_{seed}"] = {"scaler": ck["scaler"], "best_epoch": ck["epoch"],
                                      "model_state_sha256": ck["model_state_sha256"],
                                      "checkpoint_sha256": sha256(ck_path)}
        torch.cuda.synchronize(device)
    info = {"gpu": torch.cuda.get_device_name(0), "cpu_fallback": False,
            "torch": torch.__version__, "batch_size": batch_size,
            "deterministic": True, "seeds": seed_info,
            "pythonpath": os.environ.get("PYTHONPATH", "")}
    return np.stack(members).mean(axis=0), info


def cmd_scores():
    protocol = load_protocol()
    e = pd.read_csv(ROOT / "derived/eligible_full.tsv.gz", sep="\t", float_precision="round_trip")
    scores_cnn, cuda_info = gpu_cnn_scores(e.win50.tolist())
    dump_json(cuda_info, ROOT / "results/cuda_inference.json")
    features = np.stack([kmer_features(s) for s in e.Sequence.astype(str)])
    train_mask = (e.split == "train").to_numpy()
    tr_clusters = sorted(e.loc[train_mask, "cluster"].unique(),
                         key=lambda t: hashlib.sha256(f"etis-alpha:{t}".encode()).hexdigest())
    cut = int(0.8 * len(tr_clusters))
    fit_clusters = set(tr_clusters[:cut])
    fit_mask = train_mask & e.cluster.isin(fit_clusters).to_numpy()
    val_mask = train_mask & ~fit_mask
    best_alpha, best_mse = None, float("inf")
    alpha_table = {}
    for alpha in ALPHAS:
        w = ridge_fit(features[fit_mask], e.label.to_numpy()[fit_mask], alpha)
        mse = float(np.mean((features[val_mask] @ w - e.label.to_numpy()[val_mask]) ** 2))
        alpha_table[str(alpha)] = mse
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    w = ridge_fit(features[train_mask], e.label.to_numpy()[train_mask], best_alpha)
    scores_ridge = features @ w
    dump_json({"alpha_grid": ALPHAS, "internal_val_mse": alpha_table, "selected_alpha": best_alpha,
               "train_rows": int(train_mask.sum()), "fit_rows": int(fit_mask.sum()),
               "val_rows": int(val_mask.sum()), "train_only": True},
              ROOT / "results/ridge_audit.json")
    np.savez(ROOT / "results/scores_all.npz",
             id=e.id.to_numpy(dtype=str), cluster=e.cluster.to_numpy(dtype=str),
             split=e.split.to_numpy(dtype=str), label=e.label.to_numpy(dtype=float),
             s_cnn_raw=scores_cnn, s_ridge_raw=scores_ridge)
    # ---- dev gate audit (BEFORE any test derivation) ----
    dev = e.split == "dev"
    dl = e.label.to_numpy()[dev.to_numpy()]
    dids = e.id.to_numpy(dtype=str)[dev.to_numpy()]
    dirank = id_ranks(dids)
    dperms = perms_matrix(len(dl), SEEDS)
    arms_dev = {"cnn": np.round(scores_cnn[dev.to_numpy()], 9),
                "ridge": np.round(scores_ridge[dev.to_numpy()], 9)}
    deg = {a: degeneracy(scores_cnn[dev.to_numpy()] if a == "cnn" else scores_ridge[dev.to_numpy()]) for a in arms_dev}
    recalls, regrets = {}, {}
    for a, s9 in arms_dev.items():
        recalls[a], k = tail_recall(dl, s9, dids)
        regrets[a], _ = mean_regret(dl, s9, dirank, dperms)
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
    gate = {"n_dev": int(dev.sum()), "k_decile": k, "degeneracy": deg,
            "dev_tail_recall": recalls, "dev_bon16_regret": regrets,
            "gate_trusts_primary": bool(trusts), "rule": rule,
            "selected_arm": "cnn" if trusts else "ridge",
            "recorded_before_test_evaluation": True}
    dump_json(gate, ROOT / "results/gate_audit.json")
    # ---- CTC v2 dev certificates (BEFORE test) ----
    ctc = {a: ctc_v2(dl, s9, dids) for a, s9 in arms_dev.items()}
    ctc["trusts_primary"] = ctc_trusts(ctc["cnn"]["t"], ctc["ridge"]["t"])
    ctc["alpha_per_arm"] = 0.05
    dump_json(ctc, ROOT / "results/ctc_audit.json")
    print(json.dumps({"gate": gate, "ctc": {a: ctc[a] for a in ["cnn", "ridge", "trusts_primary"]}}, indent=1), flush=True)


def cmd_test():
    protocol = load_protocol()
    assert (ROOT / "results/gate_audit.json").exists(), "gate audit must precede test"
    assert (ROOT / "results/ctc_audit.json").exists(), "ctc audit must precede test"
    gate = json.loads((ROOT / "results/gate_audit.json").read_text())
    ctc = json.loads((ROOT / "results/ctc_audit.json").read_text())
    selftest = selection_selftest()
    z = np.load(ROOT / "results/scores_all.npz")
    test = z["split"] == "test"
    tl = z["label"][test]
    tids = z["id"][test]
    tcl = z["cluster"][test]
    cnn_raw = z["s_cnn_raw"][test]
    ridge_raw = z["s_ridge_raw"][test]
    n = len(tl)
    irank = id_ranks(tids)
    perms = perms_matrix(n, SEEDS)
    arms_raw = {"blind_frozen_bon": cnn_raw, "ridge_bon": ridge_raw, "random_n": None}
    selected = gate["selected_arm"]
    arms_raw["rgs"] = cnn_raw if selected == "cnn" else ridge_raw
    regs, arm_regrets = {}, {}
    for name, raw in arms_raw.items():
        s9 = None if raw is None else np.round(raw, 9)
        m, per_seed = mean_regret(tl, s9, irank, perms)
        regs[name] = m
        arm_regrets[name] = per_seed
    cl_list, sizes, offsets, flat = cluster_index(tcl)
    rng = np.random.default_rng(BOOT_SEED)
    boots = {name: np.empty(REPLICATES) for name in arms_raw}
    cnn9, ridge9 = np.round(cnn_raw, 9), np.round(ridge_raw, 9)
    rgs9 = cnn9 if selected == "cnn" else ridge9
    for b in range(REPLICATES):
        idx = resample_indices(rng, sizes, offsets, flat)
        bl = tl[idx]
        birank = boot_id_ranks(tids, idx)
        bperms = perms_matrix(len(bl), SEEDS)
        bov = oracle_value(bl, birank)
        boots["blind_frozen_bon"][b] = float((bov - bl[select_batch(cnn9[idx], birank, bperms)]).mean())
        boots["ridge_bon"][b] = float((bov - bl[select_batch(ridge9[idx], birank, bperms)]).mean())
        boots["random_n"][b] = float((bov - bl[bperms[:, 0]]).mean())
        boots["rgs"][b] = float((bov - bl[select_batch(rgs9[idx], birank, bperms)]).mean())
        if (b + 1) % 1000 == 0:
            print(f"bootstrap {b + 1}/{REPLICATES}", flush=True)
    np.savez(ROOT / "results/boot/etis.npz",
             boot_cnn=boots["blind_frozen_bon"], boot_ridge=boots["ridge_bon"],
             boot_random=boots["random_n"], boot_rgs=boots["rgs"],
             reg_cnn=arm_regrets["blind_frozen_bon"], reg_ridge=arm_regrets["ridge_bon"],
             reg_random=arm_regrets["random_n"], reg_rgs=arm_regrets["rgs"])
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

    contrasts = {"blind_frozen_minus_random": contrast("random_n", "blind_frozen_bon"),
                 "rgs_minus_random": contrast("random_n", "rgs"),
                 "ridge_minus_random": contrast("random_n", "ridge_bon"),
                 "rgs_minus_blind_frozen": contrast("blind_frozen_bon", "rgs"),
                 "blind_frozen_minus_ridge": contrast("ridge_bon", "blind_frozen_bon")}
    # perturbation guard on selected arm + jitter diagnostics (point estimates)
    sel_raw = cnn_raw if selected == "cnn" else ridge_raw
    gaps = np.diff(np.sort(np.unique(sel_raw)))
    min_gap = float(gaps[gaps > 0].min()) if len(gaps[gaps > 0]) else 0.0
    guard = {"selected_arm": selected, "min_nonzero_raw_gap": min_gap,
             "selection_invariance_certificate": bool(min_gap > 2e-10)}
    jitter_table = {}
    for name, raw in [("cnn", cnn_raw), ("ridge", ridge_raw)]:
        row = {}
        for eps in [1e-10, 1e-12]:
            u = np.array([int(hashlib.sha256(f"etis-jitter:{i}".encode()).hexdigest()[:16], 16) / 2**64 for i in tids])
            pert = raw + u * eps
            m, _ = mean_regret(tl, pert, irank, perms)
            row[f"rel_pct_jitter_{eps:g}"] = 100.0 * (random_mean - m) / random_mean
        jitter_table[name] = row
    if not guard["selection_invariance_certificate"]:
        rng_j = np.random.default_rng(BOOT_SEED)
        u_sel = np.array([int(hashlib.sha256(f"etis-perturb:{i}".encode()).hexdigest()[:16], 16) / 2**64 for i in tids])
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
        np.savez(ROOT / "results/boot/etis_jitter.npz", boot_rgs_jitter=boot_rgs_j, boot_random_jitter=boot_rand_j)
    mechanical_better = "cnn" if regs["blind_frozen_bon"] < regs["ridge_bon"] else "ridge"
    ctc_selected_t = ctc[selected]["t"]
    transfer_positive = bool(contrasts["blind_frozen_minus_random"]["significant"]
                             and contrasts["blind_frozen_minus_random"]["delta"] < 0
                             and arm_results["blind_frozen_bon"]["relative_regret_reduction_pct"] >= 10.0)
    rgs_positive = bool(contrasts["rgs_minus_random"]["significant"]
                        and contrasts["rgs_minus_random"]["delta"] < 0
                        and arm_results["rgs"]["relative_regret_reduction_pct"] >= 10.0)
    summary = {
        "analysis_id": protocol["analysis_id"],
        "surface": protocol["surface"]["name"],
        "endpoint_semantics": protocol["surface"]["endpoint_semantics"],
        "family_disclosure": protocol["surface"]["family_disclosure"],
        "quasi_prospective_note": protocol["surface"]["quasi_prospective_note"],
        "protocol_sha256": sha256(PROTOCOL_PATH),
        "selection_selftest": selftest,
        "n_test": n, "test_clusters": len(cl_list),
        "gate": gate, "ctc": ctc,
        "ctc_selected_arm_t": ctc_selected_t,
        "ctc_t_over_n_test": (ctc_selected_t / n) if ctc_selected_t is not None else None,
        "arms": arm_results, "contrasts": contrasts,
        "selected_arm": selected,
        "mechanical_better_arm": mechanical_better,
        "selected_better_arm_mechanical": bool(selected == mechanical_better),
        "perturbation_guard": guard, "jitter_point_sensitivity": jitter_table,
        "transfer_positive_S1": transfer_positive,
        "rgs_positive": rgs_positive,
        "success_rules": protocol["success_failure_rules"],
        "statistical_compute": "CPU float64; CUDA used exclusively for frozen CNN inference",
        "negative_results_retained": True,
    }
    dump_json(summary, ROOT / "results/summary.json")
    print(json.dumps({"selected": selected, "transfer_positive_S1": transfer_positive,
                      "rgs_positive": rgs_positive,
                      "arms": {k: {"regret": round(v["mean_regret"], 4),
                                   "rel_pct": round(v["relative_regret_reduction_pct"], 3),
                                   "ci95": [round(x, 4) for x in v["regret_ci95"]]}
                               for k, v in arm_results.items()},
                      "contrasts": {k: {"delta": round(v["delta"], 4),
                                        "ci95": [round(x, 4) for x in v["ci95"]],
                                        "p": v["p_two_sided_sign"]} for k, v in contrasts.items()}}, indent=1), flush=True)


def cmd_secondary():
    protocol = load_protocol()
    sec = protocol["secondary_descriptive_caliber"]
    frames = {}
    for cell, fname in sec["files"].items():
        path = ROOT / "data" / fname
        assert sha256(path) == sec["file_sha256"][cell]
        df = pd.read_csv(path, sep="\t", float_precision="round_trip")
        df = df.rename(columns={"mean GFP intensity": "label"})
        ok = (df.Sequence.str[-20:-17] == "ATG") & (df.Sequence.str[:-20].str.len() >= 50) & df.label.notna()
        frames[cell] = df[ok].copy()
        frames[cell]["win50"] = frames[cell].Sequence.str[-70:-20]
    shared = set(frames["HEK"].Sequence) & set(frames["CHO"].Sequence) & set(frames["COS7"].Sequence)
    out = {"shared_n": len(shared), "per_cell": {}}
    for cell, df in frames.items():
        sub = df[df.Sequence.isin(shared)].reset_index(drop=True)
        scores, _ = gpu_cnn_scores(sub.win50.tolist())
        labels = sub.label.to_numpy(dtype=float)
        ids = sub.Sequence.tolist()
        s9 = np.round(scores, 9)
        recall, k = tail_recall(labels, s9, ids)
        ceil_frac = float(((labels >= 1030) & (labels < 1040)).mean())
        out["per_cell"][cell] = {"n_eligible": len(df), "n_shared": len(sub),
                                  "spearman": float(stats.spearmanr(scores, labels).statistic),
                                  "tail_recall_decile": recall, "k_decile": k,
                                  "ceiling_fraction": ceil_frac,
                                  "score_span": float(scores.max() - scores.min())}
    signs = [np.sign(out["per_cell"][c]["spearman"]) for c in ["HEK", "CHO", "COS7"]]
    out["P3_same_sign"] = bool(len(set(signs)) == 1)
    out["descriptive_only"] = True
    dump_json(out, ROOT / "results/secondary_sub6.json")
    print(json.dumps(out, indent=1), flush=True)


def cmd_all():
    cmd_audit()
    cmd_scores()
    cmd_test()
    cmd_secondary()
    manifest = json.loads((ROOT / "results/input_manifest.json").read_text())
    assert sha256(ROOT / "data" / manifest["raw_table"]["path"].split("/")[-1]) == manifest["raw_table"]["sha256"]
    for seed, info in manifest["checkpoints"].items():
        assert sha256(info["path"]) == info["sha256"]
    dump_json({"input_manifest_invariance": "PASS", "rechecked_after_run": True},
              ROOT / "results/input_manifest_after.json")


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else "all"
    {"audit": cmd_audit, "scores": cmd_scores, "test": cmd_test,
     "secondary": cmd_secondary, "all": cmd_all}[cmd]()


if __name__ == "__main__":
    sys.exit(main())