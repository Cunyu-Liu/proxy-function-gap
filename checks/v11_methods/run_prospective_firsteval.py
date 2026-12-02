#!/usr/bin/env python3
"""Analysis-prospective first evaluation (pre-registered, protocol frozen before label access).

Surface: eTIS GSE324577 RiboScan_HEK_library4-sublibrary1 (never label-viewed).
Protocol: protocol/prospective_firsteval_frozen_protocol.json
SHA-256 cec621f94941426aaa30dd577e89e0add4e3392bd97895da1aea8dcdbfb183c0 (asserted).
Frozen fresh_proxy_cnn_v2 zero-shot (read-only) + train-only 4-mer ridge fallback
+ RGS v3.2 abstain gate (dev-only) + v3.1 arm selection + CTC v2.1 fraction-rank
certificate; BoN-16 equal budget, suffix50-cluster bootstrap, tie-robust caliber.
Endpoint = TIE (mean GFP intensity), NOT MRL.

Commands: audit | scores | test | secondary | diagnosis | all
"""
import hashlib
import json
import math
import os
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import hypergeom, rankdata

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_prospective_firsteval_v1"
REPO = Path("/home/proxy-function-gap")
WEIGHTS = TEAMS / "fresh_proxy_cnn_v2/training/formal_run1_retry1"
DATA = TEAMS / "paper1_etis_quasiprospective_v1/data"
PROTOCOL_PATH = ROOT / "protocol/prospective_firsteval_frozen_protocol.json"
PROTO_SHA = "cec621f94941426aaa30dd577e89e0add4e3392bd97895da1aea8dcdbfb183c0"
SEEDS = list(range(20261202, 20261402))
REPLICATES = 5000
BOOT_SEED = 20261262
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
FIT_FLOOR = 0.05
DELTA_SURFACE = 0.05
SPLIT_SALT = "prospective-firsteval-20261202:"
ALPHA_SALT = "prospective-alpha-20261202:"
JITTER_SALT = "prospective-jitter-20261202:"
PERTURB_SALT = "prospective-perturb-20261202:"


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1, sort_keys=True, ensure_ascii=False) + "\n")


def load_protocol():
    protocol = json.loads(PROTOCOL_PATH.read_text())
    recorded = ROOT / "protocol/protocol_sha256.txt"
    digest = sha256(PROTOCOL_PATH)
    assert recorded.read_text().strip() == digest == PROTO_SHA, "protocol digest mismatch (frozen before compute)"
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


# ---- vectorized tie-robust estimator (identical to frozen run_rgs_v3.py V30 / eTIS helpers) ----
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
    rng = np.random.default_rng(20261202)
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


# ---- v3.2 dev-only signal statistics (verbatim calibers from run_rgs_v3_2_abstain.py) ----
def recall_canonical(y, s):
    n = len(y); k = max(3, int(np.ceil(0.1 * n)))
    pt = set(np.argsort(-s, kind="stable")[:k].tolist())
    tt = set(np.argsort(-y, kind="stable")[:k].tolist())
    hits = len(pt & tt)
    return hits, k, hits / k


def recall_guard(y, s, ids):
    n = len(y); k = max(3, int(np.ceil(0.1 * n)))
    s9 = np.round(s, 9)
    po = sorted(range(n), key=lambda i: (-s9[i], str(ids[i]), i))[:k]
    lo = sorted(range(n), key=lambda i: (-y[i], str(ids[i]), i))[:k]
    hits = len(set(po) & set(lo))
    return hits, k, hits / k


def r2_raw(y, s):
    return float(1.0 - np.sum((y - s) ** 2) / np.sum((y - y.mean()) ** 2))


def spearman(y, s):
    ry = rankdata(y); rs = rankdata(s)
    return float(np.corrcoef(ry, rs)[0, 1])


def arm_stats(y, s, ids, alpha):
    hits, k, r = recall_canonical(y, s)
    hg, kg, rg = recall_guard(y, s, ids)
    n = len(y)
    p = float(hypergeom.sf(hits - 1, n, k, k))
    pg = float(hypergeom.sf(hg - 1, n, kg, kg))
    r2 = r2_raw(y, s)
    rho = spearman(y, s)
    feasible = math.comb(n, k) >= 1.0 / alpha
    crit = None
    for h in range(k + 1):
        if hypergeom.sf(h - 1, n, k, k) <= alpha:
            crit = h; break
    power = float(hypergeom.sf(crit - 1, n, k, 2 * k)) if (crit is not None and 2 * k <= n) else None
    sig_recall = bool(feasible and p < alpha and pg < alpha)
    sig_fit = bool(r2 >= FIT_FLOOR or rho * rho >= FIT_FLOOR)
    return {"n": n, "k": k, "hits": hits, "recall": r, "p_canonical": p,
            "hits_guard": hg, "recall_guard": rg, "p_guard": pg,
            "r2_raw": r2, "rho": rho, "rho2": rho * rho,
            "alpha_arm": alpha, "feasible": feasible, "crit_hits": crit,
            "power_at_2x_chance": power,
            "signal_recall": sig_recall, "signal_fit": sig_fit,
            "signal": bool(sig_recall or sig_fit),
            "tie_sensitive_recall": bool((p < alpha) != (pg < alpha))}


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
    V = Fraction(t, n) if t is not None else None
    return {"k": k, "m": m, "q": q, "t": t, "V_fraction_rank": (str(V) if V is not None else None),
            "elite_ranks_head": elite_ranks[:5]}


def ctc_trusts(t_p, t_f):
    if t_p is None and t_f is None:
        return False
    if t_p is None:
        return False
    if t_f is None:
        return True
    return bool(t_p <= t_f)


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


# ---- commands ----
def cmd_audit():
    protocol = load_protocol()
    surf = protocol["surface"]
    raw_path = DATA / surf["file"]
    assert sha256(raw_path) == surf["file_sha256"], "raw table hash mismatch"
    for p, h in protocol["inputs_sha256"].items():
        assert sha256(p) == h, "input hash mismatch: " + p
    df = pd.read_csv(raw_path, sep="\t", float_precision="round_trip")
    assert len(df) == surf["design_audit_label_free"]["n_raw"]
    s = df.Sequence
    designed_atg = s.str[-35:-32] == "ATG"
    up_ok = (s.str.len() - 35) >= 50
    counts = s.value_counts()
    dup_seqs = set(counts[counts > 1].index)
    not_dup = ~s.isin(dup_seqs)
    mean_ok = df[surf["endpoint_column"]].notna()
    elig = designed_atg & up_ok & not_dup & mean_ok
    e = df[elig].copy().reset_index(drop=True)
    assert len(e) == surf["eligibility"]["n_eligible_expected"], f"eligible {len(e)}"
    assert e.Sequence.nunique() == len(e)
    e["id"] = e.Sequence
    e["cluster"] = e.Sequence.str[-50:]
    e["win50"] = e.Sequence.str[-85:-35]
    e["label"] = e[surf["endpoint_column"]].astype(float)
    keys = sorted(e.cluster.unique(), key=lambda t: hashlib.sha256((SPLIT_SALT + t).encode()).hexdigest())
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
                "exclusions": {"non_atg_designed": int((~designed_atg).sum()),
                               "upstream_lt50_after_atg": int((designed_atg & ~up_ok).sum()),
                               "duplicate_rows_after_atg_up": int((designed_atg & up_ok & ~not_dup).sum()),
                               "nan_mean_after_atg_up_nodup": int((designed_atg & up_ok & not_dup & ~mean_ok).sum()),
                               "eligible": int(elig.sum())}}
    for seed in [11, 23, 37]:
        assert manifest["checkpoints"][seed]["sha256"] == protocol["arms"]["primary"]["checkpoint_sha256"][f"seed_{seed}"]
    assert manifest["trainer_model_py"]["sha256"] == protocol["arms"]["primary"]["trainer_model_py_sha256"]
    dump_json(manifest, ROOT / "results/input_manifest.json")
    print(json.dumps({"audit": "PASS", "counts": got, "exclusions": manifest["exclusions"]}, indent=1), flush=True)


def cmd_scores():
    protocol = load_protocol()
    e = pd.read_csv(ROOT / "derived/eligible_full.tsv.gz", sep="\t", float_precision="round_trip")
    scores_cnn, cuda_info = gpu_cnn_scores(e.win50.tolist())
    dump_json(cuda_info, ROOT / "results/cuda_inference.json")
    features = np.stack([kmer_features(s) for s in e.Sequence.astype(str)])
    train_mask = (e.split == "train").to_numpy()
    tr_clusters = sorted(e.loc[train_mask, "cluster"].unique(),
                         key=lambda t: hashlib.sha256((ALPHA_SALT + t).encode()).hexdigest())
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
    np.savez(ROOT / "derived/ridge_weights.npz", w=w, selected_alpha=best_alpha)
    dump_json({"alpha_grid": ALPHAS, "internal_val_mse": alpha_table, "selected_alpha": best_alpha,
               "train_rows": int(train_mask.sum()), "fit_rows": int(fit_mask.sum()),
               "val_rows": int(val_mask.sum()), "train_only": True},
              ROOT / "results/ridge_audit.json")
    np.savez(ROOT / "results/scores_all.npz",
             id=e.id.to_numpy(dtype=str), cluster=e.cluster.to_numpy(dtype=str),
             split=e.split.to_numpy(dtype=str), label=e.label.to_numpy(dtype=float),
             s_cnn_raw=scores_cnn, s_ridge_raw=scores_ridge)
    # ---- dev gate audit (BEFORE any test derivation) ----
    dev = (e.split == "dev").to_numpy()
    dl = e.label.to_numpy()[dev]
    dids = e.id.to_numpy(dtype=str)[dev]
    dirank = id_ranks(dids)
    dperms = perms_matrix(len(dl), SEEDS)
    raw_dev = {"cnn": scores_cnn[dev], "ridge": scores_ridge[dev]}
    arms_dev = {a: np.round(s, 9) for a, s in raw_dev.items()}
    deg = {a: degeneracy(raw_dev[a]) for a in raw_dev}
    n_tested = sum(1 for a in deg if not deg[a]["degenerate"])
    alpha_arm = DELTA_SURFACE / n_tested if n_tested > 0 else DELTA_SURFACE
    stats_per_arm = {}
    for a in raw_dev:
        if deg[a]["degenerate"]:
            stats_per_arm[a] = {"degenerate_no_signal": True, "alpha_arm": alpha_arm, "signal": False}
        else:
            stats_per_arm[a] = arm_stats(dl, raw_dev[a], dids, alpha_arm)
    recalls, regrets = {}, {}
    for a, s9 in arms_dev.items():
        recalls[a], k = tail_recall(dl, s9, dids)
        regrets[a], _ = mean_regret(dl, s9, dirank, dperms)
    dp, df_ = deg["cnn"]["degenerate"], deg["ridge"]["degenerate"]
    if dp and df_:
        v31_trusts, rule = False, "both_degenerate_reject"
    elif dp:
        v31_trusts, rule = False, "primary_degenerate_trust_fallback"
    elif df_:
        v31_trusts, rule = True, "fallback_degenerate_trust_primary"
    else:
        v31_trusts = bool(recalls["cnn"] > recalls["ridge"] and regrets["cnn"] < regrets["ridge"])
        rule = "dual_non_degenerate_frozen_conditions"
    surface_signal = any(stats_per_arm[a]["signal"] for a in stats_per_arm)
    decision = "deploy" if surface_signal else "abstain"
    if decision == "deploy":
        selected = "cnn" if v31_trusts else "ridge"
    else:
        selected = "ridge"  # operational default, with degeneracy disclosure
    fallback_unsafe = bool(decision == "abstain" and deg["ridge"]["degenerate"])
    gate = {"n_dev": int(dev.sum()), "k_decile": k, "degeneracy": deg,
            "n_arms_tested": n_tested, "alpha_arm": alpha_arm,
            "arm_dev_stats": stats_per_arm,
            "dev_tail_recall_guard_caliber": recalls, "dev_bon16_regret": regrets,
            "surface_signal": bool(surface_signal), "decision": decision,
            "v31_trusts_primary": bool(v31_trusts), "v31_rule": rule,
            "selected_arm": selected,
            "abstain_operational_default": "fallback (ridge)" if decision == "abstain" else None,
            "abstain_fallback_degenerate_unsafe": fallback_unsafe,
            "recorded_before_test_evaluation": True}
    dump_json(gate, ROOT / "results/gate_audit.json")
    # ---- CTC v2.1 dev certificates (BEFORE test) ----
    ctc = {a: ctc_v2(dl, s9, dids) for a, s9 in arms_dev.items()}
    ctc["trusts_primary"] = ctc_trusts(ctc["cnn"]["t"], ctc["ridge"]["t"])
    ctc["alpha_per_arm"] = 0.05
    ctc["semantics"] = "v2.1 fraction rank V=t/n_dev; decision identical to v2 raw-rank (common monotone transform)"
    dump_json(ctc, ROOT / "results/ctc_audit.json")
    print(json.dumps({"gate_decision": decision, "selected": selected, "alpha_arm": alpha_arm,
                      "arm_signal": {a: stats_per_arm[a].get("signal") for a in stats_per_arm},
                      "v31_trusts": v31_trusts, "ctc_trusts": ctc["trusts_primary"],
                      "ctc_t": {a: ctc[a]["t"] for a in ["cnn", "ridge"]}}, indent=1), flush=True)


def cmd_test():
    protocol = load_protocol()
    if (ROOT / "results/summary.json").exists():
        print("ONE-SHOT GUARD: summary.json exists; refusing re-evaluation")
        sys.exit(2)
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
    selected = gate["selected_arm"]
    arms_raw = {"cnn": cnn_raw, "ridge": ridge_raw, "random_n": None,
                "gated": cnn_raw if selected == "cnn" else ridge_raw}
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
    gated9 = cnn9 if selected == "cnn" else ridge9
    for b in range(REPLICATES):
        idx = resample_indices(rng, sizes, offsets, flat)
        bl = tl[idx]
        birank = boot_id_ranks(tids, idx)
        bperms = perms_matrix(len(bl), SEEDS)
        bov = oracle_value(bl, birank)
        boots["cnn"][b] = float((bov - bl[select_batch(cnn9[idx], birank, bperms)]).mean())
        boots["ridge"][b] = float((bov - bl[select_batch(ridge9[idx], birank, bperms)]).mean())
        boots["random_n"][b] = float((bov - bl[bperms[:, 0]]).mean())
        boots["gated"][b] = float((bov - bl[select_batch(gated9[idx], birank, bperms)]).mean())
        if (b + 1) % 1000 == 0:
            print(f"bootstrap {b + 1}/{REPLICATES}", flush=True)
    (ROOT / "results/boot").mkdir(parents=True, exist_ok=True)
    np.savez(ROOT / "results/boot/prospective.npz",
             boot_cnn=boots["cnn"], boot_ridge=boots["ridge"],
             boot_random=boots["random_n"], boot_gated=boots["gated"],
             reg_cnn=arm_regrets["cnn"], reg_ridge=arm_regrets["ridge"],
             reg_random=arm_regrets["random_n"], reg_gated=arm_regrets["gated"])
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

    def contrast(x, y):
        point = regs[x] - regs[y]
        dist = boots[x] - boots[y]
        ci = [float(x_) for x_ in np.percentile(dist, [2.5, 97.5])]
        p = sign_p(dist, REPLICATES)
        return {"delta": float(point), "ci95": ci, "p_two_sided_sign": float(p),
                "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05),
                "significant_benefit": bool(ci[1] < 0 and p < 0.05)}

    contrasts = {"cnn_minus_random": contrast("cnn", "random_n"),
                 "ridge_minus_random": contrast("ridge", "random_n"),
                 "gated_minus_random": contrast("gated", "random_n"),
                 "gated_minus_cnn": contrast("gated", "cnn"),
                 "cnn_minus_ridge": contrast("cnn", "ridge")}
    # perturbation guard on gated arm + jitter diagnostics (point estimates)
    sel_raw = arms_raw["gated"]
    gaps = np.diff(np.sort(np.unique(sel_raw)))
    min_gap = float(gaps[gaps > 0].min()) if len(gaps[gaps > 0]) else 0.0
    guard = {"selected_arm": selected, "min_nonzero_raw_gap": min_gap,
             "selection_invariance_certificate": bool(min_gap > 2e-10)}
    jitter_table = {}
    for name, raw in [("cnn", cnn_raw), ("ridge", ridge_raw)]:
        row = {}
        for eps in [1e-10, 1e-12]:
            u = np.array([int(hashlib.sha256((JITTER_SALT + i).encode()).hexdigest()[:16], 16) / 2**64 for i in tids])
            pert = raw + u * eps
            m, _ = mean_regret(tl, pert, irank, perms)
            row[f"rel_pct_jitter_{eps:g}"] = 100.0 * (random_mean - m) / random_mean
        jitter_table[name] = row
    if not guard["selection_invariance_certificate"]:
        rng_j = np.random.default_rng(BOOT_SEED)
        u_sel = np.array([int(hashlib.sha256((PERTURB_SALT + i).encode()).hexdigest()[:16], 16) / 2**64 for i in tids])
        sel_jit = sel_raw + u_sel * 1e-10
        boot_gated_j = np.empty(REPLICATES)
        boot_rand_j = np.empty(REPLICATES)
        for b in range(REPLICATES):
            idx = resample_indices(rng_j, sizes, offsets, flat)
            bl = tl[idx]
            birank = boot_id_ranks(tids, idx)
            bperms = perms_matrix(len(bl), SEEDS)
            bov = oracle_value(bl, birank)
            boot_gated_j[b] = float((bov - bl[select_batch(sel_jit[idx], birank, bperms)]).mean())
            boot_rand_j[b] = float((bov - bl[bperms[:, 0]]).mean())
        dist = boot_gated_j - boot_rand_j
        ci = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
        p = sign_p(dist, REPLICATES)
        contrasts["gated_minus_random"] = {"delta": float(boot_gated_j.mean() - boot_rand_j.mean()),
                                           "ci95": ci, "p_two_sided_sign": float(p),
                                           "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05),
                                           "significant_benefit": bool(ci[1] < 0 and p < 0.05),
                                           "jitter_1e-10_carried": True}
        guard["full_jitter_bootstrap"] = "performed (1e-10 keyed, carried through resampling)"
        np.savez(ROOT / "results/boot/prospective_jitter.npz", boot_gated_jitter=boot_gated_j, boot_random_jitter=boot_rand_j)
    mechanical_better = "cnn" if regs["cnn"] < regs["ridge"] else "ridge"
    ctc_selected_t = ctc[selected]["t"]
    V_sel = Fraction(ctc_selected_t, gate["n_dev"]) if ctc_selected_t is not None else None
    prefix_rescaled = math.ceil(V_sel * n) if V_sel is not None else None
    transfer_positive = bool(contrasts["cnn_minus_random"]["significant_benefit"]
                             and arm_results["cnn"]["relative_regret_reduction_pct"] >= 10.0)
    gated_positive = bool(contrasts["gated_minus_random"]["significant_benefit"]
                          and arm_results["gated"]["relative_regret_reduction_pct"] >= 10.0)
    gated_significant = bool(contrasts["gated_minus_random"]["significant_benefit"])
    # pre-registered predictions
    cnn_rho = arm_results["cnn"]["global_spearman"]
    P1 = bool(cnn_rho <= 0)
    P2 = bool(selected != "cnn")
    P3 = bool(gate["decision"] == "deploy" and gated_significant) if gate["decision"] == "deploy" else None
    cnn_sig_positive = bool(contrasts["cnn_minus_random"]["significant_benefit"])
    if gate["decision"] == "abstain":
        P6 = "correct_abstain" if (not cnn_sig_positive) else "conservative_cost"
    else:
        P6 = None
    summary = {
        "analysis_id": protocol["analysis_id"],
        "surface": protocol["surface"]["name"],
        "endpoint_semantics": protocol["surface"]["endpoint_semantics"],
        "prospective_disclosure": protocol["prospective_disclosure"],
        "protocol_sha256": sha256(PROTOCOL_PATH),
        "selection_selftest": selftest,
        "n_test": n, "test_clusters": len(cl_list),
        "gate": gate, "ctc": ctc,
        "ctc_selected_arm_t": ctc_selected_t,
        "ctc_t_over_n_test": (ctc_selected_t / n) if ctc_selected_t is not None else None,
        "ctc_V_selected": str(V_sel) if V_sel is not None else None,
        "ctc_deployment_prefix_rescaled": prefix_rescaled,
        "arms": arm_results, "contrasts": contrasts,
        "selected_arm": selected,
        "mechanical_better_arm": mechanical_better,
        "selected_better_arm_mechanical": bool(selected == mechanical_better),
        "perturbation_guard": guard, "jitter_point_sensitivity": jitter_table,
        "transfer_positive_S1_cnn": transfer_positive,
        "gated_significant": gated_significant,
        "gated_material_S1": gated_positive,
        "predictions": {"P1_cnn_rho_le_0": P1, "P2_gate_not_cnn": P2, "P3_deployed_significant": P3,
                        "P5_transfer_falsification_triggered": transfer_positive, "P6_abstain_correctness": P6},
        "success_rules": protocol["success_failure_rules"],
        "statistical_compute": "CPU float64; CUDA used exclusively for frozen CNN inference",
        "negative_results_retained": True,
    }
    dump_json(summary, ROOT / "results/summary.json")
    print(json.dumps({"decision": gate["decision"], "selected": selected,
                      "gated_significant": gated_significant, "gated_material_S1": gated_positive,
                      "transfer_positive_S1_cnn": transfer_positive,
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
    path = DATA / sec["file"]
    assert sha256(path) == sec["file_sha256"]
    df = pd.read_csv(path, sep="\t", float_precision="round_trip")
    ok = (df.Sequence.str[-35:-32] == "ATG") & ((df.Sequence.str.len() - 35) >= 50) & df["mean GFP intensity"].notna()
    c = df[ok].copy().reset_index(drop=True)
    c["win50"] = c.Sequence.str[-85:-35]
    c["label"] = c["mean GFP intensity"].astype(float)
    scores_cnn, _ = gpu_cnn_scores(c.win50.tolist())
    wz = np.load(ROOT / "derived/ridge_weights.npz")
    w = wz["w"]
    feats = np.stack([kmer_features(s) for s in c.Sequence.astype(str)])
    scores_ridge = feats @ w
    labels = c.label.to_numpy(dtype=float)
    ids = c.Sequence.tolist()
    hek = pd.read_csv(ROOT / "derived/eligible_full.tsv.gz", sep="\t", float_precision="round_trip")
    shared = set(c.Sequence) & set(hek.Sequence)
    sub = c[c.Sequence.isin(shared)].reset_index(drop=True)
    sm = c.Sequence.isin(shared).to_numpy()
    out = {"n_eligible": len(c), "n_shared_with_hek_eligible": len(sub),
           "cnn": {"spearman_all": float(stats.spearmanr(scores_cnn, labels).statistic),
                   "spearman_shared": float(stats.spearmanr(scores_cnn[sm], labels[sm]).statistic),
                   "tail_recall_decile": tail_recall(labels, np.round(scores_cnn, 9), ids)[0],
                   "score_span": float(scores_cnn.max() - scores_cnn.min())},
           "ridge_hek_trainonly": {"spearman_all": float(stats.spearmanr(scores_ridge, labels).statistic),
                                   "spearman_shared": float(stats.spearmanr(scores_ridge[sm], labels[sm]).statistic),
                                   "tail_recall_decile": tail_recall(labels, np.round(scores_ridge, 9), ids)[0]},
           "endpoint_quantiles": {str(q): float(np.quantile(labels, q)) for q in [0, 0.25, 0.5, 0.75, 0.95, 1.0]},
           "descriptive_only": True,
           "non_independence_disclosure": "shares sequences with HEK surface; not an independent surface"}
    summary = json.loads((ROOT / "results/summary.json").read_text())
    hek_cnn_rho = summary["arms"]["cnn"]["global_spearman"]
    out["P4_same_sign_as_hek_test_cnn"] = bool(np.sign(out["cnn"]["spearman_all"]) == np.sign(hek_cnn_rho))
    out["hek_test_cnn_spearman"] = hek_cnn_rho
    dump_json(out, ROOT / "results/secondary_cho.json")
    print(json.dumps(out, indent=1), flush=True)


def cmd_diagnosis():
    protocol = load_protocol()
    z = np.load(ROOT / "results/scores_all.npz")
    test = z["split"] == "test"
    tl = z["label"][test]
    tids = z["id"][test]
    cnn = z["s_cnn_raw"][test]
    ridge = z["s_ridge_raw"][test]
    uplen = np.array([len(s) - 35 for s in tids])
    raw_path = DATA / protocol["surface"]["file"]
    df = pd.read_csv(raw_path, sep="\t", float_precision="round_trip")
    df = df.set_index("Sequence")
    rep1 = df.loc[tids, "GFP intensity Rep#1"].to_numpy(dtype=float)
    rep2 = df.loc[tids, "GFP intensity Rep#2"].to_numpy(dtype=float)
    absdiff = np.abs(rep1 - rep2)
    absdiff = absdiff[np.isfinite(absdiff)]
    bands = np.floor(tl / 10.0) * 10
    vals, cnts = np.unique(bands, return_counts=True)
    modal_band = float(vals[cnts.argmax()])
    ceil_frac = float(((tl >= modal_band) & (tl < modal_band + 10)).mean())

    def eta2(groups, y):
        grand = y.mean()
        ss_between = sum(len(g) * (y[g].mean() - grand) ** 2 for g in groups.values())
        ss_total = ((y - grand) ** 2).sum()
        return float(ss_between / ss_total)

    len_bins = {}
    for i, L in enumerate(uplen):
        b = f"{(L // 10) * 10}-{(L // 10) * 10 + 9}"
        len_bins.setdefault(b, []).append(i)
    len_bins = {k: np.array(v) for k, v in len_bins.items()}
    suff = {}
    for i, s in enumerate(tids):
        suff.setdefault(s[-50:], []).append(i)
    suff = {k: np.array(v) for k, v in suff.items()}
    wz = np.load(ROOT / "derived/ridge_weights.npz")
    w = wz["w"]
    idx4 = np.argsort(w[:256])
    decode = lambda c: "".join("ACGT"[(c >> (2 * (3 - j))) & 3] for j in range(4))
    out = {"descriptive_only": True,
           "n_test": int(len(tl)),
           "endpoint_quantiles": {str(q): float(np.quantile(tl, q)) for q in [0, 0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 1.0]},
           "modal_10unit_band": modal_band, "modal_band_fraction": ceil_frac,
           "replicate_absdiff_median": float(np.median(absdiff)), "replicate_absdiff_p90": float(np.quantile(absdiff, 0.9)),
           "eta2_upstream_length_bin": eta2(len_bins, tl),
           "eta2_suffix50": eta2(suff, tl),
           "cnn_mean_by_length_bin": {k: float(cnn[v].mean()) for k, v in sorted(len_bins.items())},
           "endpoint_mean_by_length_bin": {k: float(tl[v].mean()) for k, v in sorted(len_bins.items())},
           "cnn_spearman_test": float(stats.spearmanr(cnn, tl).statistic),
           "ridge_spearman_test": float(stats.spearmanr(ridge, tl).statistic),
           "ridge_top_positive_4mers": [(decode(int(i)), float(w[i])) for i in idx4[-10:][::-1]],
           "ridge_top_negative_4mers": [(decode(int(i)), float(w[i])) for i in idx4[:10]]}
    dump_json(out, ROOT / "results/boundary_diagnosis.json")
    print(json.dumps({k: out[k] for k in ["modal_10unit_band", "modal_band_fraction", "eta2_upstream_length_bin",
                                          "eta2_suffix50", "cnn_spearman_test", "ridge_spearman_test"]}, indent=1), flush=True)


def cmd_all():
    cmd_audit()
    cmd_scores()
    cmd_test()
    cmd_secondary()
    cmd_diagnosis()
    protocol = load_protocol()
    for p, h in protocol["inputs_sha256"].items():
        assert sha256(p) == h, "input hash changed after run: " + p
    dump_json({"input_manifest_invariance": "PASS", "rechecked_after_run": True},
              ROOT / "results/input_manifest_after.json")


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else "all"
    {"audit": cmd_audit, "scores": cmd_scores, "test": cmd_test,
     "secondary": cmd_secondary, "diagnosis": cmd_diagnosis, "all": cmd_all}[cmd]()


if __name__ == "__main__":
    sys.exit(main())