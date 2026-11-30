#!/usr/bin/env python3
"""RGS v3: degeneracy-aware gate over all 14 frozen surfaces (read-only reuse).

Protocol: checks/v11_methods/rgs_v3_frozen_protocol.json (SHA-256 frozen before compute).
Commands:
  frames     build/reuse per-surface dev+test frames, input manifest, dev-gate bitwise anchors
  gates      degeneracy detection + tie-neutral recall + gate_v3 decisions (dev only, before test)
  test NAME  frozen-caliber test point anchor + tie-robust bootstrap + perturbation sensitivity
  summarize  delivery table + success rules + prediction checks
  all        frames -> gates -> test each -> summarize
"""
import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_rgs_v3"
PROTOCOL_PATH = HERE / "rgs_v3_frozen_protocol.json"

import run_rgs_multisurface as V1
import run_rgs_multisurface_v2 as V2
import esm_common as E

V1_SEEDS = list(range(20261129, 20261329))
ESM_SEEDS = list(range(20261130, 20261330))
BOOT_SEEDS = {"defined_tcell_r1": 20261260, "defined_tcell_r2": 20261261,
              "n50_hek293t_r1": 20261262, "defined_hepg2_r1": 20261263,
              "cao_pc3": 20261264, "gse349290": 20261265, "ogden": 20261266,
              "gse304851_gck": 20261281, "scenario_gb1": 20261412,
              "scenario_gfp": 20261422, "scenario_aav9": 20261432,
              "cao_pc3_upgrade": 20261215, "gba1_esm": 20261131, "rad51d_esm": 20261132}
TIE4 = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden"]
V1_REBUILD = {"n50_hek293t_r1": 20261252, "cao_pc3": 20261254, "gse349290": 20261255}
V2_SURFACES = ["gse304851_gck", "scenario_gb1", "scenario_gfp", "scenario_aav9", "cao_pc3_upgrade"]
ESM_SURFACES = {"gba1_esm": "gba1", "rad51d_esm": "rad51d"}
SURFACES = TIE4 + list(V1_REBUILD) + V2_SURFACES + list(ESM_SURFACES)
DEGEN_THRESHOLD = 0.5
REPLICATES = 5000


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def protocol_digest():
    return sha256(PROTOCOL_PATH)


def assert_protocol():
    recorded = ROOT / "protocol/protocol_sha256.txt"
    assert recorded.exists(), "protocol must be frozen (hash written) before compute"
    assert recorded.read_text().strip() == protocol_digest(), "protocol changed after freeze"


# ---------------------------------------------------------------------------
# Frame construction (read-only)
# ---------------------------------------------------------------------------

def frame_from_arrays(origin, dev_id, dev_label, dev_p, dev_f,
                      test_id, test_label, test_cluster, test_p, test_f):
    return {"origin": origin,
            "dev_id": np.asarray(dev_id, dtype=str), "dev_label": np.asarray(dev_label, dtype=float),
            "dev_primary": np.asarray(dev_p, dtype=float), "dev_fallback": np.asarray(dev_f, dtype=float),
            "test_id": np.asarray(test_id, dtype=str), "test_label": np.asarray(test_label, dtype=float),
            "test_cluster": np.asarray(test_cluster), "test_primary": np.asarray(test_p, dtype=float),
            "test_fallback": np.asarray(test_f, dtype=float)}


def build_tie4(name):
    base = TEAMS / "paper1_tie_robust_audit_v1/results"
    dev = pd.read_csv(base / f"{name}_dev_frame.tsv.gz", sep="\t", float_precision="round_trip")
    test = pd.read_csv(base / f"{name}_test_frame.tsv.gz", sep="\t", float_precision="round_trip")
    return frame_from_arrays("v1", dev["id"], dev["label"], dev["proxy"], dev["ridge"],
                             test["id"], test["label"], test["cluster"].astype(str),
                             test["proxy"], test["ridge"])


def v1_split_and_fallback(frame, seed_split):
    clusters_sorted = sorted(frame["cluster"].unique(),
                             key=lambda c: hashlib.sha256(f"{seed_split}:{c}".encode()).hexdigest())
    n_cl = len(clusters_sorted)
    n_train = int(round(n_cl * 0.5))
    n_dev = int(round(n_cl * 0.25))
    train_clusters = set(clusters_sorted[:n_train])
    dev_clusters = set(clusters_sorted[n_train:n_train + n_dev])
    train_mask = frame["cluster"].isin(train_clusters).to_numpy()
    dev_mask = frame["cluster"].isin(dev_clusters).to_numpy()
    test_mask = ~(train_mask | dev_mask)
    labels = frame["label"].to_numpy(dtype=float)
    name = frame.attrs.get("name", "")
    if name in ("cao_pc3", "gse349290"):
        features = np.stack([V1.kmer_features(s) for s in frame["sequence"].astype(str)])
    else:
        maxlen = max(len(s) for s in frame["sequence"])
        features = np.zeros((len(frame), 4 * maxlen), dtype=np.float32)
        for i, s in enumerate(frame["sequence"]):
            for j, ch in enumerate(s):
                if ch in V1.BASES:
                    features[i, j * 4 + V1.BASES[ch]] = 1.0
    train_genes = frame.loc[train_mask, "cluster"].to_numpy()
    select_rank = np.asarray([hashlib.sha256(f"{seed_split + 1}:{c}".encode()).hexdigest() for c in train_genes])
    order = np.argsort(select_rank, kind="stable")
    cut = int(0.8 * len(order))
    best_alpha, best_mse = None, float("inf")
    for alpha in V1.ALPHAS:
        w = V1.ridge_fit(features[train_mask][order[:cut]], labels[train_mask][order[:cut]], alpha)
        mse = float(np.mean((features[train_mask][order[cut:]] @ w - labels[train_mask][order[cut:]]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    w = V1.ridge_fit(features[train_mask], labels[train_mask], best_alpha)
    ridge_all = features @ w
    return train_mask, dev_mask, test_mask, ridge_all, best_alpha


def build_v1_rebuild(name, device):
    seed_split = V1_REBUILD[name]
    if name == "n50_hek293t_r1":
        frame = V1.load_mrna(name)
    elif name == "cao_pc3":
        frame = V1.load_cao()
    else:
        frame = V1.load_gse()
        frame["proxy"] = V1.score_frozen(frame, "kmer", device)
    frame.attrs["name"] = name
    train_mask, dev_mask, test_mask, ridge_all, alpha = v1_split_and_fallback(frame, seed_split)
    out = frame_from_arrays("v1",
                            frame["id"].to_numpy()[dev_mask], frame["label"].to_numpy()[dev_mask],
                            frame["proxy"].to_numpy()[dev_mask], ridge_all[dev_mask],
                            frame["id"].to_numpy()[test_mask], frame["label"].to_numpy()[test_mask],
                            frame["cluster"].astype(str).to_numpy()[test_mask],
                            frame["proxy"].to_numpy()[test_mask], ridge_all[test_mask])
    out["fallback_alpha"] = alpha
    return out


def build_v2(name):
    z = np.load(TEAMS / f"paper1_rgs_multisurface_v2/results/cache/{name}.npz", allow_pickle=True)
    split = z["split"].astype(str)
    dev_mask, test_mask = split == "dev", split == "test"
    out = frame_from_arrays("v2", z["id"][dev_mask], z["label"][dev_mask],
                            z["proxy"][dev_mask], z["ridge"][dev_mask],
                            z["id"][test_mask], z["label"][test_mask],
                            z["cluster"][test_mask].astype(str),
                            z["proxy"][test_mask], z["ridge"][test_mask])
    gate = json.loads((TEAMS / f"paper1_rgs_multisurface_v2/results/cache/{name}_gate.json").read_text())
    out["fallback_alpha"] = gate["ridge_alpha"]
    return out


def build_esm(name):
    key = ESM_SURFACES[name]
    z = np.load(TEAMS / f"paper1_{key}_esm_v1/results/test_scores.npz", allow_pickle=True)
    out = frame_from_arrays("esm", z["dev_ids"], z["dev_labels"], z["s_esm_dev"], z["s_onehot_dev"],
                            z["test_ids"], z["test_labels"], z["test_pos"],
                            z["s_esm"], z["s_onehot"])
    sm = json.loads((TEAMS / f"paper1_{key}_esm_v1/results/summary.json").read_text())
    out["fallback_alpha"] = sm["alpha"]["onehot"]
    out["primary_alpha"] = sm["alpha"]["esm"]
    return out


def save_frame(name, fr):
    d = ROOT / "results/frames"
    d.mkdir(parents=True, exist_ok=True)
    np.savez(d / f"{name}.npz", **{k: v for k, v in fr.items() if isinstance(v, np.ndarray)},
             origin=fr["origin"], fallback_alpha=fr.get("fallback_alpha", -1.0),
             primary_alpha=fr.get("primary_alpha", -1.0))


def load_frame(name):
    z = np.load(ROOT / f"results/frames/{name}.npz", allow_pickle=True)
    fr = {k: z[k] for k in z.files}
    fr["origin"] = str(fr["origin"])
    return fr


def input_paths():
    paths = [TEAMS / "paper1_rgs_multisurface_v1/results/summary.json",
             TEAMS / "paper1_rgs_multisurface_v2/results/summary.json",
             TEAMS / "paper1_rgs_multisurface_v2/audit/gate_audit.json"]
    for n in TIE4:
        paths += [TEAMS / f"paper1_tie_robust_audit_v1/results/{n}_dev_frame.tsv.gz",
                  TEAMS / f"paper1_tie_robust_audit_v1/results/{n}_test_frame.tsv.gz"]
    for n in V2_SURFACES:
        paths += [TEAMS / f"paper1_rgs_multisurface_v2/results/cache/{n}.npz",
                  TEAMS / f"paper1_rgs_multisurface_v2/results/cache/{n}_gate.json",
                  TEAMS / f"paper1_rgs_multisurface_v2/results/{n}.json"]
    for key in ESM_SURFACES.values():
        paths += [TEAMS / f"paper1_{key}_esm_v1/results/test_scores.npz",
                  TEAMS / f"paper1_{key}_esm_v1/results/summary.json"]
    paths += [HERE / "run_rgs_multisurface.py", HERE / "run_rgs_multisurface_v2.py", HERE / "esm_common.py"]
    return paths


# ---------------------------------------------------------------------------
# Origin-caliber dev gate reproduction (bitwise anchors)
# ---------------------------------------------------------------------------

def origin_dev_gate(name, fr):
    origin = fr["origin"]
    dl, dp, df = fr["dev_label"], fr["dev_primary"], fr["dev_fallback"]
    dids = fr["dev_id"].tolist()
    if origin in ("v1", "v2"):
        mod = V1 if origin == "v1" else V2
        seeds = V1_SEEDS
        perms = [mod.order_for_seed(len(dl), s) for s in seeds]
        p_recall = mod.tail_recall(dl, dp)
        f_recall = mod.tail_recall(dl, df)
        p_dev = float(mod.selected_regrets(dl, dp, dids, perms).mean())
        f_dev = float(mod.selected_regrets(dl, df, dids, perms).mean())
    else:
        seeds = ESM_SEEDS
        perms = [E.order_for_seed(len(dl), s) for s in seeds]
        p_recall = E.tail_recall(dl, E.tie_robust(dp), dids)
        f_recall = E.tail_recall(dl, E.tie_robust(df), dids)
        p_dev = float(E.selected_regrets(dl, E.tie_robust(dp), dids, perms)[0].mean())
        f_dev = float(E.selected_regrets(dl, E.tie_robust(df), dids, perms)[0].mean())
    return {"proxy_recall": p_recall, "ridge_recall": f_recall,
            "proxy_dev_regret": p_dev, "ridge_dev_regret": f_dev,
            "gate_trusts": bool(p_recall > f_recall and p_dev < f_dev)}


def frozen_gate_reference(name):
    if name in TIE4 or name in V1_REBUILD:
        v1 = json.loads((TEAMS / "paper1_rgs_multisurface_v1/results/summary.json").read_text())
        g = v1["surfaces"][name]["gate"]
        return {"proxy_recall": g["proxy_recall"], "ridge_recall": g["ridge_recall"],
                "proxy_dev_regret": g["proxy_dev_regret"], "ridge_dev_regret": g["ridge_dev_regret"],
                "gate_trusts": g["gate_trusts"], "source": "v1_summary"}
    if name in V2_SURFACES:
        g = json.loads((TEAMS / "paper1_rgs_multisurface_v2/audit/gate_audit.json").read_text())["surfaces"][name]
        return {"proxy_recall": g["proxy_recall"], "ridge_recall": g["ridge_recall"],
                "proxy_dev_regret": g["proxy_dev_regret"], "ridge_dev_regret": g["ridge_dev_regret"],
                "gate_trusts": g["gate_trusts"], "source": "v2_gate_audit"}
    key = ESM_SURFACES[name]
    g = json.loads((TEAMS / f"paper1_{key}_esm_v1/results/summary.json").read_text())["gate"]
    return {"proxy_recall": g["esm_tail_recall"], "ridge_recall": g["onehot_tail_recall"],
            "proxy_dev_regret": g["esm_dev_regret"], "ridge_dev_regret": g["onehot_dev_regret"],
            "gate_trusts": g["trusts_esm"], "source": "esm_summary"}


# ---------------------------------------------------------------------------
# Degeneracy + tie-neutral recall + gate v3
# ---------------------------------------------------------------------------

def degeneracy(scores):
    s9 = np.round(scores, 9)
    vals, counts = np.unique(s9, return_counts=True)
    n = len(scores)
    max_frac = float(counts.max() / n)
    return {"n_dev": int(n), "n_unique9": int(len(vals)), "unique_ratio9": float(len(vals) / n),
            "max_tie_group9": int(counts.max()), "max_tie_frac9": max_frac,
            "degenerate": bool(max_frac >= DEGEN_THRESHOLD)}


def true_top_indices(labels, ids, origin):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    if origin == "esm":
        tt = sorted(range(n), key=lambda i: (-labels[i], ids[i], i))[:k]
    else:
        tt = np.argsort(-labels, kind="stable")[:k].tolist()
    return k, tt


def tie_neutral_recall(labels, scores, ids, origin):
    """Analytic E[top-k recall] under uniform random tie-breaking within round9 groups."""
    k, tt = true_top_indices(labels, ids, origin)
    n = len(labels)
    s9 = np.round(scores, 9)
    order = np.argsort(-s9, kind="stable")
    is_tt = np.zeros(n, dtype=bool)
    is_tt[tt] = True
    vals = s9[order]
    tt_sorted = is_tt[order]
    rem = k
    acc = 0.0
    i = 0
    while i < n and rem > 0:
        j = i + 1
        while j < n and vals[j] == vals[i]:
            j += 1
        g = j - i
        t = int(tt_sorted[i:j].sum())
        if g <= rem:
            acc += t
            rem -= g
        else:
            acc += rem * t / g
            rem = 0
        i = j
    return acc / k


def gate_v3(name, fr):
    origin = fr["origin"]
    dl, dp, df = fr["dev_label"], fr["dev_primary"], fr["dev_fallback"]
    dids = fr["dev_id"].tolist()
    frozen = origin_dev_gate(name, fr)
    deg_p, deg_f = degeneracy(dp), degeneracy(df)
    tn_p = tie_neutral_recall(dl, dp, dids, origin)
    tn_f = tie_neutral_recall(dl, df, dids, origin)
    if deg_p["degenerate"] and deg_f["degenerate"]:
        trusts = False
        rule = "both_degenerate_reject"
        rp, rf = tn_p, tn_f
    else:
        rp = tn_p if deg_p["degenerate"] else frozen["proxy_recall"]
        rf = tn_f if deg_f["degenerate"] else frozen["ridge_recall"]
        trusts = bool(rp > rf and frozen["proxy_dev_regret"] < frozen["ridge_dev_regret"])
        rule = ("primary_degenerate_tie_neutral" if deg_p["degenerate"]
                else "fallback_degenerate_tie_neutral" if deg_f["degenerate"]
                else "both_non_degenerate_frozen")
    return {"surface": name, "origin": origin,
            "degeneracy_primary": deg_p, "degeneracy_fallback": deg_f,
            "frozen_recall_primary": frozen["proxy_recall"], "frozen_recall_fallback": frozen["ridge_recall"],
            "tie_neutral_recall_primary": tn_p, "tie_neutral_recall_fallback": tn_f,
            "recall_v3_primary": rp, "recall_v3_fallback": rf,
            "dev_regret_primary": frozen["proxy_dev_regret"], "dev_regret_fallback": frozen["ridge_dev_regret"],
            "frozen_gate_trusts": frozen["gate_trusts"], "gate_v3_trusts": trusts,
            "rule_applied": rule,
            "decision_changed": bool(trusts != frozen["gate_trusts"])}


# ---------------------------------------------------------------------------
# Tie-robust test evaluation (vectorized lexsort selection)
# ---------------------------------------------------------------------------

def id_ranks(ids):
    return np.unique(np.asarray(ids, dtype=str), return_inverse=True)[1]


def select_batch(scores9, irank, perms, cap=16):
    prefix = perms[:, :cap]
    keys = (prefix, irank[prefix], -scores9[prefix])
    order = np.lexsort(keys, axis=1)
    return prefix[np.arange(len(perms)), order[:, 0]]


def selection_selftest():
    rng = np.random.default_rng(20261130)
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


def oracle_value(labels, irank):
    idx = int(np.lexsort((np.arange(len(labels)), irank, -labels))[0])
    return float(labels[idx])


def cluster_index(clusters):
    if np.issubdtype(np.asarray(clusters).dtype, np.integer):
        cl_list = sorted(set(clusters.tolist()))
    else:
        cl_list = sorted(set(np.asarray(clusters).astype(str).tolist()))
    rows_map = {}
    for i, c in enumerate(clusters):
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


def perms_matrix(n, seeds):
    return np.stack([np.random.default_rng(s).permutation(n) for s in seeds])


def boot_id_ranks(test_ids, indices):
    b_ids = np.char.add(np.char.add(np.asarray(test_ids, dtype=str)[indices], "#"),
                        np.arange(len(indices)).astype(str))
    return np.unique(b_ids, return_inverse=True)[1]


def evaluate_surface(name, fr, gate):
    origin = fr["origin"]
    seeds = ESM_SEEDS if origin == "esm" else V1_SEEDS
    tl = fr["test_label"]
    tids = fr["test_id"].tolist()
    n = len(tl)
    raw_p, raw_f = fr["test_primary"], fr["test_fallback"]

    # --- frozen-caliber test point anchor (origin estimator, raw or round9 per origin) ---
    if origin == "v1":
        mod = V1
        sp, sf = raw_p, raw_f
        perms_list = [mod.order_for_seed(n, s) for s in seeds]
        reg_p = mod.selected_regrets(tl, sp, tids, perms_list)
        reg_f = mod.selected_regrets(tl, sf, tids, perms_list)
        reg_r = mod.selected_regrets(tl, None, tids, perms_list)
    elif origin == "v2":
        mod = V2
        sp, sf = raw_p, raw_f
        perms_list = [mod.order_for_seed(n, s) for s in seeds]
        ov = tl[mod.oracle_index(tl, tids)]
        reg_p = mod.selected_regrets(tl, sp, tids, perms_list, ov)
        reg_f = mod.selected_regrets(tl, sf, tids, perms_list, ov)
        reg_r = mod.selected_regrets(tl, None, tids, perms_list, ov)
    else:
        sp, sf = E.tie_robust(raw_p), E.tie_robust(raw_f)
        perms_list = [E.order_for_seed(n, s) for s in seeds]
        reg_p = E.selected_regrets(tl, sp, tids, perms_list)[0]
        reg_f = E.selected_regrets(tl, sf, tids, perms_list)[0]
        reg_r = E.selected_regrets(tl, None, tids, perms_list)[0]
    frozen_means = frozen_test_arm_means(name)
    anchor = {"primary_diff": abs(float(reg_p.mean()) - frozen_means["primary"]),
              "fallback_diff": abs(float(reg_f.mean()) - frozen_means["fallback"]),
              "random_diff": abs(float(reg_r.mean()) - frozen_means["random"])}
    assert max(anchor.values()) < 1e-9, f"{name}: frozen test point anchor failed {anchor}"

    # --- tie-robust caliber ---
    p9, f9 = np.round(raw_p, 9), np.round(raw_f, 9)
    irank = id_ranks(tids)
    perms = perms_matrix(n, seeds)
    ov = oracle_value(tl, irank)
    chosen_p = select_batch(p9, irank, perms)
    chosen_f = select_batch(f9, irank, perms)
    chosen_r = perms[:, 0]
    arm_regrets = {"blind_proxy": ov - tl[chosen_p], "fallback": ov - tl[chosen_f],
                   "random": ov - tl[chosen_r]}
    # selection identity vs frozen caliber (regret arrays bitwise)
    same_selection = {"primary": bool(np.array_equal(arm_regrets["blind_proxy"], reg_p)),
                      "fallback": bool(np.array_equal(arm_regrets["fallback"], reg_f)),
                      "random": bool(np.array_equal(arm_regrets["random"], reg_r))}

    cl_list, cl_sizes, cl_offsets, cl_flat = cluster_index(fr["test_cluster"])
    rng = np.random.default_rng(BOOT_SEEDS[name])
    boot = {a: np.empty(REPLICATES) for a in arm_regrets}
    for b in range(REPLICATES):
        idx = resample_indices(rng, cl_sizes, cl_offsets, cl_flat)
        bl = tl[idx]
        birank = boot_id_ranks(tids, idx)
        bperms = perms_matrix(len(bl), seeds)
        bov = oracle_value(bl, birank)
        boot["blind_proxy"][b] = float((bov - bl[select_batch(p9[idx], birank, bperms)]).mean())
        boot["fallback"][b] = float((bov - bl[select_batch(f9[idx], birank, bperms)]).mean())
        boot["random"][b] = float((bov - bl[bperms[:, 0]]).mean())
        if (b + 1) % 1000 == 0:
            print(f"[{name}] bootstrap {b + 1}/{REPLICATES}", flush=True)

    random_mean = float(arm_regrets["random"].mean())

    def arm_summary(reg, bt):
        m = float(reg.mean())
        return {"mean_regret": m, "relative_regret_reduction_pct": 100.0 * (random_mean - m) / random_mean,
                "regret_ci95": [float(x) for x in np.percentile(bt, [2.5, 97.5])]}

    def contrast(reg_a, bt_a, reg_b, bt_b):
        point = float(reg_b.mean() - reg_a.mean())
        dist = bt_b - bt_a
        ci = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
        p = float(V1.sign_p(dist, REPLICATES))
        return {"delta": point, "ci95": ci, "p": p,
                "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}

    trusts = gate["gate_v3_trusts"]
    frozen_trusts = gate["frozen_gate_trusts"]
    rgs_reg = arm_regrets["blind_proxy"] if trusts else arm_regrets["fallback"]
    rgs_boot = boot["blind_proxy"] if trusts else boot["fallback"]
    frz_reg = arm_regrets["blind_proxy"] if frozen_trusts else arm_regrets["fallback"]
    frz_boot = boot["blind_proxy"] if frozen_trusts else boot["fallback"]
    other_reg = arm_regrets["fallback"] if trusts else arm_regrets["blind_proxy"]
    other_boot = boot["fallback"] if trusts else boot["blind_proxy"]

    c_rgs = contrast(arm_regrets["random"], boot["random"], rgs_reg, rgs_boot)
    result = {
        "surface": name, "origin": origin, "test_constructs": n, "test_clusters": len(cl_list),
        "protocol_sha256": protocol_digest(),
        "gate": gate,
        "frozen_test_point_anchor": anchor,
        "tie_robust_selection_identity_vs_frozen": same_selection,
        "test_degeneracy": {"primary": degeneracy(raw_p), "fallback": degeneracy(raw_f)},
        "arms": {"blind_proxy": arm_summary(arm_regrets["blind_proxy"], boot["blind_proxy"]),
                 "fallback": arm_summary(arm_regrets["fallback"], boot["fallback"]),
                 "random": arm_summary(arm_regrets["random"], boot["random"]),
                 "rgs_v3": arm_summary(rgs_reg, rgs_boot),
                 "rgs_frozen": arm_summary(frz_reg, frz_boot)},
        "contrasts": {"rgs_v3_minus_random": c_rgs,
                      "rgs_frozen_minus_random": contrast(arm_regrets["random"], boot["random"], frz_reg, frz_boot),
                      "rgs_v3_minus_other_arm": contrast(other_reg, other_boot, rgs_reg, rgs_boot),
                      "blind_proxy_minus_random": contrast(arm_regrets["random"], boot["random"],
                                                           arm_regrets["blind_proxy"], boot["blind_proxy"]),
                      "fallback_minus_random": contrast(arm_regrets["random"], boot["random"],
                                                        arm_regrets["fallback"], boot["fallback"])},
        "gate_v3_selected_better_arm": bool(float(rgs_reg.mean()) <= float(other_reg.mean())),
        "significant_benefit_v3": bool(c_rgs["ci95"][1] < 0 and c_rgs["p"] < 0.05),
        "material_benefit_v3": bool(arm_summary(rgs_reg, rgs_boot)["relative_regret_reduction_pct"] >= 10.0
                                    and c_rgs["ci95"][1] < 0 and c_rgs["p"] < 0.05
                                    and not name.startswith("cao")),
        "bootstrap_replicates": REPLICATES, "bootstrap_seed": BOOT_SEEDS[name],
        "algorithm_seeds": len(seeds),
    }

    # --- perturbation sensitivity (1e-10, sha256-id-keyed, carried through resampling) ---
    sel_raw = raw_p if trusts else raw_f
    uniq = np.unique(sel_raw)
    gaps = np.diff(uniq)
    min_gap = float(gaps[gaps > 0].min()) if np.any(gaps > 0) else 0.0
    if min_gap > 2e-10:
        result["perturbation_1e-10"] = {"mode": "selection_invariance_certificate",
                                        "min_nonzero_raw_gap": min_gap,
                                        "note": "jitter +/-1e-10 cannot change any BoN selection; delta/CI/p identical"}
    else:
        u = np.asarray([int(hashlib.sha256(f"rgsv3-perturb:{i}".encode()).hexdigest()[:16], 16) / 2**64 - 0.5
                        for i in tids])
        jit = 1e-10 * u
        sel_j = (raw_p + jit) if trusts else (raw_f + jit)
        reg_j = ov - tl[select_batch(sel_j, irank, perms)]  # no rounding: jitter breaks ties
        boot_j = np.empty(REPLICATES)
        rng2 = np.random.default_rng(BOOT_SEEDS[name])
        for b in range(REPLICATES):
            idx = resample_indices(rng2, cl_sizes, cl_offsets, cl_flat)
            bl = tl[idx]
            birank = boot_id_ranks(tids, idx)
            bperms = perms_matrix(len(bl), seeds)
            bov = oracle_value(bl, birank)
            boot_j[b] = float((bov - bl[select_batch(sel_j[idx], birank, bperms)]).mean())
        cj = contrast(arm_regrets["random"], boot["random"], reg_j, boot_j)
        result["perturbation_1e-10"] = {"mode": "full_bootstrap", "min_nonzero_raw_gap": min_gap,
                                        "rgs_v3_perturbed_minus_random": cj,
                                        "relative_regret_reduction_pct": 100.0 * (random_mean - float(reg_j.mean())) / random_mean}
        np.savez(ROOT / f"results/boot/{name}_perturb.npz", boot_j=boot_j, reg_j=reg_j)

    bd = ROOT / "results/boot"
    bd.mkdir(parents=True, exist_ok=True)
    np.savez(bd / f"{name}.npz",
             boot_proxy=boot["blind_proxy"], boot_fallback=boot["fallback"], boot_random=boot["random"],
             reg_proxy=arm_regrets["blind_proxy"], reg_fallback=arm_regrets["fallback"],
             reg_random=arm_regrets["random"],
             reg_proxy_frozen_caliber=reg_p, reg_fallback_frozen_caliber=reg_f, reg_random_frozen_caliber=reg_r)
    return result


def frozen_test_arm_means(name):
    if name in TIE4 or name in V1_REBUILD:
        s = json.loads((TEAMS / "paper1_rgs_multisurface_v1/results/summary.json").read_text())["surfaces"][name]
        return {"primary": s["arms"]["blind_proxy"]["mean_regret"],
                "fallback": s["arms"]["ridge"]["mean_regret"],
                "random": s["arms"]["random"]["mean_regret"]}
    if name in V2_SURFACES:
        s = json.loads((TEAMS / f"paper1_rgs_multisurface_v2/results/{name}.json").read_text())
        return {"primary": s["arms"]["blind_proxy"]["mean_regret"],
                "fallback": s["arms"]["ridge"]["mean_regret"],
                "random": s["arms"]["random"]["mean_regret"]}
    key = ESM_SURFACES[name]
    s = json.loads((TEAMS / f"paper1_{key}_esm_v1/results/summary.json").read_text())
    return {"primary": s["arms"]["esm"]["mean_regret"],
            "fallback": s["arms"]["onehot"]["mean_regret"],
            "random": s["arms"]["random"]["mean_regret"]}


# ---------------------------------------------------------------------------
# Commands
# ---------------------------------------------------------------------------

def cmd_frames(only=None):
    assert_protocol()
    manifest = {str(p): sha256(p) for p in input_paths()}
    dump_json(manifest, ROOT / "results/input_manifest.json")
    device = None
    anchor_path = ROOT / "audit/frame_anchors.json"
    anchors = json.loads(anchor_path.read_text()) if anchor_path.exists() else {}
    todo = [n for n in SURFACES if only is None or n in only]
    for name in todo:
        if name in TIE4:
            fr = build_tie4(name)
        elif name in V1_REBUILD:
            if name == "gse349290":
                if device is None:
                    device = V2.cuda_setup()
                V2.wait_cuda_memory()
                fr = V2.with_cuda_retry(build_v1_rebuild, name, device)
            else:
                fr = build_v1_rebuild(name, None)
        elif name in V2_SURFACES:
            fr = build_v2(name)
        else:
            fr = build_esm(name)
        save_frame(name, fr)
        got = origin_dev_gate(name, fr)
        want = frozen_gate_reference(name)
        diffs = {k: abs(got[k] - want[k]) for k in ("proxy_recall", "ridge_recall", "proxy_dev_regret", "ridge_dev_regret")}
        ok = all(v == 0.0 for v in diffs.values()) and got["gate_trusts"] == want["gate_trusts"]
        anchors[name] = {"bitwise": ok, "diffs": diffs, "source": want["source"],
                         "n_dev": len(fr["dev_label"]), "n_test": len(fr["test_label"])}
        assert ok, f"{name}: dev gate anchor mismatch {anchors[name]}"
        print(f"[frames] {name}: dev gate bitwise anchor PASS (n_dev={len(fr['dev_label'])}, n_test={len(fr['test_label'])})", flush=True)
    dump_json(anchors, anchor_path)
    after = {str(p): sha256(p) for p in input_paths()}
    assert after == manifest, "input artifacts modified during frames stage"
    dump_json(after, ROOT / "results/input_manifest_after_frames.json")
    print(f"frames stage complete ({len(todo)} surfaces); inputs unchanged", flush=True)


def cmd_gates():
    assert_protocol()
    audit = {"analysis_id": "paper1_rgs_v3", "stage": "degeneracy_aware_gate_before_test",
             "protocol_sha256": protocol_digest(), "degeneracy_threshold": DEGEN_THRESHOLD,
             "selftest": selection_selftest(), "surfaces": {}}
    for name in SURFACES:
        fr = load_frame(name)
        g = gate_v3(name, fr)
        audit["surfaces"][name] = g
        print(json.dumps({name: {"deg_p": g["degeneracy_primary"]["degenerate"],
                                 "deg_f": g["degeneracy_fallback"]["degenerate"],
                                 "frozen": g["frozen_gate_trusts"], "v3": g["gate_v3_trusts"],
                                 "rule": g["rule_applied"],
                                 "recall_v3": [round(g["recall_v3_primary"], 4), round(g["recall_v3_fallback"], 4)]}}, indent=1), flush=True)
    dump_json(audit, ROOT / "audit/gate_audit.json")
    print("gate_v3 audit written before any test evaluation", flush=True)


def cmd_test(name):
    assert_protocol()
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    gate = json.loads((ROOT / "audit/gate_audit.json").read_text())["surfaces"][name]
    fr = load_frame(name)
    result = evaluate_surface(name, fr, gate)
    dump_json(result, ROOT / f"results/{name}.json")
    print(json.dumps({name: {"v3_trusts": gate["gate_v3_trusts"],
                             "better": result["gate_v3_selected_better_arm"],
                             "rel_pct": round(result["arms"]["rgs_v3"]["relative_regret_reduction_pct"], 3),
                             "rgs_v3_minus_random": result["contrasts"]["rgs_v3_minus_random"],
                             "perturb_mode": result["perturbation_1e-10"]["mode"]}}, indent=1), flush=True)


def cmd_summarize():
    assert_protocol()
    audit = json.loads((ROOT / "audit/gate_audit.json").read_text())["surfaces"]
    rows = []
    for name in SURFACES:
        r = json.loads((ROOT / f"results/{name}.json").read_text())
        g = audit[name]
        c = r["contrasts"]["rgs_v3_minus_random"]
        rows.append({"surface": name, "origin": r["origin"],
                     "deg_primary": g["degeneracy_primary"]["degenerate"],
                     "deg_fallback": g["degeneracy_fallback"]["degenerate"],
                     "max_tie_frac_primary": g["degeneracy_primary"]["max_tie_frac9"],
                     "max_tie_frac_fallback": g["degeneracy_fallback"]["max_tie_frac9"],
                     "frozen_trusts": g["frozen_gate_trusts"], "v3_trusts": g["gate_v3_trusts"],
                     "decision_changed": g["decision_changed"],
                     "rgs_v3_rel_pct": r["arms"]["rgs_v3"]["relative_regret_reduction_pct"],
                     "rgs_v3_delta": c["delta"], "rgs_v3_ci95": c["ci95"], "rgs_v3_p": c["p"],
                     "significant_benefit": r["significant_benefit_v3"],
                     "selected_better_arm": r["gate_v3_selected_better_arm"],
                     "material_benefit": r["material_benefit_v3"]})
    pd.DataFrame(rows).to_csv(ROOT / "results/summary_table.tsv", sep="\t", index=False)
    nondeg = [r for r in rows if not r["deg_primary"] and not r["deg_fallback"]]
    s1 = next(r for r in rows if r["surface"] == "rad51d_esm")
    s1_met = bool(s1["v3_trusts"] and s1["significant_benefit"])
    s2_count = sum(r["frozen_trusts"] == r["v3_trusts"] for r in nondeg)
    s2_met = bool(s2_count >= 6)
    s3_count = sum(r["significant_benefit"] and r["selected_better_arm"] for r in rows)
    s3_met = bool(s3_count >= 7)
    flips_nondeg = [r["surface"] for r in nondeg if r["decision_changed"]]
    gse = next(r for r in rows if r["surface"] == "gse304851_gck")
    summary = {"analysis_id": "paper1_rgs_v3", "protocol_sha256": protocol_digest(),
               "rows": rows, "n_surfaces": len(rows),
               "n_degenerate_surfaces": sum(r["deg_primary"] or r["deg_fallback"] for r in rows),
               "S1_rad51d_flip_and_significant": s1_met,
               "S2_nondeg_consistent_count": s2_count, "S2_nondeg_total": len(nondeg), "S2_met": s2_met,
               "S3_significant_and_better_count": s3_count, "S3_target": 7, "S3_met": s3_met,
               "predictions": {"P1_rad51d_flip_to_trust": bool(s1["v3_trusts"] and s1["decision_changed"]),
                               "P2_gba1_stays_trust": bool(next(r for r in rows if r["surface"] == "gba1_esm")["v3_trusts"]),
                               "P3_P5_no_nondeg_flip": len(flips_nondeg) == 0, "flips_nondeg": flips_nondeg,
                               "P4_gse304851_stays_trust": bool(gse["v3_trusts"] and not gse["decision_changed"])},
               "all_success_rules_met": bool(s1_met and s2_met and s3_met),
               "negative_results_retained": True}
    dump_json(summary, ROOT / "results/summary.json")
    print(pd.DataFrame(rows).to_string(index=False))
    print(json.dumps({k: summary[k] for k in ("S1_rad51d_flip_and_significant", "S2_nondeg_consistent_count",
                                              "S3_significant_and_better_count", "all_success_rules_met", "predictions")}, indent=1))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("command", choices=["frames", "gates", "test", "summarize", "all"])
    parser.add_argument("--name", choices=SURFACES)
    parser.add_argument("--only", nargs="*", choices=SURFACES)
    args = parser.parse_args()
    if args.command == "frames":
        cmd_frames(args.only)
    elif args.command == "gates":
        cmd_gates()
    elif args.command == "test":
        if not args.name:
            raise SystemExit("--name required")
        cmd_test(args.name)
    elif args.command == "summarize":
        cmd_summarize()
    elif args.command == "all":
        cmd_frames()
        cmd_gates()
        for name in SURFACES:
            cmd_test(name)
        cmd_summarize()


if __name__ == "__main__":
    sys.exit(main())