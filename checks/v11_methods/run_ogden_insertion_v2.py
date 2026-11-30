#!/usr/bin/env python3
"""Ogden insertion-variant length-agnostic proxy + powered equal-budget evaluation (v2).

Pre-registered in ogden_insertion_v2_frozen_protocol.json (SHA-256 frozen before any scoring).
Subcommands:
  main        prepare -> features -> gate (before test) -> one-shot test evaluation (CPU)
  cnn_anchor  frozen p1b CNN scoreable-subset reference on p1b canonical test (GPU, read-only)
  all         main + cnn_anchor
The primary insertion evaluation is CPU-only; the CNN reference is the sole GPU step.
"""
import argparse
import gzip
import hashlib
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
OGDEN = TEAMS / "paper1_independent_ogden_v1"
ROOT = TEAMS / "paper1_ogden_insertion_v2"
REPO_PROTOCOL = Path("/home/proxy-function-gap/checks/v11_methods/ogden_insertion_v2_frozen_protocol.json")
AA = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INT = {a: i for i, a in enumerate(AA)}
MAXLEN = 36
SEEDS = list(range(20261205, 20261405))
BOOT_SEED = 20261206
BOOT_REPS = 5000
PERTURB_SEED = 20261207
SALT = "ogden-ins-v2-20261201"
SUB_SALT = "ogden-ins-v2-sub"
CAP = 16


def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _json_default(o):
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(f"not serializable: {type(o)}")


def dump(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1, default=_json_default) + "\n")


def load_protocol():
    proto = json.loads(REPO_PROTOCOL.read_text())
    recorded = ROOT / "protocol/protocol_sha256.txt"
    digest = sha256_file(REPO_PROTOCOL)
    assert recorded.read_text().strip() == digest, "protocol hash changed after freezing"
    assert sha256_file(ROOT / "protocol/ogden_insertion_v2_frozen_protocol.json") == digest
    return proto


# ----------------------------------------------------------------------------- prepare
def load_pool():
    raw = OGDEN / "raw/GSE139657_LiverTropism.csv.gz"
    assert sha256_file(raw) == "290d16adf921e23ddbcd35685c4a2c4e8fd98bab331511c9ebc569eb1878ebc8"
    with gzip.open(raw, "rt") as h:
        frame = pd.read_csv(h)
    frame["endpoint"] = pd.to_numeric(frame["log2_mean_sel_m1m2"], errors="coerce")
    frame = frame.loc[np.isfinite(frame["endpoint"])].copy()
    frame["aa_upper"] = frame["aa_seq"].str.upper()
    frame = frame.loc[frame["aa_upper"].map(lambda s: set(s) <= set(AA))].copy()
    # insertion-index map for single-insertion (length-29) sequences from lowercase marking
    ins_index = {}
    for s, up in zip(frame["aa_seq"], frame["aa_upper"]):
        if len(up) == 29:
            lp = [i for i, c in enumerate(s) if c.islower()]
            assert len(lp) == 1
            ins_index.setdefault(up, set()).add(lp[0])
    assert all(len(v) == 1 for v in ins_index.values())
    ins_index = {k: next(iter(v)) for k, v in ins_index.items()}
    agg = frame.groupby("aa_upper", as_index=False).agg(endpoint=("endpoint", "mean"), n_rows=("endpoint", "size"))
    agg = agg.sort_values("aa_upper").reset_index(drop=True)
    return agg, ins_index


def components(seqs):
    n = len(seqs)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    keymap = {}
    for i, s in enumerate(seqs):
        for p in range(len(s)):
            keymap.setdefault(s[:p] + "*" + s[p + 1:], []).append(i)
    for idxs in keymap.values():
        for j in idxs[1:]:
            union(idxs[0], j)
    groups = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(i)
    return list(groups.values())


def balanced_split(seqs, comps):
    n = len(seqs)
    giant = max(comps, key=len)
    rest = [c for c in comps if c is not giant]
    rest.sort(key=lambda idxs: hashlib.sha256((SALT + ":" + min(seqs[i] for i in idxs)).encode()).hexdigest())
    targets = {"train": int(round(n * 0.70)), "dev": int(round(n * 0.15))}
    targets["test"] = n - targets["train"] - targets["dev"]
    cur = {"train": list(giant), "dev": [], "test": []}
    priority = {"train": 0, "dev": 1, "test": 2}
    for idxs in rest:
        deficits = {k: targets[k] - len(cur[k]) for k in targets}
        k = max(deficits, key=lambda k: (deficits[k], -priority[k]))
        cur[k].extend(idxs)
    return cur, targets, len(giant)


def cmd_prepare():
    proto = load_protocol()
    agg, ins_index = load_pool()
    seqs = agg["aa_upper"].tolist()
    y = agg["endpoint"].to_numpy(dtype=np.float64)
    lens = np.array([len(s) for s in seqs])
    is_ins = lens != 28
    comps = components(seqs)
    cur, targets, giant_size = balanced_split(seqs, comps)
    comp_id = {}
    for ci, c in enumerate(comps):
        for i in c:
            comp_id[i] = ci
    split = np.empty(len(seqs), dtype=object)
    for k, idx in cur.items():
        for i in idx:
            split[i] = k
    # balance + isolation assertions
    balance = {}
    for k in targets:
        dev_rows = len(cur[k]) - targets[k]
        balance[k] = {"rows": len(cur[k]), "target": targets[k], "deviation": dev_rows,
                      "insertions": int(sum(1 for i in cur[k] if is_ins[i])),
                      "components": len(set(comp_id[i] for i in cur[k]))}
        assert abs(dev_rows) <= proto["split"]["balance_tolerance_rows"], f"split {k} overshoot {dev_rows}"
    train_patterns = set()
    for i in cur["train"]:
        s = seqs[i]
        train_patterns.update(s[:p] + "*" + s[p + 1:] for p in range(len(s)))
    viol = 0
    for k in ("dev", "test"):
        for i in cur[k]:
            s = seqs[i]
            if any(s[:p] + "*" + s[p + 1:] in train_patterns for p in range(len(s))):
                viol += 1
    assert viol == 0, f"cross-isolation violations {viol}"
    ins_test = [i for i in cur["test"] if is_ins[i]]
    assert len(ins_test) == proto["split"]["expected_insertion_test_rows"], len(ins_test)
    assert len(set(comp_id[i] for i in ins_test)) == proto["split"]["expected_insertion_test_components"]
    # canonical conservation (label-free)
    canon_seqs = [seqs[i] for i in range(len(seqs)) if not is_ins[i]]
    counts = np.zeros((28, 20), dtype=np.float64)
    for s in canon_seqs:
        for p, ch in enumerate(s):
            counts[p, AA_TO_INT[ch]] += 1
    freq = counts / counts.sum(axis=1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        ent = -np.sum(np.where(freq > 0, freq * np.log(freq), 0.0), axis=1)
    conservation = 1.0 - ent / math.log(20)
    # write derived pool
    out = pd.DataFrame({"sequence": seqs, "endpoint": y, "length": lens, "is_insertion": is_ins,
                        "split": split, "component_id": [comp_id[i] for i in range(len(seqs))]})
    out.to_csv(ROOT / "derived/pool.tsv.gz", sep="\t", index=False, float_format="%.17g")
    np.savez(ROOT / "derived/conservation.npz", conservation=conservation,
             ins_index_seq=np.array(list(ins_index.keys())), ins_index_val=np.array(list(ins_index.values())))
    manifest = {"raw_sha256": sha256_file(OGDEN / "raw/GSE139657_LiverTropism.csv.gz"),
                "protocol_sha256": sha256_file(REPO_PROTOCOL),
                "p1b_summary_sha256": sha256_file(OGDEN / "results/summary.json")}
    audit = {"analysis_id": proto["analysis_id"], "n_unique": len(seqs),
             "canonical_unique": int((~is_ins).sum()), "insertion_unique": int(is_ins.sum()),
             "n_components": len(comps), "giant_component_size": giant_size,
             "balance": balance, "cross_isolation_violations": viol,
             "insertion_test_rows": len(ins_test),
             "insertion_test_components": len(set(comp_id[i] for i in ins_test)),
             "insertion_test_length_dist": {int(k): int(v) for k, v in pd.Series(lens[ins_test]).value_counts().sort_index().items()},
             "input_manifest": manifest}
    dump(audit, ROOT / "derived/split_audit.json")
    dump(manifest, ROOT / "results/input_manifest.json")
    print(json.dumps(audit, indent=1))


# ----------------------------------------------------------------------------- features
def kmer_features(seqs, k):
    dim = 20 ** k
    X = np.zeros((len(seqs), dim), dtype=np.float64)
    for r, s in enumerate(seqs):
        L = len(s)
        denom = L - k + 1
        idxs = [AA_TO_INT[c] for c in s]
        for j in range(denom):
            code = 0
            for t in range(k):
                code = code * 20 + idxs[j + t]
            X[r, code] += 1.0
        X[r] /= denom
    return X


def padded_features(seqs):
    X = np.zeros((len(seqs), MAXLEN * 20), dtype=np.float64)
    for r, s in enumerate(seqs):
        for j, ch in enumerate(s[:MAXLEN]):
            X[r, j * 20 + AA_TO_INT[ch]] = 1.0
    return X


def ridge_fit(X, y, alpha):
    gram = X.T @ X + alpha * np.eye(X.shape[1])
    return np.linalg.solve(gram, X.T @ y)


def sub_split(seqs, train_idx, comps, comp_id):
    train_comps = sorted(set(comp_id[i] for i in train_idx))
    ordered = sorted(train_comps, key=lambda ci: hashlib.sha256(
        (SUB_SALT + ":" + min(seqs[i] for i in comps[ci])).encode()).hexdigest())
    n_sub_train = int(round(0.8 * len(ordered)))
    sub_train_comps = set(ordered[:n_sub_train])
    sub_train = [i for i in train_idx if comp_id[i] in sub_train_comps]
    sub_val = [i for i in train_idx if comp_id[i] not in sub_train_comps]
    return np.array(sub_train), np.array(sub_val)


def cmd_features():
    proto = load_protocol()
    agg, _ = load_pool()
    seqs = agg["aa_upper"].tolist()
    y = agg["endpoint"].to_numpy(dtype=np.float64)
    comps = components(seqs)
    comp_id = {}
    for ci, c in enumerate(comps):
        for i in c:
            comp_id[i] = ci
    cur, targets, _ = balanced_split(seqs, comps)
    train_idx = np.array(sorted(cur["train"]))
    sub_train, sub_val = sub_split(seqs, train_idx, comps, comp_id)
    alphas = proto["arms"]["primary_kmer_ridge"]["alpha_grid"]
    # kmer joint (k, alpha) selection on train-internal sub-split
    best = None
    grid_results = []
    feat_cache = {}
    for k in proto["arms"]["primary_kmer_ridge"]["k_grid"]:
        X = kmer_features(seqs, k)
        feat_cache[k] = X
        for alpha in alphas:
            w = ridge_fit(X[sub_train], y[sub_train], alpha)
            mse = float(np.mean((X[sub_val] @ w - y[sub_val]) ** 2))
            grid_results.append({"k": k, "alpha": alpha, "subval_mse": mse})
            if best is None or mse < best["subval_mse"]:
                best = {"k": k, "alpha": alpha, "subval_mse": mse}
    Xk = feat_cache[best["k"]]
    wk = ridge_fit(Xk[train_idx], y[train_idx], best["alpha"])
    kmer_scores = Xk @ wk
    # padded one-hot alpha selection on same sub-split
    Xp = padded_features(seqs)
    best_p = None
    grid_p = []
    for alpha in alphas:
        w = ridge_fit(Xp[sub_train], y[sub_train], alpha)
        mse = float(np.mean((Xp[sub_val] @ w - y[sub_val]) ** 2))
        grid_p.append({"alpha": alpha, "subval_mse": mse})
        if best_p is None or mse < best_p["subval_mse"]:
            best_p = {"alpha": alpha, "subval_mse": mse}
    wp = ridge_fit(Xp[train_idx], y[train_idx], best_p["alpha"])
    padded_scores = Xp @ wp
    train_set, dev_set = set(cur["train"]), set(cur["dev"])
    split_arr = np.array(["train" if i in train_set else "dev" if i in dev_set else "test" for i in range(len(seqs))])
    np.savez(ROOT / "derived/scores.npz", kmer=kmer_scores, padded=padded_scores,
             y=y, length=np.array([len(s) for s in seqs]),
             split=split_arr,
             component_id=np.array([comp_id[i] for i in range(len(seqs))]))
    audit = {"kmer_selected": best, "kmer_grid": grid_results,
             "padded_selected": best_p, "padded_grid": grid_p,
             "sub_train_rows": len(sub_train), "sub_val_rows": len(sub_val),
             "train_rows": len(train_idx), "test_labels_read": False}
    dump(audit, ROOT / "derived/ridge_audit.json")
    print(json.dumps({"kmer_selected": best, "padded_selected": best_p}, indent=1))


# ----------------------------------------------------------------------------- selection helpers
def id_ranks(ids):
    order = np.argsort(np.array(ids), kind="stable")
    ranks = np.empty(len(ids), dtype=np.int64)
    ranks[order] = np.arange(len(ids))
    return ranks


def round9_stabilize(scores):
    s9 = np.round(scores, 9)
    srt = np.sort(s9)
    half = (len(srt) + 1) // 2
    span_lo = srt[:half].max() - srt[:half].min() if half > 0 else 0.0
    span_hi = srt[half:].max() - srt[half:].min() if len(srt) - half > 0 else 0.0
    if max(span_lo, span_hi) < 1e-7:
        s9 = np.full_like(s9, s9.mean())
    return s9


def global_rank(scores9, ids):
    ir = id_ranks(ids)
    order = np.lexsort((np.arange(len(ids)), ir, -scores9))
    rank = np.empty(len(ids), dtype=np.int64)
    rank[order] = np.arange(len(ids))
    return rank


def select_effects(labels, scores9, ids, perms, rank=None):
    n = len(labels)
    if rank is None:
        rank = global_rank(scores9, ids)
    ir = id_ranks(ids)
    oracle_order = np.lexsort((np.arange(n), ir, -labels))
    oracle_value = labels[oracle_order[0]]
    out = np.empty(len(perms), dtype=np.float64)
    rand_reg = np.empty(len(perms), dtype=np.float64)
    bon_reg = np.empty(len(perms), dtype=np.float64)
    sel_idx = np.empty(len(perms), dtype=np.int64)
    for s, perm in enumerate(perms):
        prefix = perm[:CAP]
        sel = prefix[np.argmin(rank[prefix])]
        sel_idx[s] = sel
        rr = oracle_value - labels[perm[0]]
        br = oracle_value - labels[sel]
        rand_reg[s] = rr
        bon_reg[s] = br
        out[s] = br - rr
    return out, rand_reg, bon_reg, sel_idx, float(oracle_value)


def make_perms(n, seeds):
    return [np.random.default_rng(s).permutation(n) for s in seeds]


def degeneracy(scores, rows):
    s9 = np.round(scores[rows], 9)
    vals, counts = np.unique(s9, return_counts=True)
    return {"n": len(rows), "unique9": int(len(vals)), "max_tie_frac9": float(counts.max() / len(rows)),
            "degenerate": bool(counts.max() / len(rows) >= 0.5)}


def tail_recall(labels, scores, rows):
    lab = labels[rows]
    sc = np.round(scores[rows], 9)
    k = int(math.ceil(0.1 * len(rows)))
    proxy_top = set(np.argsort(-sc, kind="stable")[:k].tolist())
    true_top = set(np.argsort(-lab, kind="stable")[:k].tolist())
    return len(proxy_top & true_top) / k, k


# ----------------------------------------------------------------------------- gate
def cmd_gate():
    proto = load_protocol()
    d = np.load(ROOT / "derived/scores.npz", allow_pickle=True)
    kmer, padded, y = d["kmer"], d["padded"], d["y"]
    split, comp_id = d["split"], d["component_id"]
    length = d["length"]
    is_ins = length != 28
    dev_ins = np.flatnonzero((split == "dev") & is_ins)
    ids_dev = None
    agg, _ = load_pool()
    seqs = agg["aa_upper"].tolist()
    ids_dev = [seqs[i] for i in dev_ins]
    perms_dev = make_perms(len(dev_ins), SEEDS)
    deg_k = degeneracy(kmer, dev_ins)
    deg_p = degeneracy(padded, dev_ins)
    rk, k_k = tail_recall(y, kmer, dev_ins)
    rp, k_p = tail_recall(y, padded, dev_ins)
    s9k = round9_stabilize(kmer[dev_ins])
    s9p = round9_stabilize(padded[dev_ins])
    eff_k, rr_k, br_k, _, _ = select_effects(y[dev_ins], s9k, ids_dev, perms_dev)
    eff_p, rr_p, br_p, _, _ = select_effects(y[dev_ins], s9p, ids_dev, perms_dev)
    reg_k = float(br_k.mean())
    reg_p = float(br_p.mean())
    if deg_k["degenerate"] and deg_p["degenerate"]:
        decision, rule = "reject", "both_degenerate_decline"
    elif deg_k["degenerate"]:
        decision, rule = "padded_onehot", "primary_degenerate_trust_fallback"
    elif deg_p["degenerate"]:
        decision, rule = "kmer_ridge", "fallback_degenerate_trust_primary"
    else:
        if rk > rp and reg_k < reg_p:
            decision, rule = "kmer_ridge", "two_condition_trust_primary"
        else:
            decision, rule = "padded_onehot", "two_condition_fallback"
    audit = {"analysis_id": proto["analysis_id"], "surface": "insertion-dev",
             "n_dev_insertion": len(dev_ins), "k_decile": k_k,
             "kmer_ridge": {"degeneracy": deg_k, "tail_recall": rk, "bon16_regret": reg_k},
             "padded_onehot": {"degeneracy": deg_p, "tail_recall": rp, "bon16_regret": reg_p},
             "decision": decision, "rule": rule, "written_before_test": True}
    dump(audit, ROOT / "audit/gate_audit.json")
    print(json.dumps(audit, indent=1))


# ----------------------------------------------------------------------------- evaluate
def cmd_evaluate():
    proto = load_protocol()
    summary_path = ROOT / "results/summary.json"
    if summary_path.exists():
        raise RuntimeError("one-shot guard: summary.json exists; refusing re-evaluation")
    gate = json.loads((ROOT / "audit/gate_audit.json").read_text())
    assert gate["written_before_test"]
    agg, ins_index = load_pool()
    seqs = agg["aa_upper"].tolist()
    d = np.load(ROOT / "derived/scores.npz", allow_pickle=True)
    kmer, padded, y = d["kmer"], d["padded"], d["y"]
    split, comp_id, length = d["split"], d["component_id"], d["length"]
    is_ins = length != 28
    test_ins = np.flatnonzero((split == "test") & is_ins)
    lab = y[test_ins]
    ids = [seqs[i] for i in test_ins]
    comps_test = sorted(set(comp_id[i] for i in test_ins))
    comp_rows = [np.array([j for j, i in enumerate(test_ins) if comp_id[i] == c], dtype=int) for c in comps_test]
    raw_k = kmer[test_ins]
    raw_p = padded[test_ins]
    s9k = round9_stabilize(raw_k)
    s9p = round9_stabilize(raw_p)
    perms = make_perms(len(lab), SEEDS)
    # selection self-check vs naive sorted-key on 200 random tie cases
    rng = np.random.default_rng(0)
    for _ in range(200):
        nn = int(rng.integers(20, 60))
        sc = np.round(rng.normal(size=nn), 2)  # heavy ties
        iid = [f"seq{int(rng.integers(0, 50)):03d}" for _ in range(nn)]
        pm = rng.permutation(nn)
        rnk = global_rank(sc, iid)
        prefix = pm[:CAP]
        fast = prefix[np.argmin(rnk[prefix])]
        naive = sorted(prefix.tolist(), key=lambda i: (-sc[i], iid[i], i))[0]
        assert fast == naive, (fast, naive)
    arms = {"kmer_ridge": s9k, "padded_onehot": s9p}
    base = {}
    rank_cache = {}
    for name, sc in arms.items():
        eff, rr, br, sel, ov = select_effects(lab, sc, ids, perms)
        rank_cache[name] = global_rank(sc, ids)
        base[name] = {"eff": eff, "rand_reg": rr, "bon_reg": br, "sel": sel, "oracle": ov}
    rand_reg_mean = float(base["kmer_ridge"]["rand_reg"].mean())
    # bootstrap (paired, shared resampling + permutations)
    rng_b = np.random.default_rng(BOOT_SEED)
    ncomp = len(comp_rows)
    boot = {name: np.empty((BOOT_REPS, 3), dtype=np.float64) for name in arms}
    boot_rand = np.empty(BOOT_REPS, dtype=np.float64)
    for b in range(BOOT_REPS):
        sampled = rng_b.integers(0, ncomp, size=ncomp)
        indices = np.concatenate([comp_rows[i] for i in sampled])
        blab = lab[indices]
        bids = [f"{ids[i]}#{rank}" for rank, i in enumerate(indices)]
        bperms = make_perms(len(blab), SEEDS)
        for name, sc in arms.items():
            bsc = round9_stabilize(sc[indices])
            eff, rr, br, _, _ = select_effects(blab, bsc, bids, bperms)
            boot[name][b, 0] = eff.mean()
            boot[name][b, 1] = rr.mean()
            boot[name][b, 2] = br.mean()
        # random regret per replicate (arm-independent)
        ir = id_ranks(bids)
        oo = np.lexsort((np.arange(len(blab)), ir, -blab))
        ov = blab[oo[0]]
        boot_rand[b] = float(np.mean([ov - blab[p[0]] for p in bperms]))
        if (b + 1) % 1000 == 0:
            print(f"bootstrap {b+1}/{BOOT_REPS}", flush=True)

    def ci_p(delta):
        ci = [float(x) for x in np.percentile(delta, [2.5, 97.5])]
        p = min(1.0, 2 * min(((delta >= 0).sum() + 1) / (BOOT_REPS + 1),
                             ((delta <= 0).sum() + 1) / (BOOT_REPS + 1)))
        return ci, float(p)

    results = {}
    for name in arms:
        eff = base[name]["eff"]
        delta = boot[name][:, 0]
        ci, p = ci_p(delta)
        rr = float(base[name]["rand_reg"].mean())
        br = float(base[name]["bon_reg"].mean())
        rel = 100.0 * (rr - br) / rr if rr > 0 else None
        results[name] = {"bon_minus_random_regret": float(eff.mean()),
                         "random_regret_mean": rr, "bon_regret_mean": br,
                         "relative_regret_reduction_pct": rel, "ci95": ci, "p_two_sided_sign": p,
                         "significant_benefit": bool(ci[1] < 0 and p < 0.05),
                         "material": bool(rel is not None and rel >= 10.0)}
    # rgs arm = gate-selected
    sel_arm = gate["decision"]
    if sel_arm in arms:
        eff = base[sel_arm]["eff"]
        delta = boot[sel_arm][:, 0]
        ci, p = ci_p(delta)
        rr = float(base[sel_arm]["rand_reg"].mean())
        br = float(base[sel_arm]["bon_reg"].mean())
        rel = 100.0 * (rr - br) / rr if rr > 0 else None
        results["rgs"] = {"selected_arm": sel_arm, "bon_minus_random_regret": float(eff.mean()),
                          "random_regret_mean": rr, "bon_regret_mean": br,
                          "relative_regret_reduction_pct": rel, "ci95": ci, "p_two_sided_sign": p,
                          "significant_benefit": bool(ci[1] < 0 and p < 0.05),
                          "material": bool(rel is not None and rel >= 10.0)}
    else:
        results["rgs"] = {"selected_arm": sel_arm, "note": "gate declined; no selection arm"}
    # paired contrasts
    contrasts = {}
    for a, b in [("kmer_ridge", "padded_onehot"), ("kmer_ridge", "random"), ("padded_onehot", "random")]:
        if b == "random":
            delta = boot[a][:, 0]
            point = float(base[a]["eff"].mean())
        else:
            delta = boot[a][:, 0] - boot[b][:, 0]
            point = float(base[a]["eff"].mean() - base[b]["eff"].mean())
        ci, p = ci_p(delta)
        contrasts[f"{a}_minus_{b}"] = {"delta": point, "ci95": ci, "p": p, "significant": bool(ci[1] < 0 and p < 0.05)}
    # diagnostics: spearman / R2 / tail recall on insertion-test
    from scipy import stats
    diag = {}
    for name, raw in [("kmer_ridge", raw_k), ("padded_onehot", raw_p)]:
        sp = float(stats.spearmanr(raw, lab).statistic)
        ss_res = float(np.sum((lab - raw) ** 2))
        ss_tot = float(np.sum((lab - lab.mean()) ** 2))
        r2 = 1 - ss_res / ss_tot
        rc, kk = tail_recall(lab, raw, np.arange(len(lab)))
        diag[name] = {"spearman": sp, "r2": r2, "tail_recall_decile": rc, "k_decile": kk}
    # perturbation guard
    def keyed_jitter(id_list, eps):
        u = np.array([ (int(hashlib.sha256(("ogden-ins-v2-perturb:" + s).encode()).hexdigest()[:16], 16) / 2**64) - 0.5 for s in id_list])
        return eps * u
    pert = {}
    for name, raw in [("kmer_ridge", raw_k), ("padded_onehot", raw_p)]:
        gaps = np.diff(np.sort(raw))
        nz = gaps[gaps > 0]
        min_gap = float(nz.min()) if len(nz) else 0.0
        cert = bool(min_gap > 2e-10)
        entry = {"min_nonzero_raw_gap": min_gap, "selection_invariance_certificate": cert}
        for eps in (1e-10, 1e-12):
            jit = raw + keyed_jitter(ids, eps)
            ir = id_ranks(ids)
            order = np.lexsort((np.arange(len(ids)), ir, -jit))
            rank = np.empty(len(ids), dtype=np.int64)
            rank[order] = np.arange(len(ids))
            eff, rr, br, _, _ = select_effects(lab, jit, ids, perms, rank=rank)
            rel = 100.0 * (rr.mean() - br.mean()) / rr.mean()
            entry[f"rel_pct_eps{eps:g}"] = float(rel)
        pert[name] = entry
    # predictability P1 (single-insertion length-29 test)
    cons = np.load(ROOT / "derived/conservation.npz")
    conservation = cons["conservation"]
    len29_local = [j for j, i in enumerate(test_ins) if length[i] == 29]
    site_of = {}
    for j in len29_local:
        s = ids[j]
        site_of[j] = ins_index[s]
    lab29 = lab[len29_local]
    sc29 = s9k[len29_local]
    ids29 = [ids[j] for j in len29_local]
    perms29 = make_perms(len(lab29), SEEDS)
    eff29, rr29, br29, sel29, ov29 = select_effects(lab29, sc29, ids29, perms29)
    site_benefit_sum = {}
    site_count = {}
    for s in range(len(perms29)):
        site = site_of[len29_local[sel29[s]]]
        benefit = rr29[s] - br29[s]
        site_benefit_sum[site] = site_benefit_sum.get(site, 0.0) + benefit
        site_count[site] = site_count.get(site, 0) + 1
    sites = sorted(site_count)
    per_site_benefit = np.array([site_benefit_sum[i] / site_count[i] for i in sites])
    site_cons = np.array([ (conservation[max(0, min(27, i - 1))] + conservation[max(0, min(27, i))]) / 2 for i in sites])
    rho = float(stats.spearmanr(per_site_benefit, site_cons).statistic) if len(sites) > 2 else float("nan")
    rng_p = np.random.default_rng(PERTURB_SEED)
    null = []
    for _ in range(10000):
        perm = rng_p.permutation(len(site_cons))
        null.append(stats.spearmanr(per_site_benefit, site_cons[perm]).statistic)
    null = np.array(null)
    p_perm = float((np.sum(null >= rho) + 1) / (len(null) + 1)) if rho >= 0 else float((np.sum(null <= rho) + 1) / (len(null) + 1))
    predictability = {"n_sites": len(sites), "n_length29_test": len(len29_local),
                      "spearman_rho": rho, "permutation_p_one_sided_positive": p_perm,
                      "per_site": [{"site": int(i), "n_selections": site_count[i],
                                    "mean_benefit": float(site_benefit_sum[i] / site_count[i]),
                                    "conservation": float((conservation[max(0, min(27, i - 1))] + conservation[max(0, min(27, i))]) / 2)} for i in sites],
                      "status": "secondary descriptive; power-limited"}
    # success rules
    km = results["kmer_ridge"]
    S1 = bool(km["significant_benefit"] and km["material"])
    better = "kmer_ridge" if results["kmer_ridge"]["bon_regret_mean"] < results["padded_onehot"]["bon_regret_mean"] else "padded_onehot"
    S2 = bool(sel_arm == better) if sel_arm in arms else False
    P2 = bool(diag["kmer_ridge"]["spearman"] > 0)
    summary = {"analysis_id": proto["analysis_id"],
               "protocol_sha256": sha256_file(REPO_PROTOCOL),
               "endpoint_semantics": proto["endpoint_semantics"],
               "non_blind_disclosure": proto["non_blind_disclosure"],
               "test_evaluations": 1,
               "insertion_test_constructs": len(lab), "insertion_test_components": len(comps_test),
               "algorithm_seeds": len(SEEDS), "bootstrap_replicates": BOOT_REPS,
               "gate_decision": sel_arm, "gate_rule": gate["rule"],
               "arms": results, "contrasts": contrasts, "diagnostics": diag,
               "perturbation_guard": pert, "predictability_P1": predictability,
               "success_rules": {"S1_primary_powered_material": S1, "S2_gate_selects_better": S2,
                                 "P2_kmer_spearman_positive": P2, "mechanically_better_arm": better},
               "random_regret_mean": rand_reg_mean,
               "statistical_compute": "CPU only (primary insertion evaluation); CNN reference is GPU",
               "outer_tuning": False, "negative_results_retained": True}
    dump(summary, summary_path)
    np.savez(ROOT / "results/boot.npz", **{f"boot_{n}": boot[n] for n in arms}, boot_rand=boot_rand)
    # per-seed effects for verification
    np.savez(ROOT / "results/base_effects.npz",
             **{f"eff_{n}": base[n]["eff"] for n in arms},
             **{f"rand_{n}": base[n]["rand_reg"] for n in arms},
             **{f"bon_{n}": base[n]["bon_reg"] for n in arms},
             ids=np.array(ids), labels=lab, raw_kmer=raw_k, raw_padded=raw_p)
    dump({"raw_sha256": sha256_file(OGDEN / "raw/GSE139657_LiverTropism.csv.gz"),
          "protocol_sha256": sha256_file(REPO_PROTOCOL),
          "scores_sha256": sha256_file(ROOT / "derived/scores.npz"),
          "gate_audit_sha256": sha256_file(ROOT / "audit/gate_audit.json")},
         ROOT / "results/input_manifest_after.json")
    print(json.dumps(summary, indent=1))


# ----------------------------------------------------------------------------- CNN anchor
def cmd_cnn_anchor():
    proto = load_protocol()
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
    device = torch.device("cuda:0")

    class CNN(nn.Module):
        def __init__(self):
            super().__init__()
            self.conv1 = nn.Conv1d(20, 64, kernel_size=3, padding=1)
            self.conv2 = nn.Conv1d(64, 64, kernel_size=3, padding=1)
            self.activation = nn.GELU()
            self.dropout = nn.Dropout(0.1)
            self.fc1 = nn.Linear(64 * 28, 128)
            self.fc2 = nn.Linear(128, 1)

        def forward(self, tokens):
            x = nn.functional.one_hot(tokens, num_classes=20).float().transpose(1, 2)
            x = self.activation(self.conv1(x))
            x = self.activation(self.conv2(x))
            x = torch.flatten(x, start_dim=1)
            x = self.activation(self.fc1(x))
            return self.fc2(self.dropout(x)).squeeze(-1)

    pool = pd.read_csv(OGDEN / "derived/ogden_aav2_liver_tropism_pool.tsv.gz", sep="\t")
    test = pool.loc[pool["split"] == "test"].reset_index(drop=True)
    seqs = test["sequence"].tolist()
    tokens = np.array([[AA_TO_INT[a] for a in s] for s in seqs], dtype=np.int64)
    assert tokens.shape[1] == 28
    members = []
    ckpt_sha = {}
    for seed in (11, 23, 37):
        ck = OGDEN / f"training/seed_{seed}/best.pt"
        ckpt_sha[str(seed)] = sha256_file(ck)
        checkpoint = torch.load(ck, map_location="cpu", weights_only=False)
        model = CNN().to(device).eval()
        model.load_state_dict(checkpoint["state_dict"])
        assert all(p.is_cuda for p in model.parameters())
        x = torch.from_numpy(tokens).to(device)
        with torch.inference_mode():
            out = model(x)
            assert out.device == device
        members.append(out.detach().cpu().numpy() * checkpoint["y_std"] + checkpoint["y_mean"])
        torch.cuda.synchronize(device)
    scores = np.stack(members).mean(axis=0)
    lab = test["endpoint_log2_tropism"].to_numpy(dtype=float)
    ids = seqs
    # Anchor must reproduce the frozen p1b caliber EXACTLY: p1b seeds 20261129..20261328
    # and RAW-score selection key (-score, id, row) (p1b did not round scores).
    p1b_seeds = list(range(20261129, 20261329))
    perms = make_perms(len(lab), p1b_seeds)
    eff, rr, br, _, ov = select_effects(lab, scores, ids, perms)
    rel = 100.0 * (rr.mean() - br.mean()) / rr.mean()
    frozen = json.loads((OGDEN / "results/summary.json").read_text())["primary_cap16"]
    anchor = {"device": str(device), "gpu_name": torch.cuda.get_device_name(0),
              "checkpoint_sha256": ckpt_sha, "test_constructs": len(lab),
              "bon_minus_random_regret": float(eff.mean()),
              "relative_regret_reduction_pct": float(rel),
              "frozen_bon_minus_random": frozen["bon_minus_random_regret"],
              "frozen_rel_pct": frozen["relative_regret_reduction_pct"],
              "abs_deviation_delta": abs(float(eff.mean()) - frozen["bon_minus_random_regret"]),
              "abs_deviation_rel": abs(float(rel) - frozen["relative_regret_reduction_pct"]),
              "frozen_ci95": frozen["ci95"], "frozen_p": frozen["p_two_sided_sign"],
              "note": "Read-only re-derivation of frozen p1b canonical-test CNN point estimate; CI/p cited from frozen summary."}
    assert anchor["abs_deviation_delta"] < 1e-6, anchor
    dump(anchor, ROOT / "results/cnn_anchor.json")
    print(json.dumps(anchor, indent=1))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("command", choices=["prepare", "features", "gate", "evaluate", "cnn_anchor", "main", "all"])
    args = parser.parse_args()
    ROOT.mkdir(parents=True, exist_ok=True)
    if args.command in ("main", "all"):
        cmd_prepare()
        cmd_features()
        cmd_gate()
        cmd_evaluate()
        if args.command == "all":
            cmd_cnn_anchor()
    elif args.command == "prepare":
        cmd_prepare()
    elif args.command == "features":
        cmd_features()
    elif args.command == "gate":
        cmd_gate()
    elif args.command == "evaluate":
        cmd_evaluate()
    elif args.command == "cnn_anchor":
        cmd_cnn_anchor()


if __name__ == "__main__":
    sys.exit(main())