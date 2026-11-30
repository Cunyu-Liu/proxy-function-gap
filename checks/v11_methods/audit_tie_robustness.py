#!/usr/bin/env python3
"""Tie-robustness audit of all headline significant surfaces (paper1_tie_robust_audit_v1).

Read-only audit of frozen v1 artifacts. For each headline surface:
  1. rebuild the exact frozen frame/split/scores and reproduce the frozen summary EXACTLY;
  2. measure score degeneracy (unique counts / exact-tie structure) on dev and test;
  3. recompute the full 5000-replicate cluster-bootstrap significance under two independent
     tie-robust conventions (deterministic 1e-10 score jitter keyed on construct id; sha256(id)
     tie-breaking) plus a 1e-12 sensitivity jitter, sharing identical bootstrap resamples;
  4. audit dev tail_recall tie handling and re-evaluate the RGS gate decision per convention.

Outputs ONLY to /teams/.../proxy_function_gap/paper1_tie_robust_audit_v1/. No v1 artifact is
modified; input hashes are checked before and after. Protocol must be frozen (SHA-256) first.
"""
import hashlib
import importlib.util
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
OUT = TEAMS / "paper1_tie_robust_audit_v1"
MS_DIR = TEAMS / "paper1_rgs_multisurface_v1"
GSE_DIR = TEAMS / "paper1_gse304851_external_benefit_v1"
SRC = TEAMS / "paper1_v3_strict_h1_retry1"
EVAL = TEAMS / "data/derived/castillo_fixed_pools_v3_strict_h1_retry1"
SEEDS = list(range(20261129, 20261329))
REPS = 5000
MS_ORDER = ["defined_tcell_r1", "defined_tcell_r2", "n50_hek293t_r1", "defined_hepg2_r1",
            "cao_pc3", "gse349290", "ogden"]
AUDIT_MS = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden"]
HEADLINES = {
    "defined_tcell_r1": "RGS 22.76% p=0.0004",
    "defined_tcell_r2": "RGS 6.82% p=0.043",
    "defined_hepg2_r1": "RGS 20.53% p=0.008",
    "ogden": "RGS 47.43% p=0.0004",
    "gse304851": "6.30% p=0.0116",
}
Q4_PREDICTION = {
    "defined_tcell_r1": "CONFIRMED_ROBUST (non-degenerate frozen CNN ensemble scores)",
    "defined_tcell_r2": "CONFIRMED_ROBUST (non-degenerate frozen CNN ensemble scores)",
    "defined_hepg2_r1": "CONFIRMED_ROBUST (non-degenerate frozen CNN ensemble scores)",
    "ogden": "CONFIRMED_ROBUST (non-degenerate frozen CNN ensemble scores)",
    "gse304851": "AT RISK of FRAGILE/ARTIFACT (one-hot ridge under position-cluster split, same family as GBA1 degenerate arm)",
}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def load_module(name, path):
    sys.dont_write_bytecode = True
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def id_jitter(ids, eps):
    u = np.array([(int(hashlib.sha256(("tieaudit-perturb:" + str(i)).encode()).hexdigest()[:16], 16)
                   / 2 ** 64) - 0.5 for i in ids], dtype=np.float64)
    return eps * u


def id_hashes(ids):
    return [hashlib.sha256(("tieaudit-idhash:" + str(i)).encode()).hexdigest() for i in ids]


def sel_regrets(labels, scores, ids, perms, hashkey=None):
    """ms.selected_regrets with an optional alternate tie key (sha256 of selection id)."""
    oracle_value = labels[sorted(range(len(labels)), key=lambda i: (-labels[i], ids[i], i))[0]]
    out = np.empty(len(perms))
    for k, order in enumerate(perms):
        if scores is None:
            idx = int(order[0])
        else:
            prefix = order[:16]
            if hashkey is None:
                idx = sorted(prefix, key=lambda i: (-scores[i], ids[i], int(i)))[0]
            else:
                idx = sorted(prefix, key=lambda i: (-scores[i], hashkey[i], int(i)))[0]
        out[k] = oracle_value - labels[idx]
    return out


def sel_regrets_expected(labels, scores, perms):
    """Tie-neutral: expected chosen label under uniform resolution of exact argmax ties."""
    oracle_value = labels[sorted(range(len(labels)), key=lambda i: (-labels[i], i))[0]]
    out = np.empty(len(perms))
    for k, order in enumerate(perms):
        prefix = order[:16]
        best = scores[prefix].max()
        tied = prefix[scores[prefix] == best]
        out[k] = oracle_value - float(labels[tied].mean())
    return out


def recall_stable(labels, scores):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    proxy_top = set(np.argsort(-scores, kind="stable")[:k].tolist())
    true_top = set(np.argsort(-labels, kind="stable")[:k].tolist())
    return len(proxy_top & true_top) / k


def recall_idhash(labels, scores, hashes):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    order = sorted(range(n), key=lambda i: (-scores[i], hashes[i], i))
    proxy_top = set(order[:k])
    true_top = set(np.argsort(-labels, kind="stable")[:k].tolist())
    return len(proxy_top & true_top) / k


def recall_expected(labels, scores):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    true_top = set(np.argsort(-labels, kind="stable")[:k].tolist())
    boundary = np.sort(scores)[::-1][k - 1]
    above = np.flatnonzero(scores > boundary)
    at = np.flatnonzero(scores == boundary)
    need = k - len(above)
    overlap = sum(1 for i in above if int(i) in true_top)
    overlap += (need / len(at)) * sum(1 for i in at if int(i) in true_top)
    return overlap / k


def boundary_ties(values):
    n = len(values)
    k = max(3, int(np.ceil(0.1 * n)))
    sv = np.sort(values)[::-1]
    b = float(sv[k - 1])
    return {"k": k, "boundary_value": b, "n_above": int((values > b).sum()),
            "n_at_boundary": int((values == b).sum())}


def deg_metrics(scores):
    scores = np.asarray(scores, dtype=np.float64)
    n = len(scores)
    vals, counts = np.unique(scores, return_counts=True)
    gaps = np.diff(vals)
    return {
        "n": n,
        "n_unique_raw": int(len(vals)),
        "n_unique_round9": int(len(np.unique(np.round(scores, 9)))),
        "n_unique_round6": int(len(np.unique(np.round(scores, 6)))),
        "largest_exact_tie_group": int(counts.max()),
        "frac_rows_in_ties": float(counts[counts > 1].sum() / n),
        "min_nonzero_gap": float(gaps.min()) if len(gaps) else None,
        "n_adjacent_gaps_lt_1e-10": int((gaps < 1e-10).sum()),
        "score_min": float(scores.min()), "score_max": float(scores.max()),
        "score_std": float(scores.std()),
    }


def sign_p(values, replicates):
    return min(1.0, 2 * min(((values >= 0).sum() + 1) / (replicates + 1),
                            ((values <= 0).sum() + 1) / (replicates + 1)))


def contrast_from_boot(boot_arm, boot_random, point_arm, point_random):
    dist = boot_arm - boot_random
    ci = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
    p = float(sign_p(dist, len(dist)))
    return {"delta": float(point_arm - point_random), "ci95": ci, "p": p,
            "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}


def input_files():
    files = [MS_DIR / "protocol/run_rgs_multisurface.py",
             MS_DIR / "protocol/rgs_multisurface_frozen_protocol.json",
             MS_DIR / "protocol/rgs_protocol_sha256.txt",
             MS_DIR / "results/summary.json",
             GSE_DIR / "run_gse304851_external.py",
             GSE_DIR / "derived/gse304851_derived.tsv.gz",
             GSE_DIR / "results/summary.json",
             TEAMS / "paper1_independent_ogden_v1/derived/ogden_aav2_liver_tropism_pool.tsv.gz"]
    for seed in (11, 23, 37):
        files.append(TEAMS / f"paper1_independent_ogden_v1/training/seed_{seed}/best.pt")
    for ctx in ["defined_tcell_r1", "defined_tcell_r2", "n50_hek293t_r1", "defined_hepg2_r1"]:
        files.append(EVAL / ctx / "evaluator/labels.tsv.gz")
        files.extend(sorted((SRC / ctx / "cnn_scores").glob("castillo_*.json")))
    return files


def rebuild_ms_surface(ms, name, frame, seed_split):
    """Exact rebuild of the frozen run_surface inputs (split, ridge fallback, gate, perms)."""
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
    labels_all = frame["label"].to_numpy(dtype=float)
    ids_all = frame["id"].astype(str).tolist()
    clusters_all = frame["cluster"].astype(str).tolist()
    proxy_all = frame["proxy"].to_numpy(dtype=float)

    maxlen = max(len(s) for s in frame["sequence"])
    alphabet = ms.BASES if name.startswith(("defined", "n50", "cao", "gse")) else {a: i for i, a in enumerate("ACDEFGHIKLMNPQRSTVWY")}
    features = np.zeros((len(frame), len(alphabet) * maxlen), dtype=np.float32)
    for i, s in enumerate(frame["sequence"]):
        for j, ch in enumerate(s):
            if ch in alphabet:
                features[i, j * len(alphabet) + alphabet[ch]] = 1.0
    train_genes = frame.loc[train_mask, "cluster"].to_numpy()
    select_rank = np.asarray([hashlib.sha256(f"{seed_split + 1}:{c}".encode()).hexdigest() for c in train_genes])
    order = np.argsort(select_rank, kind="stable")
    cut = int(0.8 * len(order))
    best_alpha, best_mse = None, float("inf")
    for alpha in ms.ALPHAS:
        w = ms.ridge_fit(features[train_mask][order[:cut]], labels_all[train_mask][order[:cut]], alpha)
        mse = float(np.mean((features[train_mask][order[cut:]] @ w - labels_all[train_mask][order[cut:]]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    w = ms.ridge_fit(features[train_mask], labels_all[train_mask], best_alpha)
    ridge_all = features @ w
    return {"train_mask": train_mask, "dev_mask": dev_mask, "test_mask": test_mask,
            "labels_all": labels_all, "ids_all": ids_all, "clusters_all": clusters_all,
            "proxy_all": proxy_all, "ridge_all": ridge_all, "alpha": best_alpha}


def ms_baseline_result(ms, name, rb, seed_boot):
    """Faithful recomputation of the frozen run_surface result dict (all arms/contrasts)."""
    dev_mask, test_mask = rb["dev_mask"], rb["test_mask"]
    labels_all, ids_all = rb["labels_all"], rb["ids_all"]
    proxy_all, ridge_all = rb["proxy_all"], rb["ridge_all"]
    clusters_all = rb["clusters_all"]
    dev_labels = labels_all[dev_mask]
    dev_ids = [ids_all[i] for i in np.flatnonzero(dev_mask)]
    dev_perms = [ms.order_for_seed(len(dev_labels), s) for s in SEEDS]
    p_recall = ms.tail_recall(dev_labels, proxy_all[dev_mask])
    r_recall = ms.tail_recall(dev_labels, ridge_all[dev_mask])
    p_dev = ms.selected_regrets(dev_labels, proxy_all[dev_mask], dev_ids, dev_perms).mean()
    r_dev = ms.selected_regrets(dev_labels, ridge_all[dev_mask], dev_ids, dev_perms).mean()
    gate_trusts = bool(p_recall > r_recall and p_dev < r_dev)
    from scipy import stats
    p_spear = float(stats.spearmanr(proxy_all[dev_mask], dev_labels).statistic)
    r_spear = float(stats.spearmanr(ridge_all[dev_mask], dev_labels).statistic)
    gate_s_trusts = bool(p_spear > r_spear and p_dev < r_dev)

    test_labels = labels_all[test_mask]
    test_ids = [ids_all[i] for i in np.flatnonzero(test_mask)]
    test_clusters = [clusters_all[i] for i in np.flatnonzero(test_mask)]
    test_perms = [ms.order_for_seed(len(test_labels), s) for s in SEEDS]
    rgs_scores = proxy_all[test_mask] if gate_trusts else ridge_all[test_mask]
    rgs_s_scores = proxy_all[test_mask] if gate_s_trusts else ridge_all[test_mask]
    arms = {"blind_proxy": proxy_all[test_mask], "random": None,
            "ridge": ridge_all[test_mask], "rgs": rgs_scores, "rgs_spearman": rgs_s_scores}
    arm_regrets = {n: ms.selected_regrets(test_labels, sc, test_ids, test_perms) for n, sc in arms.items()}
    cluster_list = sorted(set(test_clusters))
    cluster_rows = [np.asarray([i for i, c in enumerate(test_clusters) if c == cl], dtype=int) for cl in cluster_list]
    rng = np.random.default_rng(seed_boot)
    boot = {n: np.empty(REPS) for n in arms}
    for b in range(REPS):
        sampled = rng.integers(0, len(cluster_list), size=len(cluster_list))
        indices = np.concatenate([cluster_rows[i] for i in sampled])
        b_labels = test_labels[indices]
        b_ids = [f"{test_ids[i]}#{rank}" for rank, i in enumerate(indices)]
        b_perms = [ms.order_for_seed(len(b_labels), s) for s in SEEDS]
        for n, sc_full in arms.items():
            sc = None if sc_full is None else sc_full[indices]
            boot[n][b] = ms.selected_regrets(b_labels, sc, b_ids, b_perms).mean()

    def arm_summary(n):
        reg = arm_regrets[n]
        random_regret = float(arm_regrets["random"].mean())
        arm_regret = float(reg.mean())
        rel = 100.0 * (random_regret - arm_regret) / random_regret
        return {"mean_regret": arm_regret, "relative_regret_reduction_pct": rel,
                "regret_ci95": [float(x) for x in np.percentile(boot[n], [2.5, 97.5])]}

    def contrast(a, b):
        point = float(arm_regrets[b].mean() - arm_regrets[a].mean())
        dist = boot[b] - boot[a]
        ci = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
        p = sign_p(dist, REPS)
        return {"delta": point, "ci95": ci, "p": float(p),
                "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}

    result = {
        "surface": name, "test_constructs": int(test_mask.sum()), "test_clusters": len(cluster_list),
        "gate": {"proxy_recall": p_recall, "ridge_recall": r_recall,
                 "proxy_dev_regret": float(p_dev), "ridge_dev_regret": float(r_dev),
                 "gate_trusts": gate_trusts, "ridge_alpha": rb["alpha"]},
        "arms": {n: arm_summary(n) for n in arms},
        "contrasts": {
            "blind_proxy_minus_random": contrast("random", "blind_proxy"),
            "rgs_minus_random": contrast("random", "rgs"),
            "rgs_minus_blind_proxy": contrast("blind_proxy", "rgs"),
            "ridge_minus_random": contrast("random", "ridge"),
        },
        "gate_selected_better_arm": bool(
            (gate_trusts and arm_regrets["blind_proxy"].mean() <= arm_regrets["ridge"].mean())
            or (not gate_trusts and arm_regrets["ridge"].mean() <= arm_regrets["blind_proxy"].mean())),
        "gate_spearman": {"trusts": gate_s_trusts,
                          "selected_better_arm": bool(
                              (gate_trusts and arm_regrets["blind_proxy"].mean() <= arm_regrets["ridge"].mean())
                              or (not gate_trusts and arm_regrets["ridge"].mean() <= arm_regrets["blind_proxy"].mean())),
                          "disagrees_with_tail": bool(gate_s_trusts != gate_trusts)},
        "rgs_spearman_regret": float(arm_regrets["rgs_spearman"].mean()),
        "tail_minus_spearman_gate_regret": float(arm_regrets["rgs"].mean() - arm_regrets["rgs_spearman"].mean()),
    }
    return result, {"test_labels": test_labels, "test_ids": test_ids, "test_clusters": test_clusters,
                    "test_perms": test_perms, "arms": arms, "arm_regrets": arm_regrets,
                    "boot": boot, "gate_trusts": gate_trusts,
                    "dev_labels": dev_labels, "dev_ids": dev_ids, "dev_perms": dev_perms,
                    "p_recall": p_recall, "r_recall": r_recall, "p_dev": p_dev, "r_dev": r_dev}


def ms_variant_bootstraps(ms, ctx, variants, seed_boot):
    """Paired bootstraps: identical cluster resamples/perms across variants; random computed once."""
    test_labels = ctx["test_labels"]
    test_ids = ctx["test_ids"]
    test_clusters = ctx["test_clusters"]
    cluster_list = sorted(set(test_clusters))
    cluster_rows = [np.asarray([i for i, c in enumerate(test_clusters) if c == cl], dtype=int) for cl in cluster_list]
    rng = np.random.default_rng(seed_boot)
    names = list(variants.keys())
    boot = {n: np.empty(REPS) for n in names}
    boot_random = np.empty(REPS)
    for b in range(REPS):
        sampled = rng.integers(0, len(cluster_list), size=len(cluster_list))
        indices = np.concatenate([cluster_rows[i] for i in sampled])
        b_labels = test_labels[indices]
        b_ids = [f"{test_ids[i]}#{rank}" for rank, i in enumerate(indices)]
        b_perms = [ms.order_for_seed(len(b_labels), s) for s in SEEDS]
        boot_random[b] = ms.selected_regrets(b_labels, None, b_ids, b_perms).mean()
        bh = None
        for n in names:
            v = variants[n]
            sc = v["scores"][indices]
            if v["mode"] == "expected":
                boot[n][b] = sel_regrets_expected(b_labels, sc, b_perms).mean()
            elif v["mode"] == "idhash":
                if bh is None:
                    bh = id_hashes(b_ids)
                boot[n][b] = sel_regrets(b_labels, sc, b_ids, b_perms, hashkey=bh).mean()
            else:
                boot[n][b] = ms.selected_regrets(b_labels, sc, b_ids, b_perms).mean()
        if (b + 1) % 1000 == 0:
            print(f"    bootstrap {b + 1}/{REPS}", flush=True)
    return boot, boot_random


def audit_ms_surface(ms, name, frame, seed_split, seed_boot, frozen_surface):
    print(f"[{name}] rebuild + baseline reproduction", flush=True)
    rb = rebuild_ms_surface(ms, name, frame, seed_split)
    baseline, ctx = ms_baseline_result(ms, name, rb, seed_boot)
    repro_exact = baseline == frozen_surface
    if not repro_exact:
        diff = {k: {"recomputed": baseline.get(k), "frozen": frozen_surface.get(k)}
                for k in frozen_surface if baseline.get(k) != frozen_surface.get(k)}
        dump_json({"surface": name, "diff": diff}, OUT / "results" / f"{name}_REPRO_MISMATCH.json")
        raise RuntimeError(f"baseline reproduction mismatch for {name}; see REPRO_MISMATCH json")
    print(f"[{name}] baseline reproduction EXACT", flush=True)

    test_mask, dev_mask = rb["test_mask"], rb["dev_mask"]
    proxy_test = rb["proxy_all"][test_mask]
    ridge_test = rb["ridge_all"][test_mask]
    proxy_dev = rb["proxy_all"][dev_mask]
    ridge_dev = rb["ridge_all"][dev_mask]
    gate_trusts = ctx["gate_trusts"]
    selected_name = "proxy" if gate_trusts else "ridge"
    rgs_test = proxy_test if gate_trusts else ridge_test

    degeneracy = {
        "test": {"proxy": deg_metrics(proxy_test), "ridge": deg_metrics(ridge_test),
                 "selected_arm": selected_name,
                 "label_boundary": boundary_ties(ctx["test_labels"])},
        "dev": {"proxy": deg_metrics(proxy_dev), "ridge": deg_metrics(ridge_dev),
                "label_boundary": boundary_ties(ctx["dev_labels"])},
    }

    # ---- gate audit under tie conventions ----
    dev_labels, dev_ids, dev_perms = ctx["dev_labels"], ctx["dev_ids"], ctx["dev_perms"]
    dev_hashes = id_hashes(dev_ids)
    pj10 = proxy_dev + id_jitter(dev_ids, 1e-10)
    rj10 = ridge_dev + id_jitter(dev_ids, 1e-10)
    gate_conv = {}
    conv_specs = {
        "stable": {"p": proxy_dev, "r": ridge_dev, "mode": "frozen"},
        "perturb_1e-10": {"p": pj10, "r": rj10, "mode": "frozen"},
        "idhash": {"p": proxy_dev, "r": ridge_dev, "mode": "idhash"},
        "tie_neutral": {"p": proxy_dev, "r": ridge_dev, "mode": "expected"},
    }
    for conv, spec in conv_specs.items():
        if conv == "stable":
            rp, rr = ctx["p_recall"], ctx["r_recall"]
            dp = ms.selected_regrets(dev_labels, spec["p"], dev_ids, dev_perms).mean()
            dr = ms.selected_regrets(dev_labels, spec["r"], dev_ids, dev_perms).mean()
        elif spec["mode"] == "idhash":
            rp, rr = recall_idhash(dev_labels, spec["p"], dev_hashes), recall_idhash(dev_labels, spec["r"], dev_hashes)
            dp = sel_regrets(dev_labels, spec["p"], dev_ids, dev_perms, hashkey=dev_hashes).mean()
            dr = sel_regrets(dev_labels, spec["r"], dev_ids, dev_perms, hashkey=dev_hashes).mean()
        elif spec["mode"] == "expected":
            rp, rr = recall_expected(dev_labels, spec["p"]), recall_expected(dev_labels, spec["r"])
            dp = sel_regrets_expected(dev_labels, spec["p"], dev_perms).mean()
            dr = sel_regrets_expected(dev_labels, spec["r"], dev_perms).mean()
        else:
            rp, rr = recall_stable(dev_labels, spec["p"]), recall_stable(dev_labels, spec["r"])
            dp = ms.selected_regrets(dev_labels, spec["p"], dev_ids, dev_perms).mean()
            dr = ms.selected_regrets(dev_labels, spec["r"], dev_ids, dev_perms).mean()
        trusts = bool(rp > rr and dp < dr)
        gate_conv[conv] = {"proxy_recall": float(rp), "ridge_recall": float(rr),
                           "proxy_dev_regret": float(dp), "ridge_dev_regret": float(dr),
                           "gate_trusts": trusts, "selected_arm": "proxy" if trusts else "ridge",
                           "flips_vs_frozen": bool(trusts != gate_trusts)}
    gate_conv["boundary_ties_dev"] = {
        "proxy": boundary_ties(proxy_dev), "ridge": boundary_ties(ridge_dev),
        "labels": boundary_ties(dev_labels)}
    gate_verdict = "GATE_ROBUST" if not any(g["flips_vs_frozen"] for k, g in gate_conv.items()
                                            if isinstance(g, dict) and "flips_vs_frozen" in g) else "GATE_SENSITIVE"

    # ---- significance variants (paired bootstrap) ----
    test_ids = ctx["test_ids"]
    tj10 = id_jitter(test_ids, 1e-10)
    tj12 = id_jitter(test_ids, 1e-12)
    variants = {
        "baseline": {"scores": rgs_test, "mode": "frozen"},
        "perturb_1e-10": {"scores": rgs_test + tj10, "mode": "frozen"},
        "perturb_1e-12": {"scores": rgs_test + tj12, "mode": "frozen"},
        "idhash": {"scores": rgs_test, "mode": "idhash"},
    }
    for conv in ("perturb_1e-10", "idhash", "tie_neutral"):
        if gate_conv[conv]["flips_vs_frozen"]:
            flipped = ridge_test if gate_trusts else proxy_test
            if conv == "perturb_1e-10":
                variants[f"gateflip_{conv}"] = {"scores": flipped + tj10, "mode": "frozen"}
            elif conv == "idhash":
                variants[f"gateflip_{conv}"] = {"scores": flipped, "mode": "idhash"}
            else:
                variants[f"gateflip_{conv}"] = {"scores": flipped, "mode": "expected"}
    print(f"[{name}] variant bootstraps: {list(variants)}", flush=True)
    boot, boot_random = ms_variant_bootstraps(ms, ctx, variants, seed_boot)

    random_point = float(ctx["arm_regrets"]["random"].mean())
    var_summary = {}
    test_regrets_save = {"random": ctx["arm_regrets"]["random"]}
    for n, v in variants.items():
        if v["mode"] == "expected":
            reg = sel_regrets_expected(ctx["test_labels"], v["scores"], ctx["test_perms"])
        elif v["mode"] == "idhash":
            reg = sel_regrets(ctx["test_labels"], v["scores"], test_ids, ctx["test_perms"],
                              hashkey=id_hashes(test_ids))
        else:
            reg = ms.selected_regrets(ctx["test_labels"], v["scores"], test_ids, ctx["test_perms"])
        test_regrets_save[n] = reg
        point = float(reg.mean())
        c = contrast_from_boot(boot[n], boot_random, point, random_point)
        var_summary[n] = {"mean_regret": point,
                          "relative_regret_reduction_pct": 100.0 * (random_point - point) / random_point,
                          **c}
    # baseline variant must equal the frozen rgs contrast exactly
    base_c = var_summary["baseline"]
    frozen_c = frozen_surface["contrasts"]["rgs_minus_random"]
    assert base_c["delta"] == frozen_c["delta"] and base_c["p"] == frozen_c["p"] and base_c["ci95"] == frozen_c["ci95"]

    primary = ["perturb_1e-10", "idhash"]
    keep = [var_summary[v]["significant"] and var_summary[v]["delta"] < 0 for v in primary]
    if all(keep):
        verdict = "CONFIRMED_ROBUST"
    elif any(keep):
        verdict = "FRAGILE"
    else:
        verdict = "ARTIFACT"

    # ---- save frames + arrays ----
    test_frame = pd.DataFrame({
        "id": test_ids, "cluster": ctx["test_clusters"], "label": ctx["test_labels"],
        "proxy": proxy_test, "ridge": ridge_test,
        "selected_arm": selected_name,
        "proxy_perturb10": proxy_test + tj10, "ridge_perturb10": ridge_test + tj10,
        "proxy_perturb12": proxy_test + tj12, "ridge_perturb12": ridge_test + tj12})
    test_frame.to_csv(OUT / "results" / f"{name}_test_frame.tsv.gz", sep="\t", index=False)
    dev_frame = pd.DataFrame({
        "id": dev_ids, "label": dev_labels, "proxy": proxy_dev, "ridge": ridge_dev})
    dev_frame.to_csv(OUT / "results" / f"{name}_dev_frame.tsv.gz", sep="\t", index=False)
    np.savez_compressed(OUT / "results" / f"{name}_boot.npz",
                        boot_random=boot_random,
                        **{f"boot_{n}": boot[n] for n in variants},
                        **{f"test_regret_{n}": test_regrets_save[n] for n in test_regrets_save})
    result = {
        "surface": name, "source": "paper1_rgs_multisurface_v1", "headline_frozen": HEADLINES[name],
        "reproduction_exact": repro_exact,
        "selected_arm": selected_name, "gate_trusts_frozen": gate_trusts,
        "degeneracy": degeneracy, "gate_audit": gate_conv, "gate_verdict": gate_verdict,
        "random_regret_mean": random_point,
        "variants": var_summary,
        "q4_prediction": Q4_PREDICTION[name], "verdict": verdict,
    }
    dump_json(result, OUT / "results" / f"{name}_audit.json")
    print(f"[{name}] verdict={verdict} gate={gate_verdict} " +
          " ".join(f"{v}:rel={var_summary[v]['relative_regret_reduction_pct']:.2f}%,p={var_summary[v]['p']:.4g}"
                   for v in var_summary), flush=True)
    return result


def gse_effect_key(labels, scores, ids, perms, hashes=None):
    key = np.lexsort((np.arange(len(ids)), ids, -labels))
    oracle = labels[key[0]]
    out = np.empty(len(perms))
    for k, perm in enumerate(perms):
        rr = oracle - labels[int(perm[0])]
        if scores is None:
            out[k] = 0.0
            continue
        prefix = perm[:16]
        best = scores[prefix].max()
        tied = [int(i) for i in prefix if scores[i] == best]
        if hashes is None:
            chosen = min(tied, key=lambda i: (ids[i], i)) if len(tied) > 1 else tied[0]
        else:
            chosen = min(tied, key=lambda i: (hashes[i], i)) if len(tied) > 1 else tied[0]
        out[k] = (oracle - labels[chosen]) - rr
    return out


def audit_gse304851(gse):
    name = "gse304851"
    print("[gse304851] rebuild one-hot ridge + baseline reproduction", flush=True)
    frame = pd.read_csv(GSE_DIR / "derived/gse304851_derived.tsv.gz", sep="\t")
    maxlen = max(len(s) for s in frame["sequence"])
    positions = sorted(frame["pos"].unique(),
                       key=lambda p: hashlib.sha256(f"20261280:{p}".encode()).hexdigest())
    n = len(positions)
    n_train = int(round(n * 0.7))
    n_dev = int(round(n * 0.15))
    train_p = set(positions[:n_train])
    dev_p = set(positions[n_train:n_train + n_dev])
    train_mask = frame["pos"].isin(train_p).to_numpy()
    dev_mask = frame["pos"].isin(dev_p).to_numpy()
    test_mask = ~(train_mask | dev_mask)
    X = gse.onehot(frame["sequence"].tolist(), maxlen)
    y = frame["score"].to_numpy(dtype=float)
    best_alpha, best_mse = None, float("inf")
    for alpha in gse.ALPHAS:
        w = np.linalg.solve(X[train_mask].T @ X[train_mask] + alpha * np.eye(X.shape[1]),
                            X[train_mask].T @ y[train_mask])
        mse = float(np.mean((X[dev_mask] @ w - y[dev_mask]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    w = np.linalg.solve(X[train_mask].T @ X[train_mask] + best_alpha * np.eye(X.shape[1]),
                        X[train_mask].T @ y[train_mask])
    scores = X @ w
    tl = y[test_mask]
    ts = scores[test_mask]
    tids = frame.loc[test_mask, "hgvs"].astype(str).tolist()
    tpos = frame.loc[test_mask, "pos"].tolist()
    perms = [np.random.default_rng(s).permutation(len(tl)) for s in SEEDS]
    proxy_eff = float(gse.effect(tl, ts, tids, perms))
    assert proxy_eff == float(gse_effect_key(tl, ts, tids, perms).mean())
    key = np.lexsort((np.arange(len(tids)), tids, -tl))
    oracle = tl[key[0]]
    random_regret = float(np.mean([oracle - tl[int(p[0])] for p in perms]))
    plist = sorted(set(tpos))
    prows = [np.asarray([i for i, p in enumerate(tpos) if p == pl], dtype=int) for pl in plist]
    rng = np.random.default_rng(20261281)

    tj10 = id_jitter(tids, 1e-10)
    tj12 = id_jitter(tids, 1e-12)
    variants = {
        "baseline": {"scores": ts, "mode": "frozen"},
        "perturb_1e-10": {"scores": ts + tj10, "mode": "frozen"},
        "perturb_1e-12": {"scores": ts + tj12, "mode": "frozen"},
        "idhash": {"scores": ts, "mode": "idhash"},
    }
    boot = {v: np.empty(REPS) for v in variants}
    print(f"[gse304851] paired bootstraps {list(variants)}", flush=True)
    for b in range(REPS):
        sampled = rng.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in sampled])
        bl = tl[idx]
        bids = [f"{tids[i]}#{r}" for r, i in enumerate(idx)]
        bperms = [np.random.default_rng(s).permutation(len(bl)) for s in SEEDS]
        bh = None
        for v, spec in variants.items():
            bs = spec["scores"][idx]
            if spec["mode"] == "idhash":
                if bh is None:
                    bh = id_hashes(bids)
                boot[v][b] = float(gse_effect_key(bl, bs, bids, bperms, hashes=bh).mean())
            else:
                boot[v][b] = float(gse_effect_key(bl, bs, bids, bperms).mean())
        if (b + 1) % 1000 == 0:
            print(f"    bootstrap {b + 1}/{REPS}", flush=True)

    frozen = json.loads((GSE_DIR / "results/summary.json").read_text())
    base_reps = boot["baseline"]
    ci = [float(v) for v in np.percentile(base_reps, [2.5, 97.5])]
    p = float(sign_p(base_reps, REPS))
    repro = {
        "alpha": best_alpha == frozen["alpha"],
        "proxy_minus_random": proxy_eff == frozen["proxy_minus_random"],
        "random_regret_mean": random_regret == frozen["random_regret_mean"],
        "rel_pct": 100.0 * (-proxy_eff) / random_regret == frozen["relative_regret_reduction_pct"],
        "ci95": ci == frozen["ci95"], "p": p == frozen["p_two_sided_sign"],
        "test_variants": int(test_mask.sum()) == frozen["test_variants"],
        "test_positions": len(plist) == frozen["test_positions"],
    }
    if not all(repro.values()):
        dump_json({"repro": repro, "recomputed": {"proxy_eff": proxy_eff, "random_regret": random_regret,
                                                   "ci": ci, "p": p, "alpha": best_alpha}},
                  OUT / "results" / "gse304851_REPRO_MISMATCH.json")
        raise RuntimeError("gse304851 baseline reproduction mismatch")
    print("[gse304851] baseline reproduction EXACT", flush=True)

    var_summary = {}
    per_seed_save = {}
    for v, spec in variants.items():
        if spec["mode"] == "idhash":
            eff = gse_effect_key(tl, spec["scores"], tids, perms, hashes=id_hashes(tids))
        else:
            eff = gse_effect_key(tl, spec["scores"], tids, perms)
        per_seed_save[v] = eff
        point = float(eff.mean())
        dist = boot[v]
        civ = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
        pv = float(sign_p(dist, REPS))
        var_summary[v] = {"proxy_minus_random": point,
                          "relative_regret_reduction_pct": 100.0 * (-point) / random_regret,
                          "ci95": civ, "p": pv,
                          "significant_benefit": bool(civ[1] < 0 and pv < 0.05)}
    primary = ["perturb_1e-10", "idhash"]
    keep = [var_summary[v]["significant_benefit"] and var_summary[v]["proxy_minus_random"] < 0 for v in primary]
    verdict = "CONFIRMED_ROBUST" if all(keep) else ("FRAGILE" if any(keep) else "ARTIFACT")

    dev_scores = scores[dev_mask]
    train_scores = scores[train_mask]
    degeneracy = {
        "test": {"ridge": deg_metrics(ts), "label_boundary": boundary_ties(tl)},
        "dev": {"ridge": deg_metrics(dev_scores)},
        "train": {"ridge": deg_metrics(train_scores)},
        "note": "single-arm surface (proxy vs random); no RGS gate; alpha selected by dev MSE",
    }
    test_frame = pd.DataFrame({"id": tids, "pos": tpos, "label": tl, "ridge": ts,
                               "ridge_perturb10": ts + tj10, "ridge_perturb12": ts + tj12})
    test_frame.to_csv(OUT / "results" / "gse304851_test_frame.tsv.gz", sep="\t", index=False)
    np.savez_compressed(OUT / "results" / "gse304851_boot.npz",
                        **{f"boot_{v}": boot[v] for v in variants},
                        **{f"per_seed_{v}": per_seed_save[v] for v in variants})
    result = {
        "surface": name, "source": "paper1_gse304851_external_benefit_v1",
        "headline_frozen": HEADLINES[name], "reproduction_exact": True,
        "selected_arm": "one-hot ridge (alpha=%s)" % best_alpha,
        "test_variants": int(test_mask.sum()), "test_positions": len(plist),
        "random_regret_mean": random_regret,
        "degeneracy": degeneracy, "variants": var_summary,
        "q4_prediction": Q4_PREDICTION[name], "verdict": verdict,
    }
    dump_json(result, OUT / "results" / "gse304851_audit.json")
    print(f"[gse304851] verdict={verdict} " +
          " ".join(f"{v}:rel={var_summary[v]['relative_regret_reduction_pct']:.2f}%,p={var_summary[v]['p']:.4g}"
                   for v in var_summary), flush=True)
    return result


def main():
    protocol_path = OUT / "protocol/tie_robust_audit_frozen_protocol.json"
    recorded = (OUT / "protocol/protocol_sha256.txt").read_text().strip()
    assert sha256(protocol_path) == recorded, "audit protocol hash mismatch; freeze first"
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    (OUT / "results").mkdir(parents=True, exist_ok=True)

    files_before = {str(p): sha256(p) for p in input_files()}
    dump_json(files_before, OUT / "results/input_manifest.json")

    ms = load_module("frozen_rgs_multisurface", MS_DIR / "protocol/run_rgs_multisurface.py")
    gse = load_module("frozen_gse304851", GSE_DIR / "run_gse304851_external.py")
    frozen_ms = json.loads((MS_DIR / "results/summary.json").read_text())

    os.environ["CUDA_VISIBLE_DEVICES"] = "0"
    import torch
    if not torch.cuda.is_available():
        raise RuntimeError("real CUDA required; CPU fallback forbidden")
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    device = torch.device("cuda:0")
    env = {"numpy": np.__version__, "pandas": pd.__version__, "torch": torch.__version__,
           "gpu": torch.cuda.get_device_name(0), "python": sys.version.split()[0]}
    import scipy
    env["scipy"] = scipy.__version__
    print("env:", json.dumps(env), flush=True)

    results = {}
    for name in AUDIT_MS:
        i = MS_ORDER.index(name)
        if name == "ogden":
            frame = ms.load_ogden()
            frame["proxy"] = ms.score_frozen(frame, "cnn", device)
        else:
            frame = ms.load_mrna(name)
        results[name] = audit_ms_surface(ms, name, frame, 20261250 + i, 20261260 + i,
                                         frozen_ms["surfaces"][name])
    results["gse304851"] = audit_gse304851(gse)

    files_after = {str(p): sha256(p) for p in input_files()}
    dump_json(files_after, OUT / "results/input_manifest_after.json")
    changed = [p for p in files_before if files_before[p] != files_after.get(p)]
    if changed:
        raise RuntimeError(f"v1 artifacts changed during audit: {changed}")

    summary = {
        "analysis_id": "paper1_tie_robust_audit_v1",
        "protocol_sha256": recorded,
        "environment": env,
        "surfaces": {n: {"headline_frozen": r["headline_frozen"],
                         "reproduction_exact": r["reproduction_exact"],
                         "selected_arm": r["selected_arm"],
                         "verdict": r["verdict"],
                         "gate_verdict": r.get("gate_verdict", "N/A (single-arm surface)"),
                         "variants": {v: {"rel_pct": s.get("relative_regret_reduction_pct"),
                                          "p": s["p"],
                                          "significant": s.get("significant", s.get("significant_benefit"))}
                                      for v, s in r["variants"].items()},
                         "q4_prediction": r["q4_prediction"]}
                     for n, r in results.items()},
        "n_confirmed_robust": sum(r["verdict"] == "CONFIRMED_ROBUST" for r in results.values()),
        "n_fragile": sum(r["verdict"] == "FRAGILE" for r in results.values()),
        "n_artifact": sum(r["verdict"] == "ARTIFACT" for r in results.values()),
        "v1_artifacts_unchanged": True,
    }
    dump_json(summary, OUT / "results/summary.json")
    print(json.dumps(summary, indent=1), flush=True)


if __name__ == "__main__":
    sys.exit(main())