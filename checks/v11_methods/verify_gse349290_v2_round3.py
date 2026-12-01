#!/usr/bin/env python3
"""Round-3 verification of GSE349290 v2 (CPU-only, independent of round 2).

(1) Byte-level deterministic reconstruction of summary.json from the saved
boot/reg arrays + gate/audit JSONs + scores npz (third aggregation path).
(2) Third selection implementation (heapq) on 50 algorithm seeds, all arms.
(3) Input-hash re-assertion and one-shot/freeze ordering evidence.
"""
import hashlib
import heapq
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_gse349290_v2"
V1 = TEAMS / "paper1_gse349290_quasiprospective_v1"
KMER = TEAMS / "kmer_proxy_v1_retry1/training"
SEEDS = list(range(20261129, 20261329))
REPLICATES = 10000
CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "ok": bool(ok), "detail": str(detail)})
    if not ok:
        print(f"FAIL {name}: {detail}", flush=True)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    Path(path).write_text(json.dumps(value, indent=1, sort_keys=True) + "\n")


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


def mean_regret(labels, scores9, irank, perms):
    ov = oracle_value(labels, irank)
    chosen = perms[:, 0] if scores9 is None else select_batch(scores9, irank, perms)
    return float((ov - labels[chosen]).mean()), ov - labels[chosen]


def tail_recall(labels, scores9, ids):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    ptop = set(sorted(range(n), key=lambda i: (-scores9[i], ids[i], i))[:k])
    ttop = set(sorted(range(n), key=lambda i: (-labels[i], ids[i], i))[:k])
    return len(ptop & ttop) / k, k


def degeneracy(scores):
    raw = np.asarray(scores, dtype=float)
    uniq, counts = np.unique(np.round(raw, 9), return_counts=True)
    return {"n_unique_raw": int(len(np.unique(raw))), "n_unique_round9": int(len(uniq)),
            "max_tie_group9": int(counts.max()), "max_tie_frac9": float(counts.max() / len(raw)),
            "score_span": float(raw.max() - raw.min()),
            "degenerate": bool(counts.max() / len(raw) >= 0.5)}


def sign_p(values, replicates):
    return min(1.0, 2 * min(((values >= 0).sum() + 1) / (replicates + 1),
                            ((values <= 0).sum() + 1) / (replicates + 1)))


def main():
    protocol = json.loads((ROOT / "protocol/gse349290_v2_frozen_protocol.json").read_text())
    digest = sha256(ROOT / "protocol/gse349290_v2_frozen_protocol.json")
    check("protocol_sha", digest == (ROOT / "protocol/gse349290_v2_protocol_sha256.txt").read_text().strip())
    check("derived_hash", sha256(V1 / "derived/gse349290_5utr_derived.tsv.gz") == protocol["data"]["derived_sha256"])
    for s, d in protocol["arms"]["control_frozen_proxy"]["checkpoint_sha256"].items():
        check(f"ckpt_{s}", sha256(KMER / s / "best.pt") == d)
    summary = json.loads((ROOT / "results/summary.json").read_text())
    gate = json.loads((ROOT / "results/gate_audit.json").read_text())
    ca = json.loads((ROOT / "results/cnn_audit.json").read_text())
    ra = json.loads((ROOT / "results/ridge_audit.json").read_text())
    z = np.load(ROOT / "results/scores_all.npz")
    boot = np.load(ROOT / "results/boot/gse349290_v2.npz")
    test = z["half"] == "test"
    tl, tids, tcl = z["label"][test], z["id"][test], z["tile"][test]
    n = len(tl)
    selected = gate["selected_arm"]
    arms_raw = {"cnn_bon": z["s_cnn_raw"][test], "kmer_ridge_bon": z["s_ridge_raw"][test],
                "frozen_bon": z["s_frozen_raw"][test], "random_n": None,
                "rgs": z["s_cnn_raw"][test] if selected == "cnn" else z["s_ridge_raw"][test]}
    regs = {name: float(boot[f"reg_{name}"].mean()) for name in arms_raw}
    boots = {name: boot[f"boot_{name}"] for name in arms_raw}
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
    sel_raw = arms_raw["rgs"]
    gaps = np.diff(np.sort(np.unique(sel_raw)))
    min_gap = float(gaps[gaps > 0].min()) if len(gaps[gaps > 0]) else 0.0
    guard = {"selected_arm": selected, "min_nonzero_raw_gap": min_gap,
             "selection_invariance_certificate": bool(min_gap > 2e-10)}
    jitter_table = {}
    irank = id_ranks(tids)
    perms = perms_matrix(n, SEEDS)
    for name, raw in [("cnn", arms_raw["cnn_bon"]), ("ridge", arms_raw["kmer_ridge_bon"]), ("frozen", arms_raw["frozen_bon"])]:
        row = {}
        for eps in [1e-10, 1e-12]:
            u = np.array([int(hashlib.sha256(f"gse349290v2-jitter:{i}".encode()).hexdigest()[:16], 16) / 2**64 for i in tids])
            m, _ = mean_regret(tl, raw + u * eps, irank, perms)
            row[f"rel_pct_jitter_{eps:g}"] = 100.0 * (random_mean - m) / random_mean
        jitter_table[name] = row
    check("certificate_holds", guard["selection_invariance_certificate"],
          "if False, jitter bootstrap branch must be reconstructed instead")
    cnn_val_r2 = ca["inner_configs"][ca["selected_config"]]["val_r2"]
    ridge_val_r2 = ra["selected_val_r2"]
    mx = max(cnn_val_r2, ridge_val_r2)
    sp = arm_results["rgs"]["global_spearman"]
    diagnosis = "D1_intrinsic_noise_or_small_effects" if mx < 0.02 else (
        "D2_learnable_train_signal_does_not_transfer" if mx >= 0.05 and sp < 0.10 else "D3_descriptive_mixed")
    v1_anchor = {"v1_frozen_mean_regret": 4.559841812591893,
                 "v2_frozen_mean_regret": regs["frozen_bon"],
                 "delta": regs["frozen_bon"] - 4.559841812591893,
                 "within_0.05": bool(abs(regs["frozen_bon"] - 4.559841812591893) <= 0.05),
                 "descriptive_only": True}
    s1 = bool(contrasts["rgs_minus_random"]["significant"] and contrasts["rgs_minus_random"]["delta"] < 0)
    s2 = bool(s1 and arm_results["rgs"]["relative_regret_reduction_pct"] >= 10.0)
    mechanical_better = min(["cnn_bon", "kmer_ridge_bon", "frozen_bon"], key=lambda a: regs[a])
    rebuilt = {
        "analysis_id": protocol["analysis_id"],
        "protocol_sha256": digest,
        "prior_evaluation_disclosure": protocol["prior_evaluation_disclosure"],
        "selection_selftest": summary["selection_selftest"],
        "n_test": n, "test_tiles": len(set(tcl.tolist())),
        "gate": gate, "arms": arm_results, "contrasts": contrasts,
        "selected_arm": selected,
        "mechanical_better_arm": mechanical_better,
        "selected_better_arm_mechanical": bool(("cnn" if selected == "cnn" else "ridge") ==
                                               {"cnn_bon": "cnn", "kmer_ridge_bon": "ridge", "frozen_bon": "frozen"}[mechanical_better]),
        "perturbation_guard": guard, "jitter_point_sensitivity": jitter_table,
        "diagnosis": {"rule": diagnosis, "cnn_inner_val_r2": cnn_val_r2,
                      "ridge_inner_val_r2": ridge_val_r2, "selected_test_spearman": sp},
        "v1_frozen_anchor": v1_anchor,
        "S1_significant_benefit": s1, "S2_substantial": s2,
        "success_rules": protocol["success_failure_rules"],
        "statistical_compute": "CPU float64; CUDA used exclusively for CNN training/inference and frozen proxy inference",
        "negative_results_retained": True,
    }
    rebuilt_bytes = (json.dumps(rebuilt, indent=1, sort_keys=True) + "\n").encode()
    orig_bytes = (ROOT / "results/summary.json").read_bytes()
    check("summary_byte_rebuild", rebuilt_bytes == orig_bytes,
          f"rebuilt {len(rebuilt_bytes)}B vs orig {len(orig_bytes)}B")
    if rebuilt_bytes != orig_bytes:
        (ROOT / "results/summary_rebuilt_round3.json").write_bytes(rebuilt_bytes)

    # third selection implementation: heapq on 50 seeds, all arms
    sub_seeds = SEEDS[:50]
    for name, raw in arms_raw.items():
        s9 = None if raw is None else np.round(raw, 9)
        ov = sorted(range(n), key=lambda i: (-tl[i], tids[i], i))[0]
        diffs = []
        for s in sub_seeds:
            order = np.random.default_rng(s).permutation(n)
            if s9 is None:
                idx = int(order[0])
            else:
                idx = heapq.nsmallest(1, order[:16].tolist(), key=lambda i: (-s9[i], tids[i], int(i)))[0]
            want = boot[f"reg_{name}"][SEEDS.index(s)]
            diffs.append(abs((tl[ov] - tl[idx]) - want))
        check(f"heapq_selection_{name}", max(diffs) == 0.0, f"maxdiff={max(diffs)}")

    # freeze ordering evidence: protocol file mtime <= gate_audit mtime <= summary mtime
    p_mt = (ROOT / "protocol/gse349290_v2_frozen_protocol.json").stat().st_mtime
    g_mt = (ROOT / "results/gate_audit.json").stat().st_mtime
    s_mt = (ROOT / "results/summary.json").stat().st_mtime
    check("freeze_before_gate_before_test", p_mt <= g_mt <= s_mt, f"{p_mt} {g_mt} {s_mt}")
    check("gate_recorded_flag", gate["recorded_before_test_evaluation"] is True)
    check("one_shot_summary_unique", summary["analysis_id"] == "paper1_gse349290_v2")

    n_fail = sum(1 for c in CHECKS if not c["ok"])
    out = {"round": 3, "n_checks": len(CHECKS), "n_fail": n_fail, "checks": CHECKS}
    dump_json(out, ROOT / "results/round3_results.json")
    print(json.dumps({"round3": "PASS" if n_fail == 0 else "FAIL", "n_checks": len(CHECKS), "n_fail": n_fail}), flush=True)
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())