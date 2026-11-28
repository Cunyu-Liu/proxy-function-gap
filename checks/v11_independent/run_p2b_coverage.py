#!/usr/bin/env python3
"""P2b: opportunity-coverage decomposition on frozen T-cell scores (CPU only).

Pre-registered in paper1_p2b_opportunity_coverage_v1/protocol/p2b_coverage_frozen_protocol.json.
New estimand: coverage-to-regret curve; does not re-claim the original fixed-prefix BoN test.
"""
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_p2b_opportunity_coverage_v1")
SRC = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_v3_strict_h1_retry1")
EVAL = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/data/derived/castillo_fixed_pools_v3_strict_h1_retry1")
PROTOCOL_PATH = ROOT / "protocol/p2b_coverage_frozen_protocol.json"
CONTEXTS = ["defined_tcell_r1", "defined_tcell_r2"]
COVERAGES = [16, 32, 48, 64]
SEEDS = list(range(20261129, 20261329))
BASES = set("ACGT")


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def load_context(context):
    labels = pd.read_csv(EVAL / context / "evaluator/labels.tsv.gz", sep="\t")
    records = []
    score_dir = SRC / context / "cnn_scores"
    for path in sorted(score_dir.glob("castillo_*.json")):
        payload = json.loads(path.read_text())
        if not payload["metadata"].get("actual_cuda_inference"):
            raise RuntimeError("Frozen score artifact is not a real CUDA inference record")
        pool_id = path.stem
        for record in payload["records"]:
            record = dict(record)
            record["pool_id"] = pool_id
            records.append(record)
    scores = pd.DataFrame(records)
    if not scores["sequence_id"].is_unique:
        raise RuntimeError("Frozen score sequence_id is not unique")
    merged = labels.merge(scores, on="sequence_id", validate="one_to_one")
    if len(merged) != len(labels):
        raise RuntimeError("Score-label join failed")
    if (merged["utr50_x"] != merged["utr50_y"]).any():
        raise RuntimeError("utr50 mismatch between labels and scores")
    merged = merged.rename(columns={"utr50_x": "utr50"})
    if not merged["utr50"].map(lambda s: len(s) == 50 and not (set(s) - BASES)).all():
        raise RuntimeError("Invalid utr50 in merged frame")
    return merged


def pool_frames(merged):
    pools = {}
    pool_ids = sorted(merged["pool_id"].unique())
    if len(pool_ids) != 16:
        raise RuntimeError(f"Expected 16 pools, found {len(pool_ids)}")
    for pool in pool_ids:
        frame = merged.loc[merged["pool_id"] == pool].reset_index(drop=True)
        if len(frame) != 64:
            raise RuntimeError(f"Pool {pool} has {len(frame)} constructs")
        pools[pool] = frame
    return pools


def run_replicate(labels, scores, ids, order):
    oracle_index = sorted(range(len(labels)), key=lambda i: (-labels[i], ids[i], i))[0]
    oracle_value = labels[oracle_index]
    best_in_subset = sorted(order, key=lambda i: (-labels[i], ids[i], i))[0]
    best_value = labels[best_in_subset]
    selected = sorted(order, key=lambda i: (-scores[i], ids[i], i))[0]
    selected_value = labels[selected]
    regret = oracle_value - selected_value
    opportunity = oracle_value - best_value
    within_tail = best_value - selected_value
    assert abs(regret - (opportunity + within_tail)) < 1e-9, "decomposition identity violated"
    return regret, opportunity, within_tail


def main():
    protocol = json.loads(PROTOCOL_PATH.read_text())
    recorded = ROOT / "protocol/p2b_protocol_sha256.txt"
    digest = sha256(PROTOCOL_PATH)
    if recorded.exists():
        assert recorded.read_text().strip() == digest, "protocol hash changed after freezing"
    else:
        recorded.write_text(digest + "\n")

    results = {"analysis_id": protocol["analysis_id"], "contexts": {}}
    for context in CONTEXTS:
        merged = load_context(context)
        pools = pool_frames(merged)
        pool_ids = sorted(pools)
        n_pools = len(pool_ids)
        # per-pool arrays
        pool_labels = {p: pools[p]["measured_rl"].to_numpy(dtype=float) for p in pool_ids}
        pool_scores = {p: pools[p]["proxy_mean"].to_numpy(dtype=float) for p in pool_ids}
        pool_ids_list = {p: pools[p]["sequence_id"].astype(str).tolist() for p in pool_ids}

        curves = {c: {"regret": [], "opportunity": [], "within_tail": []} for c in COVERAGES}
        pool_contrasts = []
        for pool in pool_ids:
            labels = pool_labels[pool]
            scores = pool_scores[pool]
            ids = pool_ids_list[pool]
            per_c = {c: [] for c in COVERAGES}
            for seed in SEEDS:
                order = [int(i) for i in np.random.default_rng(seed).permutation(64)]
                for c in COVERAGES:
                    subset = order[:c]
                    regret, opportunity, within_tail = run_replicate(labels, scores, ids, subset)
                    curves[c]["regret"].append(regret)
                    curves[c]["opportunity"].append(opportunity)
                    curves[c]["within_tail"].append(within_tail)
                    per_c[c].append((regret, opportunity, within_tail))
            pool_contrasts.append({"pool": pool, "per_coverage": {
                str(c): {"regret": float(np.mean([x[0] for x in per_c[c]])),
                         "opportunity": float(np.mean([x[1] for x in per_c[c]])),
                         "within_tail": float(np.mean([x[2] for x in per_c[c]]))} for c in COVERAGES}})
            print(f"[{context}] pool {pool} done", flush=True)

        # pool-level means (unit of inference = pool)
        pool_means = {str(c): {
            "regret": float(np.mean([pc["per_coverage"][str(c)]["regret"] for pc in pool_contrasts])),
            "opportunity": float(np.mean([pc["per_coverage"][str(c)]["opportunity"] for pc in pool_contrasts])),
            "within_tail": float(np.mean([pc["per_coverage"][str(c)]["within_tail"] for pc in pool_contrasts])),
        } for c in COVERAGES}

        contrasts = {}
        for component in ("opportunity", "within_tail", "regret"):
            for a, b in ((16, 32), (32, 48), (48, 64), (16, 64)):
                deltas = np.asarray([pc["per_coverage"][str(b)][component] - pc["per_coverage"][str(a)][component]
                                     for pc in pool_contrasts])
                rng = np.random.default_rng(20261201)
                reps = np.empty(10000)
                for r in range(10000):
                    sampled = rng.integers(0, n_pools, size=n_pools)
                    reps[r] = deltas[sampled].mean()
                ci = [float(x) for x in np.percentile(reps, [2.5, 97.5])]
                p = min(1.0, 2 * min(((reps >= 0).sum() + 1) / 10001, ((reps <= 0).sum() + 1) / 10001))
                contrasts[f"{component}_{a}_to_{b}"] = {
                    "delta": float(deltas.mean()), "ci95": ci, "p_two_sided_sign": float(p),
                    "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}

        monotone = all(pool_means[str(c)]["opportunity"] > pool_means[str(c2)]["opportunity"]
                       for c, c2 in zip(COVERAGES[:-1], COVERAGES[1:]))
        opp_dom = abs(contrasts["opportunity_16_to_64"]["delta"]) > abs(contrasts["within_tail_16_to_64"]["delta"])
        context_result = {
            "pools": n_pools,
            "replicates_per_pool": len(SEEDS),
            "pool_means": pool_means,
            "contrasts": contrasts,
            "monotone_opportunity_decrease": bool(monotone),
            "opportunity_dominates_within_tail": bool(opp_dom),
            "h_cov_1": bool(monotone and contrasts["opportunity_16_to_64"]["significant"]
                            and contrasts["opportunity_16_to_64"]["delta"] < 0),
            "h_cov_2": bool(opp_dom),
            "h_cov_3": bool(contrasts["regret_16_to_64"]["delta"] < 0),
            "success_rule": protocol["success_rule"],
        }
        results["contexts"][context] = context_result
        pd.DataFrame([{"pool": pc["pool"], **{f"{c}_{k}": v for c, d in pc["per_coverage"].items()
                                               for k, v in d.items()}} for pc in pool_contrasts]).to_csv(
            ROOT / f"results/{context}_pool_contrasts.tsv", sep="\t", index=False)
        print(json.dumps({context: {k: v for k, v in context_result.items() if k != "success_rule"}}, indent=1), flush=True)

    dump_json(results, ROOT / "results/summary.json")
    print("summary written")


if __name__ == "__main__":
    sys.exit(main())
