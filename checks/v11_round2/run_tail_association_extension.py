#!/usr/bin/env python3
"""Pre-registered extension of the cross-scenario tail association to n=14.

Protocol: protocol/tail_association_v2_extension_frozen_protocol.json (frozen before any
extended computation). Same pre-registered statistics as the original n=10 test; the four
new rows come from V11 frozen artifacts.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_tail_association_v2_extension")
V2 = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/cross_scenario_tail_audit_v2")
CAO = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_independent_cao_v1")
OGDEN = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_independent_ogden_v1")
PROTOCOL_PATH = ROOT / "protocol/tail_association_v2_extension_frozen_protocol.json"


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def rho(x, y):
    return float(stats.spearmanr(x, y).statistic)


def permutation_p(x, y, replicates, seed):
    rng = np.random.default_rng(seed)
    observed = rho(x, y)
    count = 0
    y = np.asarray(y)
    for _ in range(replicates):
        if rho(x, rng.permutation(y)) >= observed:
            count += 1
    return observed, (count + 1) / (replicates + 1)


def bootstrap_difference_ci(tail, glob, outcome, replicates, seed):
    rng = np.random.default_rng(seed)
    diffs = np.empty(replicates)
    n = len(outcome)
    for b in range(replicates):
        idx = rng.integers(0, n, size=n)
        if len(set(idx.tolist())) < 3:
            diffs[b] = np.nan
            continue
        diffs[b] = rho(np.asarray(tail)[idx], np.asarray(outcome)[idx]) - \
                   rho(np.asarray(glob)[idx], np.asarray(outcome)[idx])
    valid = diffs[~np.isnan(diffs)]
    return [float(x) for x in np.percentile(valid, [2.5, 97.5])]


def loo(tail, glob, outcome):
    rows = []
    n = len(outcome)
    for i in range(n):
        keep = [j for j in range(n) if j != i]
        rows.append({"dropped": i,
                     "rho_tail": rho(np.asarray(tail)[keep], np.asarray(outcome)[keep]),
                     "rho_global": rho(np.asarray(glob)[keep], np.asarray(outcome)[keep])})
    return rows


def main():
    protocol = json.loads(PROTOCOL_PATH.read_text())
    recorded = ROOT / "protocol/extension_protocol_sha256.txt"
    digest = sha256(PROTOCOL_PATH)
    if recorded.exists():
        assert recorded.read_text().strip() == digest, "protocol hash changed after freezing"
    else:
        recorded.write_text(digest + "\n")
    run_dir = ROOT / "results"
    run_dir.mkdir(parents=True, exist_ok=True)

    base = json.loads((V2 / "tail_audit_v2.json").read_text())
    base_rows = base["rows"] if isinstance(base, dict) and "rows" in base else base
    new_rows = []
    for pool, tag in (("pc3", "Cao PC3 endogenous TE (frozen proxy)"),
                      ("HEK_Andrev2015", "Cao HEK293T endogenous TE (frozen proxy)"),
                      ("Muscle", "Cao muscle endogenous TE (frozen proxy)")):
        summary = json.loads((CAO / f"results/{pool}/summary.json").read_text())
        new_rows.append({
            "scenario": tag, "family": "mRNA", "endpoint": "endogenous TE", "status": "null",
            "relative_regret_reduction_pct": summary["primary"]["relative_regret_reduction_pct"],
            "tail_recall_decile": summary["unified_tail_diagnostic"]["tail_recall_decile"],
            "global_spearman": summary["unified_tail_diagnostic"]["global_spearman"],
            "proxy": "frozen 4-mer MLP ensemble",
            "metric_source": f"paper1_independent_cao_v1 results/{pool}",
        })
    ogden = json.loads((OGDEN / "results/summary.json").read_text())
    new_rows.append({
        "scenario": "Ogden AAV2 liver tropism (new-task CNN)", "family": "gene therapy",
        "endpoint": "log2 liver tropism", "status": "positive",
        "relative_regret_reduction_pct": ogden["primary_cap16"]["relative_regret_reduction_pct"],
        "tail_recall_decile": ogden["unified_tail_diagnostic"]["tail_recall_decile"],
        "global_spearman": ogden["unified_tail_diagnostic"]["global_spearman"],
        "proxy": "3-seed 1D CNN ensemble",
        "metric_source": "paper1_independent_ogden_v1 results/summary.json",
    })

    rows = [r for r in base_rows if r.get("relative_regret_reduction_pct") is not None] + new_rows
    tail = [float(r["tail_recall_decile"]) for r in rows]
    glob = [float(r["global_spearman"]) for r in rows]
    outcome = [float(r["relative_regret_reduction_pct"]) for r in rows]
    n = len(rows)
    print(f"extended rows: {n}", flush=True)

    rho_tail, p_tail = permutation_p(tail, outcome, 200000, 20261128)
    rho_global, p_global = permutation_p(glob, outcome, 200000, 20261128)
    diff_ci = bootstrap_difference_ci(tail, glob, outcome, 10000, 20261129)
    success = bool(rho_tail > rho_global and p_tail < 0.05 and diff_ci[0] > 0)
    loo_rows = loo(tail, glob, outcome)

    frozen_only = [r for r in rows if "frozen proxy" in r["scenario"] or "new-task CNN" in r["scenario"]]
    # subset: original 10 + three Cao frozen rows (exclude Ogden new-task), descriptive
    subset_rows = [r for r in rows if not (r["scenario"].startswith("Ogden"))]
    sub_tail = [float(r["tail_recall_decile"]) for r in subset_rows]
    sub_glob = [float(r["global_spearman"]) for r in subset_rows]
    sub_out = [float(r["relative_regret_reduction_pct"]) for r in subset_rows]

    summary = {
        "analysis_id": protocol["analysis_id"],
        "frozen_utc": protocol["frozen_utc"],
        "n_rows": n,
        "rho_tail": rho_tail, "p_tail": p_tail,
        "rho_global": rho_global, "p_global": p_global,
        "difference_ci95": diff_ci,
        "success_rule_met": success,
        "success_rule": protocol["primary_test"]["success_rule"],
        "leave_one_out": {
            "rho_tail_min": min(r["rho_tail"] for r in loo_rows),
            "rho_tail_max": max(r["rho_tail"] for r in loo_rows),
            "rows": loo_rows,
        },
        "sensitivity_frozen_only_n13": {
            "n": len(subset_rows),
            "rho_tail": rho(sub_tail, sub_out),
            "rho_global": rho(sub_glob, sub_out),
        },
        "relationship_to_original": protocol["relationship_to_original"],
        "rows": rows,
        "new_rows": new_rows,
    }
    dump_json(summary, run_dir / "summary.json")
    (run_dir / "tail_audit_v2_extension.json").write_text(json.dumps(
        {"rows": rows, "source": "tail_audit_v2 + V11 frozen artifacts"}, indent=1) + "\n")
    print(json.dumps({k: summary[k] for k in (
        "n_rows", "rho_tail", "p_tail", "rho_global", "p_global",
        "difference_ci95", "success_rule_met")}, indent=1))
    print(json.dumps(summary["sensitivity_frozen_only_n13"], indent=1))


if __name__ == "__main__":
    sys.exit(main())
