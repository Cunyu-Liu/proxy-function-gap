#!/usr/bin/env python3
"""Pre-registered v3 extension of the cross-scenario tail association to n=18.

Protocol: protocol/tail_association_v3_extension_frozen_protocol.json (frozen before any
v3 computation). Same statistics as v1/v2 plus the pre-registered Williams/Steiger test
for the dependent-correlation superiority question.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_tail_association_v3_extension")
V2 = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_tail_association_v2_extension")
P1C = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_p1c_cao_adaptation_v1")
CAO = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_independent_cao_v1")
PROTOCOL_PATH = ROOT / "protocol/tail_association_v3_extension_frozen_protocol.json"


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
    y = np.asarray(y)
    count = 0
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


def williams_test(r_xy, r_xz, r_yz, n):
    """Williams/Steiger t for comparing two dependent correlations sharing y."""
    if n <= 3:
        return float("nan")
    det = 1 - r_yz ** 2
    if det <= 0:
        return float("nan")
    diff = r_xy - r_xz
    numerator = (n - 1) * (1 + r_yz)
    denominator = ((2 * (n - 1) / (n - 3)) * det
                   + (diff ** 2) * (1 + r_yz) / (2 * r_yz) if r_yz != 0
                   else (2 * (n - 1) / (n - 3)) * det)
    t = diff * np.sqrt(numerator / denominator)
    p = 2 * (1 - stats.t.cdf(abs(t), df=n - 3))
    return float(p)


def main():
    protocol = json.loads(PROTOCOL_PATH.read_text())
    recorded = ROOT / "protocol/v3_protocol_sha256.txt"
    digest = sha256(PROTOCOL_PATH)
    if recorded.exists():
        assert recorded.read_text().strip() == digest, "protocol hash changed after freezing"
    else:
        recorded.write_text(digest + "\n")
    run_dir = ROOT / "results"
    run_dir.mkdir(parents=True, exist_ok=True)

    base = json.loads((V2 / "results/tail_audit_v2_extension.json").read_text())
    base_rows = base["rows"] if isinstance(base, dict) and "rows" in base else base
    new_rows = []
    p1c = json.loads((P1C / "results/pc3/summary.json").read_text())
    for arm, proxy in (("frozen_incumbent", "frozen 4-mer MLP ensemble"),
                       ("adapted_mlp", "4-mer MLP retrained on Cao train split (3 seeds)"),
                       ("adapted_ridge", "additive ridge retrained on Cao train split")):
        entry = p1c["arms"][arm]
        new_rows.append({
            "scenario": f"Cao PC3 {arm.replace('_', ' ')} (gene-isolated test split)",
            "family": "mRNA", "endpoint": "endogenous TE", "status": "null",
            "tail_recall_decile": entry["tail_recall_decile"],
            "global_spearman": entry["global_spearman"],
            "relative_regret_reduction_pct": entry["relative_regret_reduction_pct"],
            "proxy": proxy,
            "metric_source": f"paper1_p1c_cao_adaptation_v1 results/pc3 arms.{arm}",
        })
    cds = json.loads((CAO / "results/pc3_cdsstrip/summary.json").read_text())
    new_rows.append({
        "scenario": "Cao PC3 CDS-stripped (frozen proxy)", "family": "mRNA",
        "endpoint": "endogenous TE", "status": "null",
        "tail_recall_decile": cds["unified_tail_diagnostic"]["tail_recall_decile"],
        "global_spearman": cds["unified_tail_diagnostic"]["global_spearman"],
        "relative_regret_reduction_pct": cds["primary"]["relative_regret_reduction_pct"],
        "proxy": "frozen 4-mer MLP ensemble",
        "metric_source": "paper1_independent_cao_v1 results/pc3_cdsstrip",
    })

    rows = base_rows + new_rows
    tail = [float(r["tail_recall_decile"]) for r in rows]
    glob = [float(r["global_spearman"]) for r in rows]
    outcome = [float(r["relative_regret_reduction_pct"]) for r in rows]
    n = len(rows)
    print(f"v3 rows: {n}", flush=True)

    rho_tail, p_tail = permutation_p(tail, outcome, 200000, 20261128)
    rho_global, p_global = permutation_p(glob, outcome, 200000, 20261128)
    diff_ci = bootstrap_difference_ci(tail, glob, outcome, 10000, 20261129)
    r_yz = rho(tail, glob)
    williams_p = williams_test(rho_tail, rho_global, r_yz, n)
    bootstrap_confirms = bool(diff_ci[0] > 0)
    williams_confirms = bool(williams_p < 0.05 and rho_tail > rho_global)
    if williams_confirms and not bootstrap_confirms:
        verdict = "supported_by_dependent_correlation_test_not_by_scenario_bootstrap"
    elif williams_confirms and bootstrap_confirms:
        verdict = "confirmed"
    else:
        verdict = "not_confirmed"

    n_loo = []
    for i in range(n):
        keep = [j for j in range(n) if j != i]
        n_loo.append(rho(np.asarray(tail)[keep], np.asarray(outcome)[keep]))
    frozen_only = [r for r in rows if "Ogden" not in r["scenario"]]
    sub_tail = [float(r["tail_recall_decile"]) for r in frozen_only]
    sub_glob = [float(r["global_spearman"]) for r in frozen_only]
    sub_out = [float(r["relative_regret_reduction_pct"]) for r in frozen_only]
    no_newtask = [r for r in rows if not r["scenario"].startswith("Ogden")]

    summary = {
        "analysis_id": protocol["analysis_id"],
        "frozen_utc": protocol["frozen_utc"],
        "n_rows": n,
        "rho_tail": rho_tail, "p_tail": p_tail,
        "rho_global": rho_global, "p_global": p_global,
        "rho_tail_minus_global": rho_tail - rho_global,
        "difference_ci95": diff_ci,
        "bootstrap_ci_excludes_zero": bootstrap_confirms,
        "williams_p": williams_p,
        "williams_df": n - 3,
        "williams_confirms": williams_confirms,
        "verdict": verdict,
        "success_rule": protocol["primary_test"]["success_rule"],
        "superiority_test_primary": protocol["superiority_test_primary"],
        "leave_one_out": {"rho_tail_min": float(min(n_loo)), "rho_tail_max": float(max(n_loo))},
        "sensitivity": {
            "frozen_proxy_only_n": len(frozen_only),
            "rho_tail": rho(sub_tail, sub_out), "rho_global": rho(sub_glob, sub_out),
            "no_new_task_n": len(no_newtask),
            "no_new_task_rho_tail": rho([float(r["tail_recall_decile"]) for r in no_newtask],
                                        [float(r["relative_regret_reduction_pct"]) for r in no_newtask]),
        },
        "relationship_to_original": protocol["relationship_to_original"],
        "rows": rows,
        "new_rows": new_rows,
    }
    dump_json(summary, run_dir / "summary.json")
    (run_dir / "tail_audit_v3_extension.json").write_text(json.dumps(
        {"rows": rows, "source": "v2 extension + P1c frozen artifacts"}, indent=1) + "\n")
    print(json.dumps({k: summary[k] for k in (
        "n_rows", "rho_tail", "p_tail", "rho_global", "p_global",
        "difference_ci95", "williams_p", "verdict")}, indent=1))
    print(json.dumps(summary["sensitivity"], indent=1))


if __name__ == "__main__":
    sys.exit(main())
