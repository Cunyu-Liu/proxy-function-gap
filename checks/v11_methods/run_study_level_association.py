#!/usr/bin/env python3
"""Pre-registered study-level robustness of the tail association (pseudo-replication check).

Protocol: protocol/study_level_association_frozen_protocol.json (frozen before computation).
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_study_level_association_v1")
V3 = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_tail_association_v3_extension")
PROTOCOL_PATH = ROOT / "protocol/study_level_association_frozen_protocol.json"


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def rho(x, y):
    return float(stats.spearmanr(x, y).statistic)


def main():
    protocol = json.loads(PROTOCOL_PATH.read_text())
    recorded = ROOT / "protocol/study_protocol_sha256.txt"
    digest = sha256(PROTOCOL_PATH)
    if recorded.exists():
        assert recorded.read_text().strip() == digest
    else:
        recorded.write_text(digest + "\n")
    run_dir = ROOT / "results"
    run_dir.mkdir(parents=True, exist_ok=True)

    base = json.loads((V3 / "results/tail_audit_v3_extension.json").read_text())
    rows = base["rows"] if isinstance(base, dict) and "rows" in base else base
    by_scenario = {r["scenario"]: r for r in rows}
    study_rows = []
    for study, scenarios in protocol["aggregation"]["study_map"].items():
        members = [by_scenario[s] for s in scenarios if s in by_scenario]
        if not members:
            raise RuntimeError(f"study {study} has no rows")
        outcomes = [m["relative_regret_reduction_pct"] for m in members]
        if all(o is None for o in outcomes):
            continue
        finite = [m for m in members if m["relative_regret_reduction_pct"] is not None]
        study_rows.append({
            "study": study,
            "n_scenarios": len(finite),
            "tail_recall_decile": float(np.mean([m["tail_recall_decile"] for m in finite])),
            "global_spearman": float(np.mean([m["global_spearman"] for m in finite])),
            "relative_regret_reduction_pct": float(np.mean([m["relative_regret_reduction_pct"] for m in finite])),
        })
    tail = [r["tail_recall_decile"] for r in study_rows]
    glob = [r["global_spearman"] for r in study_rows]
    out = [r["relative_regret_reduction_pct"] for r in study_rows]
    n = len(study_rows)
    print(f"study rows: {n}", flush=True)

    rng = np.random.default_rng(20261128)
    observed_tail = rho(tail, out)
    observed_glob = rho(glob, out)
    count_t = count_g = 0
    y = np.asarray(out)
    for _ in range(200000):
        perm = rng.permutation(y)
        if rho(tail, perm) >= observed_tail:
            count_t += 1
        if rho(glob, perm) >= observed_glob:
            count_g += 1
    p_tail = (count_t + 1) / 200001
    p_glob = (count_g + 1) / 200001

    rng_b = np.random.default_rng(20261129)
    diffs = np.empty(10000)
    for b in range(10000):
        idx = rng_b.integers(0, n, size=n)
        if len(set(idx.tolist())) < 3:
            diffs[b] = np.nan
            continue
        diffs[b] = rho(np.asarray(tail)[idx], np.asarray(out)[idx]) - rho(np.asarray(glob)[idx], np.asarray(out)[idx])
    valid = diffs[~np.isnan(diffs)]
    ci = [float(x) for x in np.percentile(valid, [2.5, 97.5])]

    r_yz = rho(tail, glob)
    diff = observed_tail - observed_glob
    det = 1 - r_yz ** 2
    num = (n - 1) * (1 + r_yz)
    den = (2 * (n - 1) / (n - 3)) * det + (diff ** 2) * (1 + r_yz) / (2 * r_yz) if r_yz != 0 else (2 * (n - 1) / (n - 3)) * det
    t = diff * np.sqrt(num / den)
    williams_p = float(2 * (1 - stats.t.cdf(abs(t), df=n - 3)))

    summary = {
        "analysis_id": protocol["analysis_id"],
        "n_studies": n,
        "study_rows": study_rows,
        "rho_tail": observed_tail, "p_tail": p_tail,
        "rho_global": observed_glob, "p_global": p_glob,
        "difference_ci95": ci,
        "williams_p": williams_p,
        "bootstrap_ci_excludes_zero": bool(ci[0] > 0),
        "superiority_confirmed": bool(ci[0] > 0 and p_tail < 0.05 and observed_tail > observed_glob),
        "relationship_to_scenario_level": protocol["relationship_to_scenario_level"],
    }
    dump_json(summary, run_dir / "summary.json")
    print(json.dumps({k: summary[k] for k in ("n_studies", "rho_tail", "p_tail", "rho_global",
                                              "difference_ci95", "williams_p", "superiority_confirmed")}, indent=1))


if __name__ == "__main__":
    sys.exit(main())
