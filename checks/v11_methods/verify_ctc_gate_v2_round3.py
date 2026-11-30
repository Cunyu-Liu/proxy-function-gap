#!/usr/bin/env python3
"""CTC-Gate v2 verification round 3: third implementation from saved score artifacts.

Independence vs rounds 1-2:
  - ranks via scipy.stats.rankdata(method='ordinal') on negated scores;
  - elite via np.lexsort (different algorithm from argsort and pure-python sort);
  - quantile index via pure integer arithmetic ceil (no float, no Fraction);
  - t via empirical-CDF search over unique elite ranks (not order-statistic indexing);
  - synthetic edge-case tests against the ACTUAL v2 module functions (cap -> +inf,
    gate semantics with infinite arms, m-vs-k reporting fix);
  - iid Bonferroni MC cross-check with exact Beta-order-statistic values.
CPU only; reads the round-1 NPZ artifacts and summaries read-only.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_ctc_gate_v2"
PROTOCOL_PATH = Path(__file__).resolve().parent / "ctc_gate_v2_frozen_protocol.json"
PROTOCOL_SHA256 = "5f3e8ae9a7c6e5caa6fc6a2a0bc88bc98c1518c8368cd0820a61c978e92ddc4f"


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def certificate3(labels, scores, num, den, cap=False):
    """alpha = num/den exactly; q = ceil((m+1)*(den-num)/den) by integer math.
    cap=True reproduces the v1 min(q,m) truncation (for the frozen-v1 anchor only)."""
    n = len(labels)
    k = max(3, -(-n // 10))
    elite = np.lexsort((np.arange(n), -labels))[:k]
    ranks = stats.rankdata(-scores, method="ordinal").astype(int)
    er = np.sort(ranks[elite])
    m = len(er)
    q = -(-((m + 1) * (den - num)) // den)
    if cap:
        q = min(q, m)
    if q > m:
        return None, k, m, q
    vals, counts = np.unique(er, return_counts=True)
    cum = np.cumsum(counts)
    idx = int(np.searchsorted(cum, q, side="left"))
    return int(vals[idx]), k, m, q


def main():
    if sha256(PROTOCOL_PATH) != PROTOCOL_SHA256:
        raise RuntimeError("protocol hash mismatch")
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import run_ctc_gate_v2 as V2
    import run_ctc_gate as V1code

    summary = json.loads((ROOT / "results/summary.json").read_text())
    rows = {r["surface"]: r for r in summary["rows"]}
    v1_rows = {r["surface"]: r for r in json.loads(
        (TEAMS / "paper1_ctc_gate_v1/results/summary.json").read_text())["rows"]}

    checks = []
    all_pass = True
    for name, row in rows.items():
        art = np.load(ROOT / "results/artifacts" / f"{name}.npz", allow_pickle=True)
        dl = art["dev_labels"]
        tp, k_req, m, q = certificate3(dl, art["dev_proxy"], 1, 20)
        tf, _, mf, qf = certificate3(dl, art["dev_ridge"], 1, 20)
        trusts = (tp is not None) and (tf is None or tp <= tf)
        tp1, _, _, _ = certificate3(dl, art["dev_proxy"], 1, 10, cap=True)
        tf1, _, _, _ = certificate3(dl, art["dev_ridge"], 1, 10, cap=True)
        c = {"surface": name,
             "m_match": bool(m == mf == row["m_dev"]),
             "k_match": bool(k_req == row["k_dev_requested"]),
             "q_match": bool(q == qf == row["q_v2"]),
             "t_primary_match": tp == row["t_primary"],
             "t_fallback_match": tf == row["t_fallback"],
             "trusts_match": bool(trusts == row["ctc_trusts"]),
             "v1_t_primary_match_frozen": tp1 == v1_rows[name]["t_primary"],
             "v1_t_fallback_match_frozen": tf1 == v1_rows[name]["t_fallback"]}
        c["pass"] = bool(all(c[k] for k in c if k.endswith("match") or k == "m_match"))
        all_pass = all_pass and c["pass"]
        checks.append(c)
        print(json.dumps(c), flush=True)

    edge = {}
    rng = np.random.default_rng(20261136)
    lab50 = rng.normal(size=50)
    sc50 = rng.normal(size=50)
    t_cap, k_cap, m_cap, q_cap = V2.conformal_cover_quantile_v2(lab50, sc50, alpha=0.01)
    edge["cap_m5_alpha001_returns_inf"] = (t_cap is None and m_cap == 5 and q_cap == 6)
    t_v1_cap, _ = V1code.conformal_cover_quantile(lab50, sc50, alpha=0.01)
    edge["v1_cap_defect_reproduced_finite"] = isinstance(t_v1_cap, int)
    edge["gate_inf_inf_reject"] = V2.gate_trusts(None, None) is False
    edge["gate_inf_finite_reject"] = V2.gate_trusts(None, 7) is False
    edge["gate_finite_inf_trust"] = V2.gate_trusts(7, None) is True
    edge["gate_tie_trust"] = V2.gate_trusts(7, 7) is True
    edge["gate_larger_reject"] = V2.gate_trusts(8, 7) is False
    lab2 = np.array([1.0, 2.0]); sc2 = np.array([0.5, 0.1])
    t2, k2, m2, q2 = V2.conformal_cover_quantile_v2(lab2, sc2, alpha=0.4)
    edge["n2_reports_actual_m"] = (k2 == 3 and m2 == 2 and q2 == 2 and t2 is not None)

    trials = 200000
    rng = np.random.default_rng(20261135)
    m = 26
    up = rng.random((trials, m)); uf = rng.random((trials, m))
    udep_p = rng.random(trials); udep_f = rng.random(trials)
    tp_b = up.max(axis=1); tf_b = uf.max(axis=1)
    sel_p = tp_b <= tf_b
    cov_p = udep_p <= tp_b; cov_f = udep_f <= tf_b
    sel_cov_bonf = np.where(sel_p, cov_p, cov_f).mean()
    exact_bonf = 1 - 2 / 27 + 1 / 53
    se = float(np.sqrt(exact_bonf * (1 - exact_bonf) / trials))
    q_naive = 25
    tp_n = np.sort(up, axis=1)[:, q_naive - 1]; tf_n = np.sort(uf, axis=1)[:, q_naive - 1]
    sel_p_n = tp_n <= tf_n
    sel_cov_naive = np.where(sel_p_n, udep_p <= tp_n, udep_f <= tf_n).mean()
    edge["bonferroni_mc_selected_coverage"] = float(sel_cov_bonf)
    edge["bonferroni_exact"] = float(exact_bonf)
    edge["bonferroni_mc_within_4se"] = bool(abs(sel_cov_bonf - exact_bonf) < 4 * se)
    edge["bonferroni_selected_ge_090"] = bool(sel_cov_bonf >= 0.9)
    edge["naive_alpha01_selected_coverage"] = float(sel_cov_naive)
    edge["naive_alpha01_selected_lt_090"] = bool(sel_cov_naive < 0.9)
    edge["per_arm_coverage_bonf"] = float(cov_p.mean())
    edge["per_arm_exact_26_27"] = 26 / 27

    edge_pass = all(v for k, v in edge.items() if isinstance(v, bool))
    all_pass = all_pass and edge_pass
    out = {"verification": "round3_artifact_ranks_integer_quantile_edge_mc",
           "all_pass": bool(all_pass), "script_sha256": sha256(Path(__file__)),
           "independence": "scipy ordinal rankdata + lexsort elite + integer ceil + empirical-CDF t; synthetic cap/gate tests on actual v2 functions; iid Bonferroni MC vs exact 1-2/27+1/53",
           "surface_checks": checks, "edge_and_mc": edge}
    (ROOT / "verification").mkdir(exist_ok=True)
    (ROOT / "verification/round3_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({"round3_all_pass": bool(all_pass), "edge_pass": bool(edge_pass)}))
    if not all_pass:
        raise RuntimeError("round3 verification FAILED")


if __name__ == "__main__":
    sys.exit(main())