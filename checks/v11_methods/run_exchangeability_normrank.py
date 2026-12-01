#!/usr/bin/env python3
"""Fractional-rank remedy diagnostic (pre-registered addendum to the exchangeability note).

Protocol: checks/v11_methods/exchangeability_normrank_addendum_protocol.json (frozen before compute).
Does NOT modify parent results or any frozen CTC artifact.
"""
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_exchangeability_note_v1"
PROTOCOL_PATH = HERE / "exchangeability_normrank_addendum_protocol.json"

from run_exchangeability_audit import (SURFACES, ALPHA_ARM, TRIALS, gen_pool, score_ranks,
                                       conformal_t, sizes_to_array, sha256, dump_json)

SEED_BASE = 20261202


def frac_coverage(yd, sd, yt, st, rng):
    nd, nt = len(yd), len(yt)
    m = math.ceil(0.1 * nd)
    kt = math.ceil(0.1 * nt)
    elite_d = np.argsort(-yd, kind="stable")[:m]
    v = score_ranks(sd)[elite_d] / nd
    t, q, cap = conformal_t(v, ALPHA_ARM)
    elite_t = np.argsort(-yt, kind="stable")[:kt]
    j = elite_t[rng.integers(kt)]
    covered = bool(score_ranks(st)[j] / nt <= t)
    return covered, cap, q / (m + 1)


def main():
    recorded = ROOT / "protocol/normrank_addendum_sha256.txt"
    assert recorded.exists() and recorded.read_text().strip() == sha256(PROTOCOL_PATH)
    out_path = ROOT / "results/normrank_addendum.json"
    assert not out_path.exists(), "one-shot guard"
    cs = json.loads((ROOT / "cluster_structure.json").read_text())["surfaces"]
    parent = json.loads((ROOT / "results/mc_results.json").read_text())
    results = {}
    for idx, s in enumerate(SURFACES):
        sd = sizes_to_array(cs[s]["dev_sizes"])
        st = sizes_to_array(cs[s]["test_sizes"])
        s1, s2, s3 = np.random.SeedSequence(SEED_BASE + idx).spawn(3)
        rng1, rng2, rng3 = (np.random.default_rng(x) for x in (s1, s2, s3))
        acc = {k: [0, 0, 0.0] for k in ("N1_frac_iid", "N2_frac_cluster_observed", "N3_frac_cluster_equal")}
        for _ in range(TRIALS):
            yd, sd_, cld = gen_pool(sd, 0.0, rng1)
            yt, st_, clt = gen_pool(st, 0.0, rng1)
            cov, cap, nom = frac_coverage(yd, sd_, yt, st_, rng1)
            a = acc["N1_frac_iid"]; a[0] += cov; a[1] += cap; a[2] += nom
        for _ in range(TRIALS):
            yd, sd_, cld = gen_pool(sd, 1.0, rng2)
            yt, st_, clt = gen_pool(st, 1.0, rng2)
            cov, cap, nom = frac_coverage(yd, sd_, yt, st_, rng2)
            a = acc["N2_frac_cluster_observed"]; a[0] += cov; a[1] += cap; a[2] += nom
        for _ in range(TRIALS):
            yd, sd_, cld = gen_pool(sd, 1.0, rng3)
            yt, st_, clt = gen_pool(sd, 1.0, rng3)
            cov, cap, nom = frac_coverage(yd, sd_, yt, st_, rng3)
            a = acc["N3_frac_cluster_equal"]; a[0] += cov; a[1] += cap; a[2] += nom
        results[s] = {k: {"coverage": a[0] / TRIALS, "cap_frequency": a[1] / TRIALS,
                          "nominal": a[2] / TRIALS} for k, a in acc.items()}
        print(s, {k: round(v["coverage"], 4) for k, v in results[s].items()}, flush=True)
    mc_err = math.sqrt(0.95 * 0.05 / TRIALS)
    np1 = all(abs(results[s]["N1_frac_iid"]["coverage"] - results[s]["N1_frac_iid"]["nominal"]) <= 3 * mc_err
              for s in SURFACES)
    scale3 = ["scenario_gb1", "scenario_gfp", "scenario_aav9"]
    np2 = all(abs(results[s]["N2_frac_cluster_observed"]["coverage"] - results[s]["N2_frac_cluster_observed"]["nominal"])
              < abs(parent[s]["R3_row_observed"]["coverage"] - parent[s]["R3_row_observed"]["nominal"])
              for s in scale3)
    mean_n2 = float(np.mean([abs(results[s]["N2_frac_cluster_observed"]["coverage"]
                                 - results[s]["N2_frac_cluster_observed"]["nominal"]) for s in SURFACES]))
    mean_r3 = float(np.mean([abs(parent[s]["R3_row_observed"]["coverage"]
                                 - parent[s]["R3_row_observed"]["nominal"]) for s in SURFACES]))
    payload = {
        "protocol_sha256": sha256(PROTOCOL_PATH),
        "parent_protocol_sha256": json.loads(PROTOCOL_PATH.read_text())["parent_protocol_sha256"],
        "trials": TRIALS,
        "regimes": results,
        "predictions": {
            "NP1_frac_iid_near_nominal_all": {"confirmed": bool(np1)},
            "NP2_scale3_residual_smaller": {"confirmed": bool(np2)},
            "NP3_mean_abs_dev_le_parent": {"confirmed": bool(mean_n2 <= mean_r3),
                                           "mean_abs_dev_N2": mean_n2, "mean_abs_dev_parent_R3": mean_r3},
        },
        "frozen_scale_evidence": {"scenario_gb1_t_over_n_test": 0.23487215909090908,
                                  "scenario_gfp_t_over_n_test": 0.072125,
                                  "scenario_aav9_t_over_n_test": 0.04210131214713564},
    }
    dump_json(payload, out_path)
    print(json.dumps(payload["predictions"], indent=1))


if __name__ == "__main__":
    main()