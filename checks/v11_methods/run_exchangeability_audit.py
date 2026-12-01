#!/usr/bin/env python3
"""Exchangeability audit + cluster-level null-model MC for the CTC certificate.

Protocol: checks/v11_methods/exchangeability_note_frozen_protocol.json (frozen before compute).
Read-only: cluster SIZE profiles from frozen artifacts only; no frozen label/score is used.
Original CTC appendix sections 1-13 are NOT modified (hash guard).
Commands:
  audit   cluster-size audit table (requires cluster_structure.json in ROOT)
  mc      six-regime null-model MC (requires audit)
  all     audit -> mc
"""
import argparse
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
PROTOCOL_PATH = HERE / "exchangeability_note_frozen_protocol.json"
APPENDIX = Path("/home/proxy-function-gap/deliverables/paper/CTC_THEOREM_APPENDIX_20261130.md")

SURFACES = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden",
            "n50_hek293t_r1", "cao_pc3", "gse349290", "gse304851_gck",
            "scenario_gb1", "scenario_gfp", "scenario_aav9", "cao_pc3_upgrade",
            "gba1_esm", "rad51d_esm", "gck_missense_esm", "rbm20_splice_esm", "etis_tie"]
ALPHA_ARM = 0.05
RHO = 0.5
TRIALS = 2000
SEED_BASE = 20261201


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def assert_protocol():
    recorded = ROOT / "protocol/protocol_sha256.txt"
    assert recorded.exists(), "protocol must be frozen before compute"
    assert recorded.read_text().strip() == sha256(PROTOCOL_PATH), "protocol changed after freeze"


def sizes_to_array(sizes_dict):
    items = sorted(sizes_dict.items(), key=lambda kv: (int(kv[1]), str(kv[0])))
    return np.asarray([v for _, v in items], dtype=np.int64)


def gen_pool(sizes, sigma_b, rng):
    cl = np.repeat(np.arange(len(sizes)), sizes)
    n = int(sizes.sum())
    mu = rng.normal(0.0, sigma_b, size=len(sizes))[cl] if sigma_b > 0 else np.zeros(n)
    y = mu + rng.normal(size=n)
    s = RHO * mu + rng.normal(size=n)
    return y, s, cl


def score_ranks(s):
    order = np.argsort(-s, kind="stable")
    r = np.empty(len(s), dtype=np.int64)
    r[order] = np.arange(1, len(s) + 1)
    return r


def conformal_t(v, alpha):
    m = len(v)
    q = math.ceil((m + 1) * (1 - alpha))
    if q > m:
        return float("inf"), q, True
    return float(np.sort(v)[q - 1]), q, False


def row_coverage(yd, sd, yt, st, rng):
    nd, nt = len(yd), len(yt)
    m = math.ceil(0.1 * nd)
    kt = math.ceil(0.1 * nt)
    elite_d = np.argsort(-yd, kind="stable")[:m]
    v = score_ranks(sd)[elite_d]
    t, q, cap = conformal_t(v, ALPHA_ARM)
    elite_t = np.argsort(-yt, kind="stable")[:kt]
    j = elite_t[rng.integers(kt)]
    covered = bool(score_ranks(st)[j] <= t)
    return covered, cap, q / (m + 1)


def weighted_coverage(yd, sd, cld, sizes_d, yt, st, clt, sizes_t, rng):
    nd, nt = len(yd), len(yt)
    m = math.ceil(0.1 * nd)
    kt = math.ceil(0.1 * nt)
    # support: every test cluster size must exist in dev; weights indexed by size VALUE
    dv = sorted(set(sizes_d.tolist()))
    tv = sorted(set(sizes_t.tolist()))
    dshare = {v: float(sizes_d[np.asarray(sizes_d) == v].sum() / nd) for v in dv}
    tshare = {v: float(sizes_t[np.asarray(sizes_t) == v].sum() / nt) for v in tv}
    support_ok = all(v in dshare for v in tv)
    elite_d = np.argsort(-yd, kind="stable")[:m]
    v = score_ranks(sd)[elite_d]
    elite_sizes = sizes_d[cld[elite_d]]
    w = np.asarray([tshare.get(int(s), 0.0) / dshare[int(s)] for s in elite_sizes])
    if not support_ok:
        t, cap = float("inf"), True
    else:
        w_inf = max(tshare[v_] / dshare[v_] for v_ in tv)
        order = np.argsort(v, kind="stable")
        cw = np.cumsum(w[order])
        target = (1 - ALPHA_ARM) * (cw[-1] + w_inf)
        idx = np.searchsorted(cw, target, side="left")
        if idx >= m:
            t, cap = float("inf"), True
        else:
            t, cap = float(v[order][idx]), False
    elite_t = np.argsort(-yt, kind="stable")[:kt]
    j = elite_t[rng.integers(kt)]
    covered = bool(score_ranks(st)[j] <= t)
    return covered, cap, (not support_ok)


def cluster_means(y, s, cl, ncl):
    my = np.bincount(cl, weights=y, minlength=ncl) / np.bincount(cl, minlength=ncl)
    ms = np.bincount(cl, weights=s, minlength=ncl) / np.bincount(cl, minlength=ncl)
    return my, ms


def cluster_coverage(yd, sd, cld, yt, st, clt, rng):
    ncd, nct = int(cld.max()) + 1, int(clt.max()) + 1
    myd, msd = cluster_means(yd, sd, cld, ncd)
    myt, mst = cluster_means(yt, st, clt, nct)
    m = math.ceil(0.1 * ncd)
    kt = math.ceil(0.1 * nct)
    elite_d = np.argsort(-myd, kind="stable")[:m]
    v = score_ranks(msd)[elite_d]
    t, q, cap = conformal_t(v, ALPHA_ARM)
    elite_t = np.argsort(-myt, kind="stable")[:kt]
    j = elite_t[rng.integers(kt)]
    covered = bool(score_ranks(mst)[j] <= t)
    return covered, cap, q / (m + 1)


def audit_stage():
    assert_protocol()
    ROOT.mkdir(parents=True, exist_ok=True)
    cs_path = ROOT / "cluster_structure.json"
    assert cs_path.exists(), "run cluster_structure_v1.py into ROOT first"
    man = {str(cs_path): sha256(cs_path)}
    if APPENDIX.exists():
        man[str(APPENDIX)] = sha256(APPENDIX)
    dump_json(man, ROOT / "input_manifest.json")
    cs = json.loads(cs_path.read_text())["surfaces"]
    rows = {}
    for s in SURFACES:
        r = cs[s]
        rows[s] = {k: r[k] for k in ("dev", "test", "tv_row_size_distribution",
                                     "test_sizes_absent_in_dev", "dev_clusters_lt_10")}
    payload = {"source": "cluster_structure.json (read-only frozen artifacts)",
               "frozen_context": {
                   "etis_t_over_n_test": 0.9683908045977011,
                   "gb1_dev_position_clusters": 5,
                   "rbm20_splice_test_clusters": 16},
               "surfaces": rows}
    dump_json(payload, ROOT / "results/audit.json")
    print("audit OK:", len(rows), "surfaces")


def mc_surface(sizes_d, sizes_t, idx):
    ss = np.random.SeedSequence(SEED_BASE + idx)
    s1, s2, s3 = ss.spawn(3)
    rng1, rng2, rng3 = (np.random.default_rng(s) for s in (s1, s2, s3))
    acc = {k: {"covered": 0, "cap": 0, "support_fail": 0, "nominal_sum": 0.0}
           for k in ("R1_row_iid", "R2_row_equal", "R2_cluster_equal",
                     "R3_row_observed", "R3_weighted", "R3_cluster_observed")}
    for _ in range(TRIALS):
        yd, sd, cld = gen_pool(sizes_d, 0.0, rng1)
        yt, st, clt = gen_pool(sizes_t, 0.0, rng1)
        cov, cap, nom = row_coverage(yd, sd, yt, st, rng1)
        a = acc["R1_row_iid"]; a["covered"] += cov; a["cap"] += cap; a["nominal_sum"] += nom
    for _ in range(TRIALS):
        yd, sd, cld = gen_pool(sizes_d, 1.0, rng2)
        yt, st, clt = gen_pool(sizes_d, 1.0, rng2)  # matched composition
        cov, cap, nom = row_coverage(yd, sd, yt, st, rng2)
        a = acc["R2_row_equal"]; a["covered"] += cov; a["cap"] += cap; a["nominal_sum"] += nom
        cov, cap, nom = cluster_coverage(yd, sd, cld, yt, st, clt, rng2)
        a = acc["R2_cluster_equal"]; a["covered"] += cov; a["cap"] += cap; a["nominal_sum"] += nom
    for _ in range(TRIALS):
        yd, sd, cld = gen_pool(sizes_d, 1.0, rng3)
        yt, st, clt = gen_pool(sizes_t, 1.0, rng3)
        cov, cap, nom = row_coverage(yd, sd, yt, st, rng3)
        a = acc["R3_row_observed"]; a["covered"] += cov; a["cap"] += cap; a["nominal_sum"] += nom
        cov, cap, sf = weighted_coverage(yd, sd, cld, sizes_d, yt, st, clt, sizes_t, rng3)
        a = acc["R3_weighted"]; a["covered"] += cov; a["cap"] += cap; a["support_fail"] += sf
        a["nominal_sum"] += nom
        cov, cap, nom = cluster_coverage(yd, sd, cld, yt, st, clt, rng3)
        a = acc["R3_cluster_observed"]; a["covered"] += cov; a["cap"] += cap; a["nominal_sum"] += nom
    out = {}
    for k, a in acc.items():
        out[k] = {"coverage": a["covered"] / TRIALS, "cap_frequency": a["cap"] / TRIALS,
                  "support_fail_frequency": a["support_fail"] / TRIALS,
                  "nominal": a["nominal_sum"] / TRIALS}
    return out


def mc_stage():
    assert_protocol()
    summary_path = ROOT / "results/summary.json"
    assert not summary_path.exists(), "one-shot guard: summary.json exists"
    cs = json.loads((ROOT / "cluster_structure.json").read_text())["surfaces"]
    results = {}
    for idx, s in enumerate(SURFACES):
        sd = sizes_to_array(cs[s]["dev_sizes"])
        st = sizes_to_array(cs[s]["test_sizes"])
        results[s] = mc_surface(sd, st, idx)
        print(s, {k: round(v["coverage"], 4) for k, v in results[s].items()}, flush=True)
    mc_err = math.sqrt(0.95 * 0.05 / TRIALS)
    devs = {s: results[s]["R3_row_observed"]["coverage"] - results[s]["R3_row_observed"]["nominal"]
            for s in SURFACES}
    wdevs = {s: results[s]["R3_weighted"]["coverage"] - results[s]["R3_weighted"]["nominal"]
             for s in SURFACES}
    cdevs = {s: results[s]["R3_cluster_observed"]["coverage"] - results[s]["R3_cluster_observed"]["nominal"]
             for s in SURFACES}
    tvs = [cs[s]["tv_row_size_distribution"] for s in SURFACES]
    from scipy.stats import spearmanr
    rho_tv, p_tv = spearmanr([abs(cdevs[s]) for s in SURFACES], tvs)
    q1 = all(abs(results[s][k]["coverage"] - results[s][k]["nominal"]) <= 3 * mc_err
             for s in SURFACES for k in ("R1_row_iid", "R2_row_equal"))
    q2 = any(devs[s] < -3 * mc_err for s in SURFACES)
    q3 = float(np.mean([abs(wdevs[s]) for s in SURFACES])) <= float(np.mean([abs(devs[s]) for s in SURFACES]))
    q4a = all(results[s]["R2_cluster_equal"]["coverage"] >= results[s]["R2_cluster_equal"]["nominal"] - 3 * mc_err
              for s in SURFACES)
    summary = {
        "analysis_id": "paper1_exchangeability_note_v1",
        "protocol_sha256": sha256(PROTOCOL_PATH),
        "trials_per_regime": TRIALS, "mc_error_scale": mc_err,
        "predictions": {
            "Q1_iid_and_equal_near_nominal": {"confirmed": bool(q1)},
            "Q2_some_undercoverage_observed_sizes": {"confirmed": bool(q2),
                                                     "min_deviation": float(min(devs.values()))},
            "Q3_weighted_reduces_mean_abs_dev": {"confirmed": bool(q3),
                                                 "mean_abs_dev_row": float(np.mean([abs(devs[s]) for s in SURFACES])),
                                                 "mean_abs_dev_weighted": float(np.mean([abs(wdevs[s]) for s in SURFACES]))},
            "Q4_cluster_equal_valid": {"confirmed": bool(q4a)},
            "Q4b_cluster_dev_vs_tv_spearman": {"rho": float(rho_tv), "p": float(p_tv)},
        },
        "per_surface_deviation": {"R3_row": devs, "R3_weighted": wdevs, "R3_cluster": cdevs},
        "no_new_test_evaluation": "MC uses cluster size profiles only; no frozen label/score read",
    }
    dump_json(results, ROOT / "results/mc_results.json")
    dump_json(summary, ROOT / "results/summary.json")
    man = json.loads((ROOT / "input_manifest.json").read_text())
    for p, h in man.items():
        assert sha256(p) == h, f"input drift: {p}"
    dump_json(man, ROOT / "input_manifest_after.json")
    print(json.dumps(summary["predictions"], indent=1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["audit", "mc", "all"])
    args = ap.parse_args()
    if args.stage in ("audit", "all"):
        audit_stage()
    if args.stage in ("mc", "all"):
        mc_stage()