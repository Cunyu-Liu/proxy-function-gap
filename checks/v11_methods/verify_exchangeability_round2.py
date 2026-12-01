#!/usr/bin/env python3
"""Round-2 independent verification of the exchangeability audit + MC.

Independent code path: cluster arrays re-extracted from raw frozen sources
(pandas-based, no import of cluster_structure_v1), statistics recomputed with
own formulas, MC re-simulated with an INDEPENDENT RNG stream
(default_rng(20261201+idx+500000)), scipy.stats.rankdata ranks, own weighted
quantile. Coverage compared within 0.025 absolute (independent-stream sampling
noise ~0.007 sd); nominals and audit integers compared exactly.
"""
import hashlib
import json
import math
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_exchangeability_note_v1"
SURFACES = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden",
            "n50_hek293t_r1", "cao_pc3", "gse349290", "gse304851_gck",
            "scenario_gb1", "scenario_gfp", "scenario_aav9", "cao_pc3_upgrade",
            "gba1_esm", "rad51d_esm", "gck_missense_esm", "rbm20_splice_esm", "etis_tie"]
TRIALS = 2000
ALPHA = 0.05
checks, failures = [], []


def check(name, ok, detail=""):
    checks.append(name)
    if not ok:
        failures.append({"check": name, "detail": str(detail)})


def extract(name):
    if name in ("defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden"):
        import run_rgs_multisurface as V1
        seed = {"defined_tcell_r1": 20261250, "defined_tcell_r2": 20261251,
                "defined_hepg2_r1": 20261253, "ogden": 20261256}[name]
        frame = V1.load_ogden() if name == "ogden" else V1.load_mrna(name)
        cl = frame["cluster"].astype(str)
        order = sorted(cl.unique(), key=lambda c: hashlib.sha256(f"{seed}:{c}".encode()).hexdigest())
        n = len(order)
        dev_set = set(order[int(round(n * 0.5)):int(round(n * 0.5)) + int(round(n * 0.25))])
        train_set = set(order[:int(round(n * 0.5))])
        dev = cl[cl.isin(dev_set)].to_numpy()
        test = cl[~cl.isin(dev_set | train_set)].to_numpy()
        base = TEAMS / "paper1_tie_robust_audit_v1/results"
        tf = pd.read_csv(base / f"{name}_test_frame.tsv.gz", sep="\t", float_precision="round_trip")
        check(f"tie4_test_anchor[{name}]", np.array_equal(test, tf["cluster"].astype(str).to_numpy()))
        return dev, test
    if name in ("n50_hek293t_r1", "cao_pc3", "gse349290"):
        import run_rgs_multisurface as V1
        seed = {"n50_hek293t_r1": 20261252, "cao_pc3": 20261254, "gse349290": 20261255}[name]
        if name == "n50_hek293t_r1":
            frame = V1.load_mrna(name)
        elif name == "cao_pc3":
            frame = V1.load_cao()
        else:
            frame = V1.load_gse()
        cl = frame["cluster"].astype(str)
        order = sorted(cl.unique(), key=lambda c: hashlib.sha256(f"{seed}:{c}".encode()).hexdigest())
        n = len(order)
        dev_set = set(order[int(round(n * 0.5)):int(round(n * 0.5)) + int(round(n * 0.25))])
        train_set = set(order[:int(round(n * 0.5))])
        return cl[cl.isin(dev_set)].to_numpy(), cl[~cl.isin(dev_set | train_set)].to_numpy()
    if name in ("gse304851_gck", "scenario_gb1", "scenario_gfp", "scenario_aav9", "cao_pc3_upgrade"):
        z = np.load(TEAMS / f"paper1_rgs_multisurface_v2/results/cache/{name}.npz", allow_pickle=True)
        s = pd.Series(z["split"].astype(str))
        c = pd.Series(z["cluster"].astype(str))
        return c[s == "dev"].to_numpy(), c[s == "test"].to_numpy()
    if name in ("gba1_esm", "rad51d_esm"):
        key = {"gba1_esm": "gba1", "rad51d_esm": "rad51d"}[name]
        z = np.load(TEAMS / f"paper1_{key}_esm_v1/results/test_scores.npz", allow_pickle=True)
        dev = np.asarray([re.match(r"p\.[A-Za-z]+(\d+)", str(i)).group(1) for i in z["dev_ids"]])
        return dev, z["test_pos"].astype(str)
    if name in ("gck_missense_esm", "rbm20_splice_esm"):
        z = np.load(TEAMS / f"paper1_rgs_v3/v3_1/results/frames/{name}.npz", allow_pickle=True)
        dev = np.asarray([re.match(r"p\.[A-Za-z]+(\d+)", str(i)).group(1) for i in z["dev_id"]])
        return dev, z["test_cluster"].astype(str)
    z = np.load(TEAMS / "paper1_etis_quasiprospective_v1/results/scores_all.npz", allow_pickle=True)
    s = pd.Series(z["split"].astype(str))
    c = pd.Series(z["cluster"].astype(str))
    return c[s == "dev"].to_numpy(), c[s == "test"].to_numpy()


def stats(cl):
    vc = pd.Series(cl).value_counts()
    c = vc.to_numpy()
    n = int(c.sum())
    return {"n_clusters": int(len(c)), "n_rows": n, "size_min": int(c.min()),
            "size_median": float(np.median(c)), "size_max": int(c.max()),
            "size_mean": float(c.mean()), "max_row_share": float(c.max() / n),
            "size_cv": float(c.std() / c.mean())}, Counter(int(x) for x in c)


def hist(counter):
    h = Counter()
    for size, mult in counter.items():
        h[size] += size * mult
    return h


def ranks(s):
    return rankdata(-s, method="ordinal").astype(np.int64)


def cert(v, alpha):
    m = len(v)
    q = math.ceil((m + 1) * (1 - alpha))
    if q > m:
        return float("inf"), True
    return float(np.sort(v)[q - 1]), False


def pool(sizes, sb, rng):
    cl = np.repeat(np.arange(len(sizes)), sizes)
    n = int(sizes.sum())
    mu = rng.normal(0, sb, len(sizes))[cl] if sb > 0 else np.zeros(n)
    return mu + rng.normal(size=n), 0.5 * mu + rng.normal(size=n), cl


def row_cov(yd, sd, yt, st, rng):
    m, kt = math.ceil(0.1 * len(yd)), math.ceil(0.1 * len(yt))
    ed = np.argsort(-yd, kind="stable")[:m]
    t, cap = cert(ranks(sd)[ed], ALPHA)
    et = np.argsort(-yt, kind="stable")[:kt]
    j = et[rng.integers(kt)]
    return float(ranks(st)[j] <= t), cap


def w_cov(yd, sd, cld, szd, yt, st, clt, szt, rng):
    m, kt = math.ceil(0.1 * len(yd)), math.ceil(0.1 * len(yt))
    hd, ht = hist(Counter(szd.tolist())), hist(Counter(szt.tolist()))
    nd, nt = sum(hd.values()), sum(ht.values())
    if any(v not in hd for v in ht):
        t, sf = float("inf"), True
    else:
        ed = np.argsort(-yd, kind="stable")[:m]
        v = ranks(sd)[ed]
        w = np.asarray([(ht[int(szd[cld[i]])] / nt) / (hd[int(szd[cld[i]])] / nd) for i in ed])
        winf = max((ht[v_] / nt) / (hd[v_] / nd) for v_ in ht)
        o = np.argsort(v, kind="stable")
        cw = np.cumsum(w[o])
        tgt = 0.95 * (cw[-1] + winf)
        idx = int(np.searchsorted(cw, tgt, side="left"))
        t, sf = (float(v[o][idx]), False) if idx < m else (float("inf"), False)
    et = np.argsort(-yt, kind="stable")[:kt]
    j = et[rng.integers(kt)]
    return float(ranks(st)[j] <= t), sf


def cl_cov(yd, sd, cld, yt, st, clt, rng):
    def means(y, s, cl):
        n = int(cl.max()) + 1
        cnt = np.bincount(cl, minlength=n)
        return np.bincount(cl, weights=y, minlength=n) / cnt, np.bincount(cl, weights=s, minlength=n) / cnt
    myd, msd = means(yd, sd, cld)
    myt, mst = means(yt, st, clt)
    m, kt = math.ceil(0.1 * len(myd)), math.ceil(0.1 * len(myt))
    ed = np.argsort(-myd, kind="stable")[:m]
    t, cap = cert(ranks(msd)[ed], ALPHA)
    et = np.argsort(-myt, kind="stable")[:kt]
    j = et[rng.integers(kt)]
    return float(ranks(mst)[j] <= t), cap


def main():
    cs = json.loads((ROOT / "cluster_structure.json").read_text())["surfaces"]
    mc = json.loads((ROOT / "results/mc_results.json").read_text())
    arrays = {}
    for name in SURFACES:
        dev, test = extract(name)
        arrays[name] = (dev, test)
        ds, dh = stats(dev)
        ts, th = stats(test)
        for k, v in ds.items():
            ref = cs[name]["dev"][k]
            ok = (v == ref) if isinstance(v, int) else abs(v - ref) < 1e-12
            check(f"audit_dev[{name}].{k}", ok, (v, ref))
        for k, v in ts.items():
            ref = cs[name]["test"][k]
            ok = (v == ref) if isinstance(v, int) else abs(v - ref) < 1e-12
            check(f"audit_test[{name}].{k}", ok, (v, ref))
        hd, ht = hist(dh), hist(th)
        nd, nt = sum(hd.values()), sum(ht.values())
        tv = 0.5 * sum(abs(hd.get(k, 0) / nd - ht.get(k, 0) / nt) for k in set(hd) | set(ht))
        check(f"tv[{name}]", abs(tv - cs[name]["tv_row_size_distribution"]) < 1e-12, (tv, cs[name]["tv_row_size_distribution"]))
        absent = sorted(k for k in ht if k not in hd)
        check(f"support[{name}]", absent == sorted(cs[name]["test_sizes_absent_in_dev"]), (absent, cs[name]["test_sizes_absent_in_dev"]))
    for idx, name in enumerate(SURFACES):
        dev, test = arrays[name]
        szd = np.asarray(sorted(Counter(dev).values()))
        szt = np.asarray(sorted(Counter(test).values()))
        rng = np.random.default_rng(20261201 + idx + 500000)
        acc = {k: 0.0 for k in mc[name]}
        for _ in range(TRIALS):
            yd, sd, cld = pool(szd, 0.0, rng)
            yt, st, clt = pool(szt, 0.0, rng)
            c, _ = row_cov(yd, sd, yt, st, rng)
            acc["R1_row_iid"] += c
        for _ in range(TRIALS):
            yd, sd, cld = pool(szd, 1.0, rng)
            yt, st, clt = pool(szd, 1.0, rng)
            c, _ = row_cov(yd, sd, yt, st, rng)
            acc["R2_row_equal"] += c
            c, _ = cl_cov(yd, sd, cld, yt, st, clt, rng)
            acc["R2_cluster_equal"] += c
        for _ in range(TRIALS):
            yd, sd, cld = pool(szd, 1.0, rng)
            yt, st, clt = pool(szt, 1.0, rng)
            c, _ = row_cov(yd, sd, yt, st, rng)
            acc["R3_row_observed"] += c
            c, _ = w_cov(yd, sd, cld, szd, yt, st, clt, szt, rng)
            acc["R3_weighted"] += c
            c, _ = cl_cov(yd, sd, cld, yt, st, clt, rng)
            acc["R3_cluster_observed"] += c
        for k in acc:
            cov = acc[k] / TRIALS
            ref = mc[name][k]["coverage"]
            check(f"mc[{name}].{k}", abs(cov - ref) <= 0.025, (cov, ref))
            if "cluster" in k:
                m_eff = math.ceil(0.1 * len(set(dev.tolist())))
            else:
                m_eff = math.ceil(0.1 * len(dev))
            nom = math.ceil((m_eff + 1) * 0.95) / (m_eff + 1)
            check(f"nominal[{name}].{k}", abs(mc[name][k]["nominal"] - nom) < 1e-12, (mc[name][k]["nominal"], nom))
        print(name, "independent MC done", flush=True)
    out = {"round": 2, "n_checks": len(checks), "n_fail": len(failures), "failures": failures,
           "independent_stream": "default_rng(20261201+idx+500000)", "mc_tolerance": 0.025}
    (ROOT / "results/round2_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: out[k] for k in ("n_checks", "n_fail")}))
    if failures:
        print(json.dumps(failures[:10], indent=1))


if __name__ == "__main__":
    main()