#!/usr/bin/env python3
"""Read-only cluster-structure extraction for the 17 frozen surfaces.

Shared by run_learned_gate.py (dev cluster count feature) and
run_exchangeability_audit.py (size-distribution audit + MC profiles).
No frozen artifact is modified; no label or score is read here (ids/clusters only).
Procedures are frozen in learned_gate_frozen_protocol.json (cluster_structure_procedure)
and exchangeability_note_frozen_protocol.json (audit.source).
"""
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")

TIE4 = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden"]
TIE4_SEED = {"defined_tcell_r1": 20261250, "defined_tcell_r2": 20261251,
             "defined_hepg2_r1": 20261253, "ogden": 20261256}
V1_REBUILD = {"n50_hek293t_r1": 20261252, "cao_pc3": 20261254, "gse349290": 20261255}
V2 = ["gse304851_gck", "scenario_gb1", "scenario_gfp", "scenario_aav9", "cao_pc3_upgrade"]
ESM = {"gba1_esm": ("gba1", 80, 81), "rad51d_esm": ("rad51d", 49, 49)}
FRAMES = {"gck_missense_esm": 66, "rbm20_splice_esm": 16}
SURFACES = (TIE4 + list(V1_REBUILD) + V2 + list(ESM) + list(FRAMES) + ["etis_tie"])
POS_RE = re.compile(r"^p\.[A-Za-z]+(\d+)[A-Za-z]+$")


def _pos_from_id(ids):
    out = []
    for i in ids:
        m = POS_RE.match(str(i))
        assert m is not None, f"unparseable variant id: {i}"
        out.append(str(int(m.group(1))))
    return np.asarray(out)


def _split_v1(frame, seed_split):
    clusters_sorted = sorted(frame["cluster"].unique(),
                             key=lambda c: hashlib.sha256(f"{seed_split}:{c}".encode()).hexdigest())
    n_cl = len(clusters_sorted)
    n_train = int(round(n_cl * 0.5))
    n_dev = int(round(n_cl * 0.25))
    train_clusters = set(clusters_sorted[:n_train])
    dev_clusters = set(clusters_sorted[n_train:n_train + n_dev])
    cl = frame["cluster"].astype(str).to_numpy()
    train_mask = np.asarray([c in train_clusters for c in cl])
    dev_mask = np.asarray([c in dev_clusters for c in cl])
    test_mask = ~(train_mask | dev_mask)
    return cl[dev_mask], cl[test_mask]


def extract(name):
    if name in TIE4:
        import run_rgs_multisurface as V1
        base = TEAMS / "paper1_tie_robust_audit_v1/results"
        dev = pd.read_csv(base / f"{name}_dev_frame.tsv.gz", sep="\t", float_precision="round_trip")
        test = pd.read_csv(base / f"{name}_test_frame.tsv.gz", sep="\t", float_precision="round_trip")
        frame = V1.load_ogden() if name == "ogden" else V1.load_mrna(name)
        dev_cl, test_cl = _split_v1(frame, TIE4_SEED[name])
        # bitwise anchors vs frozen tie-audit frames (dev ids, test ids+clusters)
        cl_all = frame["cluster"].astype(str).to_numpy()
        id_all = frame["id"].astype(str).to_numpy()
        clusters_sorted = sorted(frame["cluster"].unique(),
                                 key=lambda c: hashlib.sha256(f"{TIE4_SEED[name]}:{c}".encode()).hexdigest())
        n_cl = len(clusters_sorted)
        n_train = int(round(n_cl * 0.5))
        n_dev = int(round(n_cl * 0.25))
        train_set = set(clusters_sorted[:n_train])
        dev_set = set(clusters_sorted[n_train:n_train + n_dev])
        dev_mask = np.asarray([c in dev_set for c in cl_all])
        test_mask = np.asarray([c not in train_set and c not in dev_set for c in cl_all])
        assert np.array_equal(id_all[dev_mask], dev["id"].astype(str).to_numpy()), (name, "dev id anchor")
        assert np.array_equal(id_all[test_mask], test["id"].astype(str).to_numpy()), (name, "test id anchor")
        assert np.array_equal(cl_all[test_mask], test["cluster"].astype(str).to_numpy()), (name, "test cluster anchor")
        return dev_cl, test_cl
    if name in V1_REBUILD:
        import run_rgs_multisurface as V1
        if name == "n50_hek293t_r1":
            frame = V1.load_mrna(name)
        elif name == "cao_pc3":
            frame = V1.load_cao()
        else:
            frame = V1.load_gse()
        return _split_v1(frame, V1_REBUILD[name])
    if name in V2:
        z = np.load(TEAMS / f"paper1_rgs_multisurface_v2/results/cache/{name}.npz", allow_pickle=True)
        split = z["split"].astype(str)
        cl = z["cluster"].astype(str)
        return cl[split == "dev"], cl[split == "test"]
    if name in ESM:
        key, n_dev_pos, n_test_pos = ESM[name]
        z = np.load(TEAMS / f"paper1_{key}_esm_v1/results/test_scores.npz", allow_pickle=True)
        dev_cl = _pos_from_id(z["dev_ids"])
        test_cl = z["test_pos"].astype(str)
        assert len(np.unique(dev_cl)) == n_dev_pos, (name, "dev positions", len(np.unique(dev_cl)))
        assert len(np.unique(test_cl)) == n_test_pos, (name, "test positions", len(np.unique(test_cl)))
        return dev_cl, test_cl
    if name in FRAMES:
        z = np.load(TEAMS / f"paper1_rgs_v3/v3_1/results/frames/{name}.npz", allow_pickle=True)
        dev_cl = _pos_from_id(z["dev_id"])
        test_cl = z["test_cluster"].astype(str)
        assert len(np.unique(test_cl)) == FRAMES[name], (name, "test clusters")
        return dev_cl, test_cl
    if name == "etis_tie":
        z = np.load(TEAMS / "paper1_etis_quasiprospective_v1/results/scores_all.npz", allow_pickle=True)
        split = z["split"].astype(str)
        cl = z["cluster"].astype(str)
        dev_cl, test_cl = cl[split == "dev"], cl[split == "test"]
        assert len(np.unique(dev_cl)) == 754 and len(np.unique(test_cl)) == 756
        return dev_cl, test_cl
    raise KeyError(name)


def size_profile(cl):
    u, c = np.unique(cl, return_counts=True)
    c = c.astype(np.int64)
    n = int(c.sum())
    return {"n_clusters": int(len(u)), "n_rows": n,
            "size_min": int(c.min()), "size_median": float(np.median(c)),
            "size_max": int(c.max()), "size_mean": float(c.mean()),
            "max_row_share": float(c.max() / n),
            "size_cv": float(c.std() / c.mean()),
            "sizes": {str(k): int(v) for k, v in zip(u, c)}}


def _skey(s):
    s = str(s)
    return (0, int(s), "") if s.lstrip("-").isdigit() else (1, 0, s)


def tv_and_support(dev_sizes, test_sizes):
    from collections import Counter
    dh, th = Counter(), Counter()
    for v in dev_sizes.values():
        dh[int(v)] += int(v)
    for v in test_sizes.values():
        th[int(v)] += int(v)
    nd, nt = sum(dh.values()), sum(th.values())
    keys = sorted(set(dh) | set(th))
    tv = 0.5 * sum(abs(dh.get(k, 0) / nd - th.get(k, 0) / nt) for k in keys)
    absent = [k for k in th if k not in dh]
    return float(tv), absent


def build_all(outdir):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rows = {}
    for name in SURFACES:
        dev_cl, test_cl = extract(name)
        dev_cl = np.asarray(dev_cl, dtype=str)
        test_cl = np.asarray(test_cl, dtype=str)
        np.savez(outdir / f"{name}_clusters.npz", dev_cluster=dev_cl, test_cluster=test_cl)
        dp, tp = size_profile(dev_cl), size_profile(test_cl)
        tv, absent = tv_and_support(dp["sizes"], tp["sizes"])
        rows[name] = {"dev": {k: v for k, v in dp.items() if k != "sizes"},
                      "test": {k: v for k, v in tp.items() if k != "sizes"},
                      "dev_sizes": dp["sizes"], "test_sizes": tp["sizes"],
                      "tv_row_size_distribution": tv,
                      "test_sizes_absent_in_dev": absent,
                      "dev_clusters_lt_10": bool(dp["n_clusters"] < 10)}
    payload = {"source": "cluster_structure_v1.py (read-only frozen artifacts)",
               "surfaces": rows}
    (outdir / "cluster_structure.json").write_text(json.dumps(payload, indent=1) + "\n")
    return payload


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else str(TEAMS / "paper1_learned_gate_v1")
    p = build_all(out)
    for name, r in p["surfaces"].items():
        print(name, "dev", r["dev"]["n_clusters"], "clusters /", r["dev"]["n_rows"], "rows;",
              "test", r["test"]["n_clusters"], "/", r["test"]["n_rows"],
              "; TV=%.4f" % r["tv_row_size_distribution"],
              "; support_absent=%d" % len(r["test_sizes_absent_in_dev"]))