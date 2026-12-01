#!/usr/bin/env python3
"""Round-3 verification of CTC-Gate v2.1: third implementation + independent MC.

Third rank implementation: pandas sort_values tie keys (+ scipy.stats.rankdata
ordinal cross-check for stable families), binary-search empirical-CDF quantile,
Fraction prefix ceil, exact integer cross-multiplication coverage. Independent-
stream i.i.d. null MC (SeedSequence(20261203+idx), B=2000) evaluates MC1-MC4
against the frozen N1 addendum. Deterministic rebuild: CTC_V21_REBUILD=1 rerun
must be byte-identical to results/summary.json. Cross-artifact: round-1/round-2
agreement, frozen anchors, protocol/input hash guards.
"""
import hashlib
import json
import math
import os
import subprocess
import sys
from bisect import bisect_right
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
REPO = Path("/home/proxy-function-gap")
ROOT = TEAMS / "paper1_ctc_gate_v2_1"
PROTOCOL_PATH = REPO / "checks/v11_methods/ctc_gate_v2_1_frozen_protocol.json"
PROTOCOL_SHA256 = "80e9900afc06289896add6e794601abf9fdc1d8eaa12c2579cfbab6fe9204abf"
MC_B = 2000
MC_SEED_BASE = 20261203
MC_ERR = math.sqrt(0.95 * 0.05 / MC_B)

CHECKS = []


def check(name, cond):
    CHECKS.append((name, bool(cond)))
    return bool(cond)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def k_rule(n):
    k = max(3, (n + 9) // 10)
    assert k == max(3, math.ceil(0.1 * n))
    return k


def q_int(m):
    return ((m + 1) * 19 + 19) // 20


def frame_order(df, valcol, conv):
    if conv == "stable_argsort":
        return df.sort_values(valcol, ascending=False, kind="mergesort")["row"].to_numpy()
    return df.sort_values([valcol, "id", "row"], ascending=[False, True, True], kind="mergesort")["row"].to_numpy()


def frame_ranks(df, valcol, conv):
    n = len(df)
    order = frame_order(df, valcol, conv)
    ranks = np.empty(n, dtype=np.int64)
    ranks[order] = np.arange(1, n + 1)
    if conv == "stable_argsort":
        rd = rankdata(-df[valcol].to_numpy(), method="ordinal").astype(np.int64)
        assert np.array_equal(rd, ranks), "rankdata ordinal cross-check failed"
    return ranks


def cdf_quantile(er_sorted, q, n):
    """Smallest rank r with #{elite ranks <= r} >= q, by integer binary search."""
    lo, hi = 1, n
    while lo < hi:
        mid = (lo + hi) // 2
        if bisect_right(er_sorted, mid) >= q:
            hi = mid
        else:
            lo = mid + 1
    return lo


def gate(tp, tf):
    if tp is None:
        return False
    if tf is None:
        return True
    return bool(tp <= tf)


def load_frames(spec):
    fam = spec["family"]
    src = TEAMS / spec["score_source"]
    if fam == "v1_legacy":
        z = np.load(src, allow_pickle=True)
        dev = pd.DataFrame({"row": np.arange(len(z["dev_labels"])), "label": z["dev_labels"].astype(float),
                            "id": [str(i) for i in range(len(z["dev_labels"]))],
                            "primary": z["dev_proxy"].astype(float), "fallback": z["dev_ridge"].astype(float)})
        test = pd.DataFrame({"row": np.arange(len(z["test_labels"])), "label": z["test_labels"].astype(float),
                             "id": [str(x) for x in z["test_ids"]],
                             "primary": z["test_proxy"].astype(float), "fallback": z["test_ridge"].astype(float)})
        return dev, test
    if fam == "v2_multisurface":
        z = np.load(src, allow_pickle=True)
        df = pd.DataFrame({"split": np.asarray(z["split"]).astype(str), "label": z["label"].astype(float),
                           "id": np.asarray(z["id"]).astype(str), "primary": z["proxy"].astype(float),
                           "fallback": z["ridge"].astype(float)})
        out = []
        for half in ("dev", "test"):
            d = df[df["split"] == half].reset_index(drop=True)
            d["row"] = np.arange(len(d))
            out.append(d)
        return out[0], out[1]
    if fam == "esm_tie_robust":
        z = np.load(src, allow_pickle=False)
        out = []
        for lk, ik, pk, fk in [("dev_labels", "dev_ids", "s_esm_dev", "s_onehot_dev"),
                               ("test_labels", "test_ids", "s_esm", "s_onehot")]:
            d = pd.DataFrame({"label": z[lk].astype(float), "id": np.asarray(z[ik]).astype(str),
                              "primary": np.round(z[pk].astype(float), 9),
                              "fallback": np.round(z[fk].astype(float), 9)})
            d["row"] = np.arange(len(d))
            out.append(d)
        return out[0], out[1]
    if fam == "gck_missense_stabilized":
        base = TEAMS / "paper1_gse304851_missense_v1/results"
        out = []
        for half in ("dev", "test"):
            fr = pd.read_csv(base / f"{half}_frame_{spec['caliber']}.tsv.gz", sep="\t", float_precision="round_trip")
            d = pd.DataFrame({"label": fr["label"].to_numpy(dtype=float), "id": fr["id"].astype(str).to_numpy(),
                              "primary": fr["s_esm_r9"].to_numpy(dtype=float),
                              "fallback": fr["s_onehot_r9"].to_numpy(dtype=float)})
            d["row"] = np.arange(len(d))
            out.append(d)
        return out[0], out[1]
    if fam == "etis_tie":
        z = np.load(src, allow_pickle=False)
        df = pd.DataFrame({"split": np.asarray(z["split"]).astype(str), "label": z["label"].astype(float),
                           "id": np.asarray(z["id"]).astype(str),
                           "primary": np.round(z["s_cnn_raw"].astype(float), 9),
                           "fallback": np.round(z["s_ridge_raw"].astype(float), 9)})
        out = []
        for half in ("dev", "test"):
            d = df[df["split"] == half].reset_index(drop=True)
            d["row"] = np.arange(len(d))
            out.append(d)
        return out[0], out[1]
    raise ValueError(fam)


def recompute(spec):
    conv = spec["convention"]
    dev, test = load_frames(spec)
    nd, nt = len(dev), len(test)
    k = k_rule(nd)
    elite = frame_order(dev, "label", conv)[:k]
    m = len(elite)
    q = q_int(m)
    cert = {}
    for arm in ("primary", "fallback"):
        ranks = frame_ranks(dev, arm, conv)
        er = sorted(int(ranks[i]) for i in elite)
        t = cdf_quantile(er, q, nd) if q <= m else None
        cert[arm] = (t, Fraction(t, nd) if t is not None else None, er)
    tp, tf = cert["primary"][0], cert["fallback"][0]
    Vp, Vf = cert["primary"][1], cert["fallback"][1]
    trusts = gate(Vp, Vf)
    sel = "primary" if trusts else "fallback"
    t_sel = cert[sel][0]
    t_deploy = math.ceil(Fraction(t_sel * nt, nd)) if t_sel is not None else nt
    kt = k_rule(nt)
    t_elite = frame_order(test, "label", conv)[:kt]
    t_ranks = frame_ranks(test, sel, conv)
    R = [int(t_ranks[i]) for i in t_elite]
    raw_hits = sum(1 for r in R if t_sel is not None and r <= t_sel) if t_sel is not None else kt
    frac_hits = sum(1 for r in R if t_sel is not None and r * nd <= t_sel * nt) if t_sel is not None else kt
    cov = {a: (sum(1 for r in cert[a][2] if cert[a][0] is not None and r <= cert[a][0]) if cert[a][0] is not None else m)
           for a in ("primary", "fallback")}
    return {"n_dev": nd, "n_test": nt, "k_dev": k, "m": m, "q": q, "t_p": tp, "t_f": tf,
            "V_p": Vp, "V_f": Vf, "trusts": trusts, "sel": sel, "prefix": t_deploy,
            "k_test": kt, "raw_hits": raw_hits, "frac_hits": frac_hits, "cov": cov}


def mc_trial(nd, nt, rng):
    k = k_rule(nd); kt = k_rule(nt)
    yd = rng.normal(size=nd); sd = rng.normal(size=nd)
    yt = rng.normal(size=nt); st = rng.normal(size=nt)
    elite_d = np.argsort(-yd, kind="stable")[:k]
    rd = np.empty(nd, dtype=np.int64); rd[np.argsort(-sd, kind="stable")] = np.arange(1, nd + 1)
    er = np.sort(rd[elite_d]); m = len(er)
    q = math.ceil((m + 1) * 0.95)
    cap = q > m
    t = int(er[q - 1]) if not cap else None
    rt = np.empty(nt, dtype=np.int64); rt[np.argsort(-st, kind="stable")] = np.arange(1, nt + 1)
    elite_t = np.argsort(-yt, kind="stable")[:kt]
    j = int(elite_t[rng.integers(kt)])
    R = int(rt[j])
    if cap:
        return True, True, True, q / (m + 1), 0
    raw_cov = R <= t
    frac_exact = R * nd <= t * nt
    frac_float = (R / nt) <= (t / nd)
    return bool(raw_cov), bool(frac_exact), bool(frac_float), q / (m + 1), int(frac_exact != frac_float)


def main():
    check("protocol_sha", sha256(PROTOCOL_PATH) == PROTOCOL_SHA256)
    protocol = json.loads(PROTOCOL_PATH.read_text())
    r1 = json.loads((ROOT / "results/summary.json").read_text())
    r1_rows = {r["surface"]: r for r in r1["rows"]}
    r2 = json.loads((ROOT / "results/round2_results.json").read_text())
    check("round2_zero_failures", r2["n_failures"] == 0)
    for rel, expected in protocol["frozen_inputs_sha256"].items():
        p = REPO / rel if rel.startswith("checks/") else TEAMS / rel
        check(f"input_sha:{rel}", sha256(p) == expected)

    # ---- third implementation recomputation ----
    for spec in protocol["surfaces"]:
        name = spec["surface"]
        rc = recompute(spec)
        row = r1_rows[name]
        anch = spec["anchors"]
        check(f"{name}:t_p_anchor", rc["t_p"] == anch["t_primary"])
        check(f"{name}:t_f_anchor", rc["t_f"] == anch["t_fallback"])
        check(f"{name}:decision_anchor", rc["trusts"] == anch["trusts"])
        for key, val in [("n_dev", rc["n_dev"]), ("n_test", rc["n_test"]), ("k_dev", rc["k_dev"]),
                         ("m", rc["m"]), ("q_v2", rc["q"]), ("t_primary_raw", rc["t_p"]),
                         ("t_fallback_raw", rc["t_f"]), ("deployed_prefix_t", rc["prefix"]),
                         ("k_test", rc["k_test"]), ("realized_test_hits_raw", rc["raw_hits"]),
                         ("realized_test_hits_frac", rc["frac_hits"])]:
            check(f"{name}:r1_{key}", row[key] == val)
        check(f"{name}:r1_V_p", row["V_primary"] == (str(rc["V_p"]) if rc["V_p"] is not None else None))
        check(f"{name}:r1_V_f", row["V_fallback"] == (str(rc["V_f"]) if rc["V_f"] is not None else None))
        check(f"{name}:r1_decision", row["decision_v2_1_trusts"] == rc["trusts"])
        check(f"{name}:r1_sel", row["selected_arm"] == rc["sel"])
        check(f"{name}:r1_cov", row["dev_empirical_coverage_raw"] == rc["cov"]["primary"] / rc["m"]
              and row["dev_empirical_coverage_frac"] == rc["cov"]["primary"] / rc["m"])
        check(f"{name}:monotone", gate(rc["V_p"], rc["V_f"]) == gate(rc["t_p"], rc["t_f"]))
        print(f"{name}: third-impl t=({rc['t_p']},{rc['t_f']}) trusts={rc['trusts']} OK", flush=True)

    # ---- independent-stream MC cross ----
    n1 = json.loads((TEAMS / "paper1_exchangeability_note_v1/results/normrank_addendum.json").read_text())["regimes"]
    n1_map = {"gck_missense_A": "gck_missense_esm", "rbm20_splice": "rbm20_splice_esm"}
    mc_rows = {}
    severe = {"scenario_gb1", "scenario_gfp", "scenario_aav9", "rbm20_splice"}
    for idx, spec in enumerate(protocol["surfaces"]):
        name = spec["surface"]
        nd, nt = spec["anchors"]["n_dev"], spec["anchors"]["n_test"]
        rng = np.random.default_rng(np.random.SeedSequence(MC_SEED_BASE + idx))
        raw_c = frac_c = float_c = boundary = 0
        nom = None
        for _ in range(MC_B):
            rc, fe, ff, nom, bd = mc_trial(nd, nt, rng)
            raw_c += rc; frac_c += fe; float_c += ff; boundary += bd
        raw_cov, frac_cov = raw_c / MC_B, frac_c / MC_B
        ratio = nd / nt
        prop = min(1.0, 0.95 * ratio)
        mc_rows[name] = {"n_dev": nd, "n_test": nt, "nominal": nom,
                         "raw_coverage": raw_cov, "frac_coverage": frac_cov,
                         "frac_coverage_float_variant": float_c / MC_B,
                         "float_exact_boundary_disagreements": boundary,
                         "prop3_1_expected_raw": prop,
                         "raw_below_nominal_3err": bool(raw_cov < nom - 3 * MC_ERR),
                         "frac_dev": frac_cov - nom}
        check(f"MC1:{name}", abs(frac_cov - nom) <= 3 * MC_ERR)
        check(f"MC3:{name}", abs(raw_cov - prop) <= 0.025)
        if name in severe:
            check(f"MC2_severe:{name}", raw_cov < nom - 3 * MC_ERR)
        if name in n1_map or name in n1:
            frozen_n1 = n1[n1_map.get(name, name)]["N1_frac_iid"]["coverage"]
            check(f"MC4:{name}", abs(frac_cov - frozen_n1) <= 0.025)
            mc_rows[name]["frozen_N1_coverage"] = frozen_n1
        print(f"MC {name}: raw={raw_cov:.4f} frac={frac_cov:.4f} nominal={nom:.4f} "
              f"prop={prop:.4f} boundary={boundary}", flush=True)
    failing = sorted(s for s, v in mc_rows.items() if v["raw_below_nominal_3err"])
    check("MC2_severe_all_fail", all(mc_rows[s]["raw_below_nominal_3err"] for s in severe))
    mc_summary = {"B": MC_B, "seed_base": MC_SEED_BASE, "mc_err": MC_ERR,
                  "raw_failing_set_3err": failing,
                  "severe_c0_faces": sorted(severe),
                  "mild_expected": ["cao_pc3", "gba1_esm"],
                  "rows": mc_rows}

    # ---- deterministic rebuild (byte identity) ----
    env = dict(os.environ, CUBLAS_WORKSPACE_CONFIG=":4096:8", PYTHONPATH="checks", CTC_V21_REBUILD="1")
    rebuild_path = ROOT / "results/rebuild_summary.json"
    if rebuild_path.exists():
        rebuild_path.unlink()
    proc = subprocess.run([sys.executable, str(REPO / "checks/v11_methods/run_ctc_gate_v2_1.py")],
                          env=env, cwd=str(REPO), capture_output=True, text=True)
    check("rebuild_returncode", proc.returncode == 0)
    if proc.returncode != 0:
        print(proc.stdout[-2000:], proc.stderr[-2000:])
    check("rebuild_byte_identical", rebuild_path.exists()
          and rebuild_path.read_bytes() == (ROOT / "results/summary.json").read_bytes())

    failures = [n for n, ok in CHECKS if not ok]
    out = {"round": 3, "n_checks": len(CHECKS), "n_failures": len(failures), "failures": failures,
           "protocol_sha256": PROTOCOL_SHA256, "mc_cross": mc_summary,
           "implementation": "pandas sort_values + scipy rankdata ordinal + binary-search CDF quantile + Fraction ceil + independent-stream MC + deterministic rebuild"}
    (ROOT / "results/round3_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({"n_checks": len(CHECKS), "n_failures": len(failures), "failures": failures[:10],
                      "raw_failing_set": failing}, indent=1))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())