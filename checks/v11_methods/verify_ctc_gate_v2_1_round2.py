#!/usr/bin/env python3
"""Round-2 independent verification of CTC-Gate v2.1 (fractional-rank C0 remedy).

Independent implementation: pure-Python sorted-key ranks (NO numpy argsort /
lexsort for ranking), counting-rank formula cross-check on pools n<=1200,
fractions.Fraction exact quantiles, exact integer ceil, manual coverage
counting, integer cross-multiplication coverage events. NO import of the
runner or run_ctc_v2_extended. Recomputes ALL 19 rows from the same hash-locked
raw frozen sources and compares every certificate field to round 1 exactly.
Boundary tests: cap regime, gate +inf semantics, integer-vs-float ceil for
m in 1..2999, monotonicity on synthetic tied pools, cross-multiplication vs
Fraction equivalence.
"""
import hashlib
import json
import math
import os
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
REPO = Path("/home/proxy-function-gap")
ROOT = TEAMS / "paper1_ctc_gate_v2_1"
PROTOCOL_PATH = REPO / "checks/v11_methods/ctc_gate_v2_1_frozen_protocol.json"
PROTOCOL_SHA256 = "80e9900afc06289896add6e794601abf9fdc1d8eaa12c2579cfbab6fe9204abf"

CHECKS = []


def check(name, cond):
    CHECKS.append((name, bool(cond)))
    return bool(cond)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def q_exact(m):
    return ((m + 1) * 19 + 19) // 20


def k_rule(n):
    return max(3, (n + 9) // 10)


def tie_key(i, ids, convention):
    if convention == "stable_argsort":
        return (i,)
    return (str(ids[i]), i)


def py_ranks(values, ids, convention):
    """Pure-Python ranks: sorted() with explicit (-value, tie_key) tuples."""
    n = len(values)
    vals = [float(v) for v in values]
    order = sorted(range(n), key=lambda i: (-vals[i], tie_key(i, ids, convention)))
    ranks = [0] * n
    for pos, i in enumerate(order):
        ranks[i] = pos + 1
    return ranks


def py_elite(labels, ids, convention, k):
    vals = [float(v) for v in labels]
    return sorted(range(len(vals)), key=lambda i: (-vals[i], tie_key(i, ids, convention)))[:k]


def counting_ranks(values, ids, convention):
    """O(n^2) counting formula: rank_i = 1 + #{s_j>s_i} + #{ties with smaller key}."""
    n = len(values)
    vals = [float(v) for v in values]
    keys = [tie_key(i, ids, convention) for i in range(n)]
    ranks = [0] * n
    for i in range(n):
        c = 1
        vi, ki = vals[i], keys[i]
        for j in range(n):
            if vals[j] > vi or (vals[j] == vi and keys[j] < ki):
                c += 1
        ranks[i] = c
    return ranks


def gate(tp, tf):
    if tp is None:
        return False
    if tf is None:
        return True
    return bool(tp <= tf)


def load_surface(spec):
    fam = spec["family"]
    src = TEAMS / spec["score_source"]
    if fam == "v1_legacy":
        z = np.load(src, allow_pickle=True)
        dev = {"labels": z["dev_labels"].tolist(), "ids": [str(i) for i in range(len(z["dev_labels"]))],
               "scores": {"primary": z["dev_proxy"].tolist(), "fallback": z["dev_ridge"].tolist()}}
        test = {"labels": z["test_labels"].tolist(), "ids": [str(x) for x in z["test_ids"]],
                "scores": {"primary": z["test_proxy"].tolist(), "fallback": z["test_ridge"].tolist()}}
        return dev, test
    if fam == "v2_multisurface":
        z = np.load(src, allow_pickle=True)
        split = [str(x) for x in z["split"]]
        labels = z["label"].tolist()
        ids = [str(x) for x in z["id"]]
        raw = {"primary": z["proxy"].tolist(), "fallback": z["ridge"].tolist()}
        out = []
        for half in ("dev", "test"):
            idx = [i for i, s in enumerate(split) if s == half]
            out.append({"labels": [labels[i] for i in idx], "ids": [ids[i] for i in idx],
                        "scores": {a: [v[i] for i in idx] for a, v in raw.items()}})
        return out[0], out[1]
    if fam == "esm_tie_robust":
        z = np.load(src, allow_pickle=False)
        out = []
        for half, lk, ik, pk, fk in [("dev", "dev_labels", "dev_ids", "s_esm_dev", "s_onehot_dev"),
                                     ("test", "test_labels", "test_ids", "s_esm", "s_onehot")]:
            out.append({"labels": z[lk].tolist(), "ids": [str(x) for x in z[ik]],
                        "scores": {"primary": np.round(z[pk].astype(float), 9).tolist(),
                                   "fallback": np.round(z[fk].astype(float), 9).tolist()}})
        return out[0], out[1]
    if fam == "gck_missense_stabilized":
        cal = spec["caliber"]
        base = TEAMS / "paper1_gse304851_missense_v1/results"
        out = []
        for half in ("dev", "test"):
            fr = pd.read_csv(base / f"{half}_frame_{cal}.tsv.gz", sep="\t", float_precision="round_trip")
            out.append({"labels": fr["label"].tolist(), "ids": fr["id"].astype(str).tolist(),
                        "scores": {"primary": fr["s_esm_r9"].tolist(), "fallback": fr["s_onehot_r9"].tolist()}})
        return out[0], out[1]
    if fam == "etis_tie":
        z = np.load(src, allow_pickle=False)
        split = [str(x) for x in z["split"]]
        labels = z["label"].tolist()
        ids = [str(x) for x in z["id"]]
        s = {"primary": np.round(z["s_cnn_raw"].astype(float), 9).tolist(),
             "fallback": np.round(z["s_ridge_raw"].astype(float), 9).tolist()}
        out = []
        for half in ("dev", "test"):
            idx = [i for i, sp in enumerate(split) if sp == half]
            out.append({"labels": [labels[i] for i in idx], "ids": [ids[i] for i in idx],
                        "scores": {a: [v[i] for i in idx] for a, v in s.items()}})
        return out[0], out[1]
    raise ValueError(fam)


def main():
    check("protocol_sha", sha256(PROTOCOL_PATH) == PROTOCOL_SHA256)
    protocol = json.loads(PROTOCOL_PATH.read_text())
    r1 = json.loads((ROOT / "results/summary.json").read_text())
    r1_rows = {r["surface"]: r for r in r1["rows"]}
    for rel, expected in protocol["frozen_inputs_sha256"].items():
        p = REPO / rel if rel.startswith("checks/") else TEAMS / rel
        check(f"input_sha:{rel}", sha256(p) == expected)

    counting_crosschecked = []
    for spec in protocol["surfaces"]:
        name, conv = spec["surface"], spec["convention"]
        dev, test = load_surface(spec)
        nd, nt = len(dev["labels"]), len(test["labels"])
        anch = spec["anchors"]
        check(f"{name}:n_dev", nd == anch["n_dev"])
        check(f"{name}:n_test", nt == anch["n_test"])
        k = k_rule(nd)
        elite = py_elite(dev["labels"], dev["ids"], conv, k)
        m = len(elite)
        q = q_exact(m)
        check(f"{name}:q_anchor", q == anch["q_v2"])
        check(f"{name}:m_anchor", m == anch["m"])
        check(f"{name}:q_float_cross", q == math.ceil((m + 1) * 0.95))
        cert = {}
        for arm in ("primary", "fallback"):
            ranks = py_ranks(dev["scores"][arm], dev["ids"], conv)
            if nd <= 1200:
                cr = counting_ranks(dev["scores"][arm], dev["ids"], conv)
                check(f"{name}:{arm}:counting_ranks_dev", cr == ranks)
                counting_crosschecked.append(f"{name}:{arm}:dev")
            er = sorted(ranks[i] for i in elite)
            t_raw = er[q - 1] if q <= m else None
            V = Fraction(t_raw, nd) if t_raw is not None else None
            cov_raw = sum(1 for r in er if t_raw is not None and r <= t_raw) if t_raw is not None else m
            cov_frac = sum(1 for r in er if V is not None and Fraction(r, nd) <= V) if V is not None else m
            cert[arm] = {"t": t_raw, "V": V, "cov_raw": cov_raw, "cov_frac": cov_frac}
        tp, tf = cert["primary"]["t"], cert["fallback"]["t"]
        Vp, Vf = cert["primary"]["V"], cert["fallback"]["V"]
        check(f"{name}:t_p_anchor", tp == anch["t_primary"])
        check(f"{name}:t_f_anchor", tf == anch["t_fallback"])
        trusts = gate(Vp, Vf)
        check(f"{name}:monotone_gate", trusts == gate(tp, tf))
        check(f"{name}:decision_anchor", trusts == anch["trusts"])
        sel = "primary" if trusts else "fallback"
        t_sel, V_sel = cert[sel]["t"], cert[sel]["V"]
        if t_sel is not None:
            pref = Fraction(t_sel * nt, nd)
            t_deploy = -(-pref.numerator // pref.denominator)
        else:
            t_deploy = nt
        kt = k_rule(nt)
        t_elite = py_elite(test["labels"], test["ids"], conv, kt)
        t_ranks = py_ranks(test["scores"][sel], test["ids"], conv)
        if nt <= 1200:
            cr = counting_ranks(test["scores"][sel], test["ids"], conv)
            check(f"{name}:counting_ranks_test", cr == t_ranks)
            counting_crosschecked.append(f"{name}:test")
        R = [t_ranks[i] for i in t_elite]
        raw_hits = sum(1 for r in R if t_sel is not None and r <= t_sel) if t_sel is not None else kt
        frac_hits = sum(1 for r in R if t_sel is not None and r * nd <= t_sel * nt) if t_sel is not None else kt

        row = r1_rows[name]
        check(f"{name}:r1_t_p", row["t_primary_raw"] == tp)
        check(f"{name}:r1_t_f", row["t_fallback_raw"] == tf)
        check(f"{name}:r1_V_p", row["V_primary"] == (str(Vp) if Vp is not None else None))
        check(f"{name}:r1_V_f", row["V_fallback"] == (str(Vf) if Vf is not None else None))
        check(f"{name}:r1_decision", row["decision_v2_1_trusts"] == trusts)
        check(f"{name}:r1_q", row["q_v2"] == q)
        check(f"{name}:r1_m", row["m"] == m)
        check(f"{name}:r1_k", row["k_dev"] == k)
        check(f"{name}:r1_k_test", row["k_test"] == kt)
        check(f"{name}:r1_sel", row["selected_arm"] == sel)
        check(f"{name}:r1_prefix", row["deployed_prefix_t"] == t_deploy)
        check(f"{name}:r1_hits_raw", row["realized_test_hits_raw"] == raw_hits)
        check(f"{name}:r1_hits_frac", row["realized_test_hits_frac"] == frac_hits)
        check(f"{name}:r1_cov_raw", row["dev_empirical_coverage_raw"] == cert["primary"]["cov_raw"] / m)
        check(f"{name}:r1_cov_frac", row["dev_empirical_coverage_frac"] == cert["primary"]["cov_frac"] / m)
        check(f"{name}:r1_cov_raw_f", row["dev_empirical_coverage_raw_fallback"] == cert["fallback"]["cov_raw"] / m)
        check(f"{name}:r1_cov_frac_f", row["dev_empirical_coverage_frac_fallback"] == cert["fallback"]["cov_frac"] / m)
        check(f"{name}:cov_identity", cert["primary"]["cov_raw"] == cert["primary"]["cov_frac"]
              and cert["fallback"]["cov_raw"] == cert["fallback"]["cov_frac"])
        check(f"{name}:cov_eq_q", (cert["primary"]["cov_raw"] == q if q <= m else True))
        check(f"{name}:r1_ratio", row["n_dev_over_n_test"] == nd / nt)
        check(f"{name}:r1_c0", row["c0_scale_violation"] == (nd / nt < 0.9))
        check(f"{name}:r1_cons", row["conservative_side"] == (nd / nt > 1.1))
        check(f"{name}:r1_sel_t_over_nt", row["selected_t_over_n_test_raw_v2_disclosure"] == (t_sel / nt if t_sel is not None else None))
        check(f"{name}:r1_test_cov_raw", row["realized_test_elite_coverage_raw"] == raw_hits / kt)
        check(f"{name}:r1_test_cov_frac", row["realized_test_elite_coverage_frac"] == frac_hits / kt)
        print(f"{name}: t=({tp},{tf}) V=({Vp},{Vf}) trusts={trusts} prefix={t_deploy} "
              f"hits=({raw_hits},{frac_hits}) OK", flush=True)

    # ---- boundary tests ----
    check("cap:m5_alpha005", q_exact(5) == 6 and 6 > 5)
    check("cap:m18_alpha005", q_exact(18) == 19 and 19 > 18)
    check("cap:m19_alpha005", q_exact(19) == 19 and 19 <= 19)
    check("gate:inf_inf", gate(None, None) is False)
    check("gate:inf_fin", gate(None, Fraction(1, 2)) is False)
    check("gate:fin_inf", gate(Fraction(1, 2), None) is True)
    check("gate:equal", gate(Fraction(1, 2), Fraction(1, 2)) is True)
    check("gate:less", gate(Fraction(1, 3), Fraction(1, 2)) is True)
    ceil_ok = all(q_exact(m) == math.ceil((m + 1) * 0.95) for m in range(1, 3000))
    check("ceil_int_vs_float_1_2999", ceil_ok)
    rng = np.random.default_rng(20261204)
    mono_ok, cross_ok = True, True
    for trial in range(300):
        nd = int(rng.integers(10, 90)); nt = int(rng.integers(10, 130))
        conv = "stable_argsort" if trial % 2 == 0 else "id_lexsort"
        ids = [f"id{int(rng.integers(0, 20))}" for _ in range(nd)]
        yd = rng.integers(0, 6, size=nd).astype(float)
        ts = {}
        for arm in ("p", "f"):
            sd = rng.integers(0, 6, size=nd).astype(float)
            ranks = py_ranks(sd, ids, conv)
            elite = py_elite(yd, ids, conv, k_rule(nd))
            er = sorted(ranks[i] for i in elite)
            m = len(er); q = q_exact(m)
            t = er[q - 1] if q <= m else None
            ts[arm] = (t, Fraction(t, nd) if t is not None else None)
        if gate(ts["p"][1], ts["f"][1]) != gate(ts["p"][0], ts["f"][0]):
            mono_ok = False
        if (ts["p"][1] is not None and ts["f"][1] is not None
                and (ts["p"][1] <= ts["f"][1]) != (ts["p"][0] <= ts["f"][0])):
            mono_ok = False
        for _ in range(20):
            r = int(rng.integers(1, nt + 1))
            if ts["p"][0] is not None:
                if (Fraction(r, nt) <= ts["p"][1]) != (r * nd <= ts["p"][0] * nt):
                    cross_ok = False
    check("synthetic_monotonicity_300", mono_ok)
    check("crossmult_vs_fraction_6000", cross_ok)

    failures = [n for n, ok in CHECKS if not ok]
    out = {"round": 2, "n_checks": len(CHECKS), "n_failures": len(failures),
           "failures": failures,
           "counting_rank_crosschecked": counting_crosschecked,
           "protocol_sha256": PROTOCOL_SHA256,
           "implementation": "pure-Python sorted-key ranks + counting-rank formula (n<=1200) + Fraction quantile + integer ceil + manual counting; no runner import"}
    (ROOT / "results/round2_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({"n_checks": len(CHECKS), "n_failures": len(failures), "failures": failures[:10]}, indent=1))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())