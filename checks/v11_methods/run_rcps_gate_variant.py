#!/usr/bin/env python3
"""RCPS-Gate variant ablation (frozen protocol, read-only frozen scores).

Theory-strengthening ablation for CTC appendix section 11: replace CTC's
coverage-quantile certificate with an RCPS-style finite-sample RISK certificate
(Bentkus UCB on the dev elite miscoverage loss, alpha=0.1, delta_total=0.05,
per-arm delta/2=0.025 Bonferroni) on 18 frozen surfaces (v1 seven + v2 five +
six ESM certificate rows). NO new model computation, NO new test evaluation:
test numbers are frozen CTC anchors; v1 seven test effects and six ESM test
regrets are recomputed read-only under equivalence gates. CPU-only (numpy /
scipy / pandas); no torch / CUDA involved.

Protocol: checks/v11_methods/rcps_gate_variant_frozen_protocol.json (SHA-256 frozen).
"""
import hashlib
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import binom

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
REPO = Path("/home/proxy-function-gap")
ROOT = TEAMS / "paper1_rcps_gate_variant_v1"
PROTOCOL_PATH = Path(__file__).resolve().parent / "rcps_gate_variant_frozen_protocol.json"
PROTOCOL_SHA256 = "ca89a2d32de25cb168430301e6fe290addd6ddc810771611a2496e4f30fd8f83"
ALPHA = 0.1
DELTA_TOTAL = 0.05
DELTA_ARM = 0.025
ALPHA_CTC = 0.05
E = math.e

sys.path.insert(0, str(REPO / "checks/v11_methods"))
import run_ctc_v2_extended as X  # noqa: E402  (frozen family conventions / loaders)
import run_ctc_gate_v2 as V2  # noqa: E402  (verbatim v1 effect estimator)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1, ensure_ascii=False) + "\n")


# ---------------------------------------------------------------------------
# Family conventions (verbatim frozen upstream)
# ---------------------------------------------------------------------------

def is_v1(family):
    return family == "v1_ctc_artifact"


def score_order(scores, ids, family):
    if is_v1(family):
        return np.argsort(-scores, kind="stable")
    return X.score_order(scores, ids, family)


def label_order(labels, ids, family):
    if is_v1(family):
        return np.argsort(-labels, kind="stable")
    return X.label_order(labels, ids, family)


def elite_ranks(labels, scores, ids, family):
    k = X.k_rule(len(labels))
    elite = label_order(labels, ids, family)[:k]
    ranks = np.empty(len(labels), dtype=np.int64)
    ranks[score_order(scores, ids, family)] = np.arange(1, len(labels) + 1)
    return np.sort(ranks[elite]), k


def ctc_v2_t(labels, scores, ids, family):
    er, k = elite_ranks(labels, scores, ids, family)
    m = len(er)
    q = int(np.ceil((m + 1) * (1 - ALPHA_CTC)))
    if q > m:
        return None, k, q
    return int(er[q - 1]), k, q


def gate_trusts(t_p, t_f):
    if t_p is None:
        return False
    if t_f is None:
        return True
    return bool(t_p <= t_f)


# ---------------------------------------------------------------------------
# RCPS (Bentkus) core
# ---------------------------------------------------------------------------

def bentkus_ucb_table(k, delta_arm=DELTA_ARM):
    """u[j] = smallest alpha' with e*P(Bin(k,alpha')<=j) <= delta_arm; u[k]=1."""
    u = np.empty(k + 1)
    for j in range(k):
        lo = j / k
        u[j] = brentq(lambda a: E * binom.cdf(j, k, a) - delta_arm, lo, 1.0, xtol=1e-14)
    u[k] = 1.0
    return u


def rcps_min_t(er, alpha, u):
    """Smallest feasible trust threshold; None = feasibility cap (no certificate)."""
    k = len(er)
    j_max = None
    for j in range(k):
        if u[j] <= alpha:
            j_max = j
        else:
            break
    if j_max is None:
        return None, None, None, None
    t = int(er[k - 1 - j_max])
    return t, j_max, float(j_max / k), float(u[j_max])


def hoeffding_min_t(er, alpha, delta_arm=DELTA_ARM):
    k = len(er)
    eps = math.sqrt(math.log(1.0 / delta_arm) / (2.0 * k))
    j_max = None
    for j in range(k):
        if j / k + eps <= alpha:
            j_max = j
        else:
            break
    if j_max is None:
        return None
    return int(er[k - 1 - j_max])


def mc_null_validity(n, k, u, alpha, seed, B=2000):
    """Constant-score null: elite ranks uniform WITHOUT replacement; risk=(n-t)/n."""
    rng = np.random.default_rng(seed)
    j_max = None
    for j in range(k):
        if u[j] <= alpha:
            j_max = j
        else:
            break
    violations = 0
    caps = 0
    t_over_n = []
    for _ in range(B):
        er = np.sort(rng.choice(n, size=k, replace=False) + 1)
        if j_max is None:
            caps += 1
            continue
        t = int(er[k - 1 - j_max])
        risk = (n - t) / n
        if risk > alpha + 1e-12:
            violations += 1
        t_over_n.append(t / n)
    return {"B": B, "seed": seed, "n_dev": n, "k": k,
            "j_max": j_max, "cap_runs": caps, "violations": violations,
            "violation_rate": violations / B,
            "violation_rate_feasible_only": (violations / (B - caps)) if B > caps else None,
            "t_over_n_mean": float(np.mean(t_over_n)) if t_over_n else None}


# ---------------------------------------------------------------------------
# Loaders
# ---------------------------------------------------------------------------

def load_surface(spec):
    fam = spec["family"]
    if is_v1(fam):
        z = np.load(TEAMS / spec["score_source"], allow_pickle=True)
        out = {"family": fam}
        for half, lk, pk, rk in [("dev", "dev_labels", "dev_proxy", "dev_ridge"),
                                  ("test", "test_labels", "test_proxy", "test_ridge")]:
            ids = z["test_ids"].astype(str).tolist() if half == "test" else None
            out[half] = {"labels": z[lk].astype(float), "ids": ids,
                         "ev": {"primary": z[pk].astype(float), "fallback": z[rk].astype(float)}}
        return out
    return X.load_surface(spec)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    digest = sha256(PROTOCOL_PATH)
    if digest != PROTOCOL_SHA256:
        raise RuntimeError(f"protocol hash mismatch: {digest}")
    protocol = json.loads(PROTOCOL_PATH.read_text())
    assert protocol["parameters"]["alpha"] == ALPHA
    assert protocol["parameters"]["delta_per_arm"] == DELTA_ARM
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    for rel, expected in protocol["frozen_inputs_sha256"].items():
        p = REPO / rel if rel.startswith("checks/") else TEAMS / rel
        actual = sha256(p)
        if actual != expected:
            raise RuntimeError(f"frozen input hash mismatch: {rel} {actual}")
    # feasibility thresholds re-derived at run time must equal preregistered
    ft = protocol["feasibility_thresholds_preregistered"]
    k = 1
    while E * binom.cdf(0, k, ALPHA) > DELTA_ARM:
        k += 1
    assert k == ft["bentkus_k_min"], k
    k = 1
    while math.sqrt(math.log(1 / DELTA_ARM) / (2 * k)) > ALPHA:
        k += 1
    assert k == ft["hoeffding_k_min"], k
    k = 1
    while E * binom.cdf(0, k, 0.05) > DELTA_ARM:
        k += 1
    assert k == ft["matched_alpha_0.05_k_min"], k

    ROOT.mkdir(parents=True, exist_ok=True)
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "results/artifacts").mkdir(exist_ok=True)
    (ROOT / "protocol").mkdir(exist_ok=True)
    (ROOT / "protocol/rcps_gate_variant_frozen_protocol.json").write_bytes(PROTOCOL_PATH.read_bytes())
    (ROOT / "protocol/protocol_sha256.txt").write_text(digest + "\n")

    specs = {s["surface"]: s for s in protocol["surfaces"]}
    assert list(specs) == protocol["surfaces_order"]
    rows, failures = [], []
    max_anchor_dev = 0.0
    for idx, name in enumerate(protocol["surfaces_order"]):
        spec = specs[name]
        fam = spec["family"]
        data = load_surface(spec)
        dev, test = data["dev"], data["test"]
        nd, nt = len(dev["labels"]), len(test["labels"])
        if nd != spec["n_dev_expected"] or nt != spec["n_test_expected"]:
            failures.append(f"{name}: n mismatch dev {nd}/{spec['n_dev_expected']} test {nt}/{spec['n_test_expected']}")
        anchor = spec["anchors"]
        ca = anchor["ctc_v2"]

        # --- equivalence gate: CTC v2 recomputation must equal frozen anchors ---
        er_p, k = elite_ranks(dev["labels"], dev["ev"]["primary"], dev["ids"], fam)
        er_f, k_f = elite_ranks(dev["labels"], dev["ev"]["fallback"], dev["ids"], fam)
        assert k == k_f == ca["k_dev"]
        t_p_ctc, _, q = ctc_v2_t(dev["labels"], dev["ev"]["primary"], dev["ids"], fam)
        t_f_ctc, _, q_f = ctc_v2_t(dev["labels"], dev["ev"]["fallback"], dev["ids"], fam)
        trusts_ctc = gate_trusts(t_p_ctc, t_f_ctc)
        if not (t_p_ctc == ca["t_primary"] and t_f_ctc == ca["t_fallback"] and trusts_ctc == ca["trusts"]):
            failures.append(f"{name}: CTC v2 anchor mismatch recomputed=({t_p_ctc},{t_f_ctc},{trusts_ctc}) frozen=({ca['t_primary']},{ca['t_fallback']},{ca['trusts']})")

        # --- RCPS Bentkus primary variant ---
        u = bentkus_ucb_table(k)
        t_p, jm_p, risk_p, ucb_p = rcps_min_t(er_p, ALPHA, u)
        t_f, jm_f, risk_f, ucb_f = rcps_min_t(er_f, ALPHA, u)
        trusts = gate_trusts(t_p, t_f)
        # secondary diagnostics
        t_p_h = hoeffding_min_t(er_p, ALPHA)
        t_f_h = hoeffding_min_t(er_f, ALPHA)
        trusts_h = gate_trusts(t_p_h, t_f_h)
        t_p_m, _, _, _ = rcps_min_t(er_p, 0.05, u)
        t_f_m, _, _, _ = rcps_min_t(er_f, 0.05, u)
        trusts_m = gate_trusts(t_p_m, t_f_m)

        # --- test anchors (read-only; recomputation gates per family) ---
        ta = anchor["test_anchor"]
        dev_max = 0.0
        if is_v1(fam):
            perms = [np.random.default_rng(s).permutation(nt) for s in V2.SEEDS]
            eff_p = V2.effect(test["labels"], test["ev"]["primary"], test["ids"], perms)
            eff_f = V2.effect(test["labels"], test["ev"]["fallback"], test["ids"], perms)
            dev_max = max(abs(eff_p - ta["primary"]), abs(eff_f - ta["fallback"]))
            if dev_max > 1e-6:
                failures.append(f"{name}: v1 test effect deviation {dev_max} > 1e-6")
        elif fam in ("esm_tie_robust", "gck_missense_stabilized"):
            tperms = X.perms_for(nt, fam)
            reg_p = float(X.bon_regrets(test["labels"], test["ev"]["primary"], test["ids"], tperms, fam).mean())
            reg_f = float(X.bon_regrets(test["labels"], test["ev"]["fallback"], test["ids"], tperms, fam).mean())
            reg_r = float(X.bon_regrets(test["labels"], None, test["ids"], tperms, fam).mean())
            dev_max = max(abs(reg_p - ta["primary"]), abs(reg_f - ta["fallback"]), abs(reg_r - ta["random"]))
            if dev_max > 1e-9:
                failures.append(f"{name}: ESM test regret deviation {dev_max} > 1e-9")
        max_anchor_dev = max(max_anchor_dev, dev_max)

        selected = "primary" if trusts else "fallback"
        mech_better = "primary" if ta["primary"] <= ta["fallback"] else "fallback"
        mc = mc_null_validity(nd, k, u, ALPHA, 20261201 + idx,
                              B=protocol["secondary_diagnostics"]["D3_mc_null_validity"]["B"])
        row = {
            "surface": name, "family": fam, "role": spec["role"],
            "n_dev": nd, "n_test": nt, "k_dev": k, "q_ctc_v2": q,
            "ctc_v2_recomputed": {"t_primary": t_p_ctc, "t_fallback": t_f_ctc, "trusts": trusts_ctc},
            "ctc_v2_anchor": ca, "ctc_v2_anchor_match": bool(
                t_p_ctc == ca["t_primary"] and t_f_ctc == ca["t_fallback"] and trusts_ctc == ca["trusts"]),
            "rcps_bentkus": {
                "t_primary": t_p, "t_fallback": t_f, "trusts": trusts,
                "j_max_primary": jm_p, "j_max_fallback": jm_f,
                "emp_risk_at_tmin_primary": risk_p, "emp_risk_at_tmin_fallback": risk_f,
                "bentkus_ucb_at_tmin_primary": ucb_p, "bentkus_ucb_at_tmin_fallback": ucb_f,
                "cap_fired_primary": t_p is None, "cap_fired_fallback": t_f is None,
                "selected_arm": selected,
                "selected_t_over_n_test": ((t_p if trusts else t_f) / nt) if (t_p if trusts else t_f) is not None else None,
            },
            "rcps_hoeffding": {"t_primary": t_p_h, "t_fallback": t_f_h, "trusts": trusts_h},
            "rcps_matched_alpha_0.05": {"t_primary": t_p_m, "t_fallback": t_f_m, "trusts": trusts_m},
            "agree_with_ctc_v2": bool(trusts == ca["trusts"]),
            "test_anchor": ta,
            "test_anchor_max_deviation": dev_max,
            "mechanical_better_arm": mech_better,
            "selected_better_arm_mechanical": bool(selected == mech_better),
            "mc_null_validity": mc,
        }
        rows.append(row)
        np.savez(ROOT / "results/artifacts" / f"dev_{name}.npz",
                 labels=dev["labels"], er_primary=er_p, er_fallback=er_f,
                 ev_primary=dev["ev"]["primary"], ev_fallback=dev["ev"]["fallback"])
        dump_json(row, ROOT / "results" / f"{name}.json")
        print(json.dumps({name: {"k": k, "rcps_t_p": t_p, "rcps_t_f": t_f, "trusts": trusts,
                                  "ctc_trusts": ca["trusts"], "agree": row["agree_with_ctc_v2"],
                                  "hoeffding": trusts_h, "matched": trusts_m,
                                  "anchor_dev": dev_max, "mc_viol": mc["violation_rate"]}}, indent=1), flush=True)

    if failures:
        dump_json({"failures": failures, "rows": rows}, ROOT / "results/equivalence_failures.json")
        raise RuntimeError("equivalence gates failed; summary NOT written: " + "; ".join(failures))

    pred = protocol["preregistered_predictions"]
    by = {r["surface"]: r for r in rows}
    p1 = all(by[s]["rcps_bentkus"]["cap_fired_primary"] and by[s]["rcps_bentkus"]["cap_fired_fallback"]
             and not by[s]["rcps_bentkus"]["trusts"] for s in pred["P1_small_k_double_cap"]["surfaces"])
    p2 = all(by[s]["rcps_bentkus"]["trusts"] for s in pred["P2_strong_signal_agreement"]["surfaces"])
    n_trust = sum(r["rcps_bentkus"]["trusts"] for r in rows)
    n_ctc = sum(r["ctc_v2_anchor"]["trusts"] for r in rows)
    p3 = bool(n_trust <= 11 and n_trust < n_ctc)
    p4 = all(r["mc_null_validity"]["violation_rate"] <= DELTA_ARM for r in rows)
    n_h = sum(r["rcps_hoeffding"]["trusts"] for r in rows)
    p5 = bool(n_h <= n_trust)
    summary = {
        "analysis_id": "paper1_rcps_gate_variant_v1",
        "protocol_sha256": digest, "script_sha256": sha256(Path(__file__)),
        "alpha": ALPHA, "delta_total": DELTA_TOTAL, "delta_per_arm": DELTA_ARM,
        "null_encodes": "t=null means feasibility cap: no trust threshold certifies risk<=alpha at delta_arm on this dev; arm untrusted",
        "n_surfaces": len(rows), "rows": rows,
        "rcps_bentkus_trusts_count": n_trust,
        "ctc_v2_trusts_count": n_ctc,
        "rcps_hoeffding_trusts_count": n_h,
        "rcps_matched_alpha_trusts_count": sum(r["rcps_matched_alpha_0.05"]["trusts"] for r in rows),
        "agreement_with_ctc_v2_count": sum(r["agree_with_ctc_v2"] for r in rows),
        "decision_disagreements": [r["surface"] for r in rows if not r["agree_with_ctc_v2"]],
        "selected_better_arm_mechanical_count": sum(r["selected_better_arm_mechanical"] for r in rows),
        "cap_fired_surfaces": [r["surface"] for r in rows if r["rcps_bentkus"]["cap_fired_primary"] or r["rcps_bentkus"]["cap_fired_fallback"]],
        "equivalence": {"all_pass": True, "max_anchor_deviation": max_anchor_dev},
        "predictions": {
            "P1_small_k_double_cap": {"predicted": True, "observed": p1, "confirmed": p1},
            "P2_strong_signal_agreement": {"predicted": True, "observed": p2, "confirmed": p2,
                                            "per_surface": {s: by[s]["rcps_bentkus"]["trusts"] for s in pred["P2_strong_signal_agreement"]["surfaces"]}},
            "P3_conservatism": {"predicted": "trusts<=11 and <15", "observed": n_trust, "confirmed": p3},
            "P4_mc_validity": {"predicted": "violation_rate<=0.025 all 18", "observed": p4, "confirmed": p4,
                                "max_violation_rate": max(r["mc_null_validity"]["violation_rate"] for r in rows)},
            "P5_hoeffding_more_conservative": {"predicted": True, "observed": p5, "confirmed": p5,
                                                "hoeffding_trusts": n_h, "bentkus_trusts": n_trust},
        },
        "certificate_semantics": protocol["certificate_semantics"],
        "disclosures": protocol["disclosures"],
    }
    dump_json(summary, ROOT / "results/summary.json")
    print(json.dumps({"rcps_trusts": n_trust, "ctc_trusts": n_ctc, "hoeffding_trusts": n_h,
                      "agreements": summary["agreement_with_ctc_v2_count"],
                      "disagreements": summary["decision_disagreements"],
                      "predictions": {k: v["confirmed"] for k, v in summary["predictions"].items()},
                      "max_anchor_dev": max_anchor_dev, "n": len(rows)}, indent=1))


if __name__ == "__main__":
    sys.exit(main())