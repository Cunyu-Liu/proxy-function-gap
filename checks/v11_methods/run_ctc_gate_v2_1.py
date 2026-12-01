#!/usr/bin/env python3
"""CTC-Gate v2.1: fractional-rank (V=rank/n) C0 remedy — formal frozen-data rerun.

Upgrades the exchangeability-note N1 remedy from null-model MC validation to a
formal certificate run on ALL 19 frozen CTC rows (v1 seven surfaces + v2 five
surfaces + six ESM rows + eTIS). Read-only on frozen dev/test scores; NO new
model computation, NO new test evaluation, v2 artifacts NOT modified.

Per-arm alpha/2=0.05, q=ceil((m+1)*19/20) by exact integer arithmetic, q>m ->
t=+inf (null). Certificate V = t_raw/n_dev as exact Fraction; gate trusts
primary iff V_p <= V_f (monotone-equivalent to the frozen raw-rank comparison).
Deployed prefix ceil(V_sel*n_test); coverage event R*n_dev <= t_raw_sel*n_test
(exact integer cross-multiplication). Equivalence anchors (frozen v2 raw t/q/m/
decision/n) must pass BEFORE the summary is written.

Protocol: checks/v11_methods/ctc_gate_v2_1_frozen_protocol.json (SHA-256 frozen
before any computation). Rebuild mode: CTC_V21_REBUILD=1 writes
results/rebuild_summary.json for the round-3 byte-identity check.
"""
import hashlib
import json
import os
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
REPO = Path("/home/proxy-function-gap")
ROOT = TEAMS / "paper1_ctc_gate_v2_1"
PROTOCOL_PATH = Path(__file__).resolve().parent / "ctc_gate_v2_1_frozen_protocol.json"
PROTOCOL_SHA256 = "80e9900afc06289896add6e794601abf9fdc1d8eaa12c2579cfbab6fe9204abf"
ALPHA_PER_ARM = 0.05
REBUILD = os.environ.get("CTC_V21_REBUILD") == "1"


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1, ensure_ascii=False) + "\n")


def q_exact(m):
    return ((m + 1) * 19 + 19) // 20


def q_float(m):
    return int(np.ceil((m + 1) * (1 - ALPHA_PER_ARM)))


def k_rule(n):
    k = max(3, int(np.ceil(0.1 * n)))
    assert k == max(3, (n + 9) // 10), f"k rule float/integer disagree at n={n}"
    return k


def order_indices(values, ids, convention):
    n = len(values)
    if convention == "stable_argsort":
        return np.argsort(-values, kind="stable")
    if convention == "id_lexsort":
        return np.lexsort((np.arange(n), np.asarray(ids), -values))
    raise ValueError(convention)


def ranks_from(values, ids, convention):
    n = len(values)
    ranks = np.empty(n, dtype=np.int64)
    ranks[order_indices(values, ids, convention)] = np.arange(1, n + 1)
    return ranks


def gate_trusts(tp, tf):
    """None = +inf. (inf,inf)->reject; (inf,finite)->reject; (finite,inf)->trust."""
    if tp is None:
        return False
    if tf is None:
        return True
    return bool(tp <= tf)


# ---------------------------------------------------------------------------
# Read-only loaders (frozen artifacts, hash-asserted in main)
# ---------------------------------------------------------------------------

def load_v1_legacy(spec):
    z = np.load(TEAMS / spec["score_source"], allow_pickle=True)
    dev = {"labels": z["dev_labels"].astype(float),
           "ids": [str(i) for i in range(len(z["dev_labels"]))],
           "scores": {"primary": z["dev_proxy"].astype(float), "fallback": z["dev_ridge"].astype(float)}}
    test = {"labels": z["test_labels"].astype(float),
            "ids": z["test_ids"].astype(str).tolist(),
            "scores": {"primary": z["test_proxy"].astype(float), "fallback": z["test_ridge"].astype(float)}}
    return dev, test


def load_extended(spec, ext_specs):
    sys.path.insert(0, str(REPO / "checks/v11_methods"))
    import run_ctc_v2_extended as EXT
    data = EXT.load_surface(ext_specs[spec["surface"]])
    out = []
    for half in ("dev", "test"):
        h = data[half]
        out.append({"labels": h["labels"], "ids": h["ids"],
                    "scores": {a: h["ev"][a] for a in ("primary", "fallback")}})
    return out[0], out[1]


def load_etis(spec):
    z = np.load(TEAMS / spec["score_source"], allow_pickle=False)
    split = z["split"].astype(str)
    labels = z["label"].astype(float)
    ids = z["id"].astype(str)
    s = {"primary": np.round(z["s_cnn_raw"].astype(float), 9),
         "fallback": np.round(z["s_ridge_raw"].astype(float), 9)}
    out = []
    for half in ("dev", "test"):
        m = split == half
        out.append({"labels": labels[m], "ids": ids[m].tolist(),
                    "scores": {a: v[m] for a, v in s.items()}})
    return out[0], out[1]


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    digest = sha256(PROTOCOL_PATH)
    if digest != PROTOCOL_SHA256:
        raise RuntimeError(f"protocol hash mismatch: {digest}")
    protocol = json.loads(PROTOCOL_PATH.read_text())
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")

    def input_hashes():
        out = {}
        for rel, expected in protocol["frozen_inputs_sha256"].items():
            p = REPO / rel if rel.startswith("checks/") else TEAMS / rel
            actual = sha256(p)
            if actual != expected:
                raise RuntimeError(f"frozen input hash mismatch: {rel} {actual}")
            out[rel] = actual
        return out

    manifest_before = input_hashes()
    summary_path = ROOT / ("results/rebuild_summary.json" if REBUILD else "results/summary.json")
    if summary_path.exists():
        raise RuntimeError(f"one-shot guard: {summary_path} exists; refusing to re-evaluate")
    ROOT.mkdir(parents=True, exist_ok=True)
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "results/ranks").mkdir(exist_ok=True)
    (ROOT / "protocol").mkdir(exist_ok=True)
    if not REBUILD:
        (ROOT / "protocol/ctc_gate_v2_1_frozen_protocol.json").write_bytes(PROTOCOL_PATH.read_bytes())
        (ROOT / "protocol/protocol_sha256.txt").write_text(digest + "\n")
        dump_json(manifest_before, ROOT / "input_manifest.json")

    v2_sum = json.loads((TEAMS / "paper1_ctc_gate_v2/results/summary.json").read_text())
    ext_sum = json.loads((TEAMS / "paper1_ctc_v2_extended/results/summary.json").read_text())
    etis_ctc = json.loads((TEAMS / "paper1_etis_quasiprospective_v1/results/ctc_audit.json").read_text())
    etis_gate = json.loads((TEAMS / "paper1_etis_quasiprospective_v1/results/gate_audit.json").read_text())
    ext_prot = json.loads((REPO / "checks/v11_methods/ctc_v2_extended_frozen_protocol.json").read_text())
    ext_specs = {s["surface"]: s for s in ext_prot["surfaces"]}
    frozen_rows = {r["surface"]: r for r in v2_sum["rows"]}
    frozen_rows.update({r["surface"]: r for r in ext_sum["rows"]})

    rows, failures = [], []
    max_anchor_dev = 0.0
    for spec in protocol["surfaces"]:
        name, fam, conv = spec["surface"], spec["family"], spec["convention"]
        if fam == "v1_legacy":
            dev, test = load_v1_legacy(spec)
        elif fam == "etis_tie":
            dev, test = load_etis(spec)
        else:
            dev, test = load_extended(spec, ext_specs)
        nd, nt = len(dev["labels"]), len(test["labels"])
        anch = spec["anchors"]
        if nd != anch["n_dev"] or nt != anch["n_test"]:
            failures.append(f"{name}: n mismatch dev {nd}/{anch['n_dev']} test {nt}/{anch['n_test']}")
        if fam == "etis_tie":
            if nd != etis_gate["n_dev"]:
                failures.append(f"{name}: n_dev != frozen gate_audit {etis_gate['n_dev']}")
        fr = frozen_rows.get(name)
        if fr is not None:
            ft_p = fr.get("t_primary"); ft_f = fr.get("t_fallback")
            ft_q = fr.get("q_v2"); ft_m = fr.get("m_dev", fr.get("m"))
            ft_tr = fr.get("ctc_trusts", fr.get("ctc_v2_trusts"))
            if (ft_p, ft_f, ft_q, ft_m, ft_tr) != (anch["t_primary"], anch["t_fallback"], anch["q_v2"], anch["m"], anch["trusts"]):
                failures.append(f"{name}: protocol anchors disagree with frozen summary row")
        if fam == "etis_tie":
            if (etis_ctc["cnn"]["t"], etis_ctc["ridge"]["t"], etis_ctc["cnn"]["q"], etis_ctc["cnn"]["m"],
                etis_ctc["trusts_primary"]) != (anch["t_primary"], anch["t_fallback"], anch["q_v2"], anch["m"], anch["trusts"]):
                failures.append(f"{name}: protocol anchors disagree with frozen eTIS ctc_audit")

        k = k_rule(nd)
        elite = order_indices(dev["labels"], dev["ids"], conv)[:k]
        m = len(elite)
        q = q_exact(m)
        if q != q_float(m):
            failures.append(f"{name}: integer/float q disagree {q}/{q_float(m)}")
        if q != anch["q_v2"] or m != anch["m"]:
            failures.append(f"{name}: q/m anchor mismatch q {q}/{anch['q_v2']} m {m}/{anch['m']}")

        cert = {}
        for arm in ("primary", "fallback"):
            ranks = ranks_from(dev["scores"][arm], dev["ids"], conv)
            er = np.sort(ranks[elite])
            t_raw = int(er[q - 1]) if q <= m else None
            V = Fraction(t_raw, nd) if t_raw is not None else None
            dev_cov_count = int((er <= t_raw).sum()) if t_raw is not None else m
            dev_cov_frac_count = sum(1 for r in er if Fraction(int(r), nd) <= V) if V is not None else m
            cert[arm] = {"er": er, "t_raw": t_raw, "V": V,
                         "dev_cov_count": dev_cov_count, "dev_cov_frac_count": dev_cov_frac_count}
        tp, tf = cert["primary"]["t_raw"], cert["fallback"]["t_raw"]
        Vp, Vf = cert["primary"]["V"], cert["fallback"]["V"]
        if tp != anch["t_primary"] or tf != anch["t_fallback"]:
            failures.append(f"{name}: raw t anchor mismatch recomputed=({tp},{tf}) frozen=({anch['t_primary']},{anch['t_fallback']})")
        trusts_raw = gate_trusts(tp, tf)
        trusts_frac = gate_trusts(Vp, Vf)
        if trusts_raw != trusts_frac:
            failures.append(f"{name}: MONOTONICITY VIOLATION raw={trusts_raw} frac={trusts_frac}")
        if trusts_raw != anch["trusts"]:
            failures.append(f"{name}: decision anchor mismatch recomputed={trusts_raw} frozen={anch['trusts']}")
        for arm in ("primary", "fallback"):
            c = cert[arm]
            if c["dev_cov_count"] != c["dev_cov_frac_count"]:
                failures.append(f"{name}/{arm}: dev coverage raw/frac identity violated")
            if q <= m and c["dev_cov_count"] != q:
                failures.append(f"{name}/{arm}: dev coverage count != q")

        sel = "primary" if trusts_frac else "fallback"
        t_sel = cert[sel]["t_raw"]
        V_sel = cert[sel]["V"]
        t_deploy = (t_sel * nt + nd - 1) // nd if t_sel is not None else nt
        sel_t_over_nt = (t_sel / nt) if t_sel is not None else None
        if sel_t_over_nt is not None:
            dev_anchor = abs(sel_t_over_nt - anch["selected_t_over_n_test"])
            max_anchor_dev = max(max_anchor_dev, dev_anchor)
            if dev_anchor > protocol["equivalence_gates"]["selected_t_over_n_test_tolerance"]:
                failures.append(f"{name}: selected_t_over_n_test deviation {dev_anchor}")

        k_test = k_rule(nt)
        test_elite = order_indices(test["labels"], test["ids"], conv)[:k_test]
        test_ranks = ranks_from(test["scores"][sel], test["ids"], conv)
        R = test_ranks[test_elite]
        if t_sel is not None:
            raw_hits = int((R <= t_sel).sum())
            frac_hits = int((R * nd <= t_sel * nt).sum())
        else:
            raw_hits = frac_hits = k_test
        ratio = nd / nt
        row = {
            "surface": name, "family": fam, "convention": conv,
            "n_dev": nd, "n_test": nt, "n_dev_over_n_test": ratio,
            "k_dev": k, "m": m, "q_v2": q,
            "t_primary_raw": tp, "t_fallback_raw": tf,
            "V_primary": str(Vp) if Vp is not None else None,
            "V_fallback": str(Vf) if Vf is not None else None,
            "V_primary_float": float(Vp) if Vp is not None else None,
            "V_fallback_float": float(Vf) if Vf is not None else None,
            "decision_v2_1_trusts": bool(trusts_frac),
            "decision_v2_frozen_trusts": bool(anch["trusts"]),
            "decision_agree": bool(trusts_frac == anch["trusts"]),
            "dev_empirical_coverage_raw": cert["primary"]["dev_cov_count"] / m,
            "dev_empirical_coverage_frac": cert["primary"]["dev_cov_frac_count"] / m,
            "dev_empirical_coverage_raw_fallback": cert["fallback"]["dev_cov_count"] / m,
            "dev_empirical_coverage_frac_fallback": cert["fallback"]["dev_cov_frac_count"] / m,
            "nominal_coverage_q_over_m_plus_1": q / (m + 1),
            "selected_arm": sel,
            "selected_t_raw": t_sel,
            "selected_V": str(V_sel) if V_sel is not None else None,
            "deployed_prefix_t": int(t_deploy),
            "deployed_prefix_fraction": t_deploy / nt,
            "selected_t_over_n_test_raw_v2_disclosure": sel_t_over_nt,
            "k_test": k_test,
            "realized_test_elite_coverage_raw": raw_hits / k_test,
            "realized_test_elite_coverage_frac": frac_hits / k_test,
            "realized_test_hits_raw": raw_hits, "realized_test_hits_frac": frac_hits,
            "c0_scale_violation": bool(ratio < 0.9),
            "conservative_side": bool(ratio > 1.1),
            "expected_raw_null_coverage_prop3_1": min(1.0, 0.95 * ratio),
            "certificate_semantics": protocol["certificate_semantics"]["selected_arm"],
            "anchor_pass": True,
        }
        rows.append(row)
        if not REBUILD:
            np.savez(ROOT / "results/ranks" / f"{name}.npz",
                     dev_elite_ranks_primary=cert["primary"]["er"],
                     dev_elite_ranks_fallback=cert["fallback"]["er"],
                     test_elite_ranks_selected=R, n_dev=nd, n_test=nt,
                     t_primary_raw=-1 if tp is None else tp,
                     t_fallback_raw=-1 if tf is None else tf, q=q, m=m)
            dump_json(row, ROOT / "results" / f"{name}.json")
        print(json.dumps({name: {"t_p": tp, "t_f": tf, "V_p": row["V_primary"], "V_f": row["V_fallback"],
                                 "trusts": row["decision_v2_1_trusts"], "agree": row["decision_agree"],
                                 "dev_cov": row["dev_empirical_coverage_frac"],
                                 "prefix": row["deployed_prefix_t"],
                                 "test_cov_raw": row["realized_test_elite_coverage_raw"],
                                 "test_cov_frac": row["realized_test_elite_coverage_frac"],
                                 "c0": row["c0_scale_violation"]}}, indent=1), flush=True)

    if failures:
        dump_json({"failures": failures, "rows": rows}, ROOT / "results/equivalence_failures.json")
        raise RuntimeError("equivalence gates failed; v2.1 summary NOT written: " + "; ".join(failures))

    manifest_after = input_hashes()
    if manifest_after != manifest_before:
        raise RuntimeError("frozen input manifest changed during computation")
    if not REBUILD:
        dump_json(manifest_after, ROOT / "input_manifest_after.json")

    by = {r["surface"]: r for r in rows}
    mc17 = protocol["mc17_subset"]
    c0_faces = [r["surface"] for r in rows if r["c0_scale_violation"]]
    p3_pairs = {s: {"raw": by[s]["realized_test_elite_coverage_raw"],
                    "frac": by[s]["realized_test_elite_coverage_frac"],
                    "frac_ge_raw": bool(by[s]["realized_test_elite_coverage_frac"] >= by[s]["realized_test_elite_coverage_raw"])}
                for s in c0_faces}
    summary = {
        "analysis_id": "paper1_ctc_gate_v2_1",
        "protocol_sha256": digest, "script_sha256": sha256(Path(__file__)),
        "alpha_total": 0.1, "alpha_per_arm": ALPHA_PER_ARM,
        "null_encodes": "t=null / V=null means +inf (cap regime, arm untrusted)",
        "n_rows": len(rows),
        "rows": rows,
        "decision_agreement_count": sum(r["decision_agree"] for r in rows),
        "mc17_decision_agreement_count": sum(by[s]["decision_agree"] for s in mc17),
        "trusts_count": sum(r["decision_v2_1_trusts"] for r in rows),
        "c0_scale_violation_surfaces": c0_faces,
        "conservative_side_surfaces": [r["surface"] for r in rows if r["conservative_side"]],
        "dev_coverage_identity_all": all(r["dev_empirical_coverage_raw"] == r["dev_empirical_coverage_frac"] for r in rows),
        "dev_empirical_coverage_range": [min(r["dev_empirical_coverage_frac"] for r in rows),
                                         max(r["dev_empirical_coverage_frac"] for r in rows)],
        "predictions": {
            "P1_monotonicity": {"predicted": True, "observed": all(r["decision_agree"] for r in rows),
                                "confirmed": all(r["decision_agree"] for r in rows)},
            "P2_dev_coverage_identity": {"predicted": True, "observed": all(r["dev_empirical_coverage_raw"] == r["dev_empirical_coverage_frac"] for r in rows),
                                         "confirmed": all(r["dev_empirical_coverage_raw"] == r["dev_empirical_coverage_frac"] for r in rows)},
            "P3_realized_test_direction": {"predicted": "frac >= raw on C0 faces (descriptive)",
                                           "observed": p3_pairs,
                                           "confirmed": all(v["frac_ge_raw"] for v in p3_pairs.values())},
        },
        "equivalence": {"all_pass": True, "max_selected_t_over_n_test_deviation": max_anchor_dev},
        "certificate_semantics": protocol["certificate_semantics"],
        "disclosures": protocol["disclosures"],
        "mc_cross": "see results/round3_results.json (independent-stream MC, predictions MC1-MC4)",
    }
    dump_json(summary, summary_path)
    print(json.dumps({"decision_agreement": summary["decision_agreement_count"],
                      "mc17_agreement": summary["mc17_decision_agreement_count"],
                      "trusts": summary["trusts_count"], "c0_faces": c0_faces,
                      "dev_cov_range": summary["dev_empirical_coverage_range"],
                      "max_anchor_dev": max_anchor_dev, "n": len(rows)}, indent=1))


if __name__ == "__main__":
    sys.exit(main())