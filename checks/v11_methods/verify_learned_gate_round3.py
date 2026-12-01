#!/usr/bin/env python3
"""Round-3 verification of the learned-gate ablation: deterministic re-run +
cross-artifact checks (frozen headline anchors, CTC decisions re-read, base rates,
dev-only feature assertion, manifest/protocol guards)."""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_learned_gate_v1"
import run_learned_gate as M

checks, failures = [], []


def check(name, ok, detail=""):
    checks.append(name)
    if not ok:
        failures.append({"check": name, "detail": str(detail)})


def main():
    M.assert_protocol()
    table = M.build_table()
    delivered_fl = json.loads((ROOT / "results/features_labels.json").read_text())
    check("features_labels_deterministic", table == delivered_fl["table"])
    X = np.asarray([r["features"] for r in table])
    y = np.asarray([int(r["better_primary"]) for r in table])
    n = len(table)
    perfold = json.loads((ROOT / "results/per_fold.json").read_text())
    summ = json.loads((ROOT / "results/summary.json").read_text())
    rerun = []
    for i in range(n):
        tr = np.asarray([j for j in range(n) if j != i])
        inner = []
        for C in M.C_GRID:
            ok = 0
            for k in range(len(tr)):
                tr2 = np.delete(tr, k)
                p = M._fit_predict(X[tr2], y[tr2], X[tr[k]:tr[k] + 1], C)
                ok += int((p >= 0.5) == bool(y[tr[k]]))
            inner.append({"C": C, "inner_correct": ok})
        best = max(inner, key=lambda d: (d["inner_correct"], -d["C"]))
        p = M._fit_predict(X[tr], y[tr], X[i:i + 1], best["C"])
        trusts = bool(p >= 0.5)
        r = table[i]
        ok = (trusts == r["better_primary"])
        sig = r["sig_primary"] if trusts else r["sig_fallback"]
        rerun.append({"surface": r["surface"], "C_chosen": best["C"], "inner_cv": inner,
                      "p_trust_primary": p, "margin": abs(p - 0.5), "learned_trusts": trusts,
                      "better_primary": r["better_primary"], "correct": bool(ok),
                      "significant_and_correct": bool(ok and sig),
                      "rule_v31_trusts": r["rule_v31_trusts"], "ctc_v2_trusts": r["ctc_v2_trusts"],
                      "n_dev_clusters": r["n_dev_clusters"], "artifact_flag": r["artifact_flag"]})
    check("per_fold_byte_equal", rerun == perfold)
    # cross-artifact: CTC decisions re-read independently from frozen summaries
    ctc7 = {r["surface"]: bool(r["ctc_trusts"]) for r in
            json.loads((TEAMS / "paper1_ctc_gate_v2/results/summary.json").read_text())["rows"]}
    ctc11 = {r["surface"]: bool(r["ctc_v2_trusts"]) for r in
             json.loads((TEAMS / "paper1_ctc_v2_extended/results/summary.json").read_text())["rows"]}
    ext_map = {"gck_missense_esm": "gck_missense_A", "rbm20_splice_esm": "rbm20_splice"}
    for r in table:
        if r["surface"] == "etis_tie":
            continue
        key = ext_map.get(r["surface"], r["surface"])
        v = ctc7[key] if key in ctc7 else ctc11[key]
        check(f"ctc_decision[{r['surface']}]", v == r["ctc_v2_trusts"])
    rc, rsc = M.decision_metrics(table, "rule_v31_trusts")
    cc, csc = M.decision_metrics(table, "ctc_v2_trusts")
    lc = sum(f["correct"] for f in rerun)
    lsc = sum(f["significant_and_correct"] for f in rerun)
    check("counts_match_summary", (lc, lsc, rc, rsc, cc, csc) == (
        summ["counts"]["learned_loo"]["correct"], summ["counts"]["learned_loo"]["significant_and_correct"],
        summ["counts"]["rule_v31"]["correct"], summ["counts"]["rule_v31"]["significant_and_correct"],
        summ["counts"]["ctc_v2"]["correct"], summ["counts"]["ctc_v2"]["significant_and_correct"]))
    check("headline_anchor", (rc, rsc) == (11, 10))
    # dev-only assertion: features reconstructible from dev-side audit fields alone
    audit = json.loads((TEAMS / "paper1_rgs_v3/v3_1/audit/gate_audit.json").read_text())["surfaces"]
    for r in table:
        if r["surface"] == "etis_tie":
            continue
        g = audit[r["surface"]]
        check(f"dev_only[{r['surface']}]",
              abs(r["features"][0] - (g["frozen_recall_primary"] - g["frozen_recall_fallback"])) < 1e-15
              and abs(r["features"][1] - (g["dev_regret_fallback"] - g["dev_regret_primary"])) < 1e-15)
    at = sum(r["better_primary"] for r in table)
    check("baserate_always_trust_12", at == 12, at)
    check("baserate_always_fallback_5", n - at == 5)
    # learned gate collapses to near-base-rate: count trusts
    trusts_n = sum(f["learned_trusts"] for f in rerun)
    check("learned_trusts_16_of_17", trusts_n == 16, trusts_n)
    man = json.loads((ROOT / "input_manifest.json").read_text())
    drift = [p for p, h in man.items() if M.sha256(p) != h]
    check("manifest_no_drift", not drift, drift)
    out = {"round": 3, "n_checks": len(checks), "n_fail": len(failures), "failures": failures,
           "learned_trust_count": trusts_n,
           "interpretation_guard": "learned advantage over rule comes from flipping conservative rejections (gse304851_gck P7, scenario_gb1, gse349290) and losing n50_hek293t_r1 correct rejection; see per-fold table"}
    (ROOT / "results/round3_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: out[k] for k in ("n_checks", "n_fail", "learned_trust_count")}))
    if failures:
        print(json.dumps(failures[:10], indent=1))


if __name__ == "__main__":
    main()