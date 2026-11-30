#!/usr/bin/env python3
"""Round-3 delivery-consistency verification of RGS v3.1 (local macOS, small arrays).

Usage: python3 verify_rgs_v3_1_round3.py <staging_v31> <staging_v30>
Recomputes CI/p from saved bootstrap arrays via an independent manual quantile;
re-applies the v3.1 gate rule from frames (third degeneracy implementation);
cross-checks delivery table vs per-surface JSON vs gate audit vs frozen refs;
re-applies success rules and predictions; checks freeze_history hash chain.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

S31 = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".pool_staging/rgs_v31_staging")
S30 = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(".pool_staging/rgs_v3_staging")
OLD14 = ["defined_tcell_r1", "defined_tcell_r2", "n50_hek293t_r1", "defined_hepg2_r1",
         "cao_pc3", "gse349290", "ogden", "gse304851_gck", "scenario_gb1", "scenario_gfp",
         "scenario_aav9", "cao_pc3_upgrade", "gba1_esm", "rad51d_esm"]
NEW2 = ["gck_missense_esm", "rbm20_splice_esm"]
THRESHOLD = 0.5
CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "passed": bool(ok), "detail": detail})
    if not ok:
        print(f"FAIL {name}: {detail}", flush=True)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pct_linear(sv, q):
    n = len(sv)
    pos = q * (n - 1)
    lo = int(np.floor(pos))
    hi = min(lo + 1, n - 1)
    f = pos - lo
    return float(sv[lo] * (1 - f) + sv[hi] * f)


def ci_p(boot_a, boot_b, reg_a, reg_b, B):
    dist = np.sort(boot_b - boot_a)
    ci = [pct_linear(dist, 0.025), pct_linear(dist, 0.975)]
    delta = float(np.mean(reg_b) - np.mean(reg_a))
    p = min(1.0, 2 * min(((dist >= 0).sum() + 1) / (B + 1), ((dist <= 0).sum() + 1) / (B + 1)))
    return delta, ci, p


def deg_third(scores):
    s9 = np.round(scores, 9)
    srt = np.sort(s9)
    groups = np.split(srt, np.flatnonzero(np.diff(srt) != 0) + 1)
    sizes = [len(g) for g in groups]
    n = len(scores)
    return {"n_unique9": len(groups), "max_tie_group9": max(sizes),
            "max_tie_frac9": max(sizes) / n, "degenerate": max(sizes) / n >= THRESHOLD}


def frame_path(name):
    return (S31 / f"results/frames/{name}.npz") if name in NEW2 else (S30 / f"results/frames/{name}.npz")


def boot_path(name, suffix=""):
    base = S31 if name in NEW2 else S30
    return base / f"results/boot/{name}{suffix}.npz"


def main():
    digest = sha256(S31 / "protocol/rgs_v3_1_frozen_protocol.json")
    check("protocol_hash", digest == (S31 / "protocol/protocol_sha256.txt").read_text().strip())
    proto = json.loads((S31 / "protocol/rgs_v3_1_frozen_protocol.json").read_text())
    check("freeze_history_v30", proto["freeze_history"][0]["sha256"] == sha256(S31 / "protocol/rgs_v3_frozen_protocol.json"))
    audit = json.loads((S31 / "audit/gate_audit.json").read_text())["surfaces"]
    summary = json.loads((S31 / "results/summary.json").read_text())
    table = pd.read_csv(S31 / "results/summary_table.tsv", sep="\t")
    rows = summary["rows"]
    check("table_rows", len(table) == len(rows) == 16)
    check("summary_hash", summary["protocol_sha256"] == digest)
    frozen_v1 = json.loads((S30 / "frozen_refs/v1_summary.json").read_text())["surfaces"]
    frozen_v2 = {n: json.loads((S30 / f"frozen_refs/v2_{n}.json").read_text())
                 for n in ["gse304851_gck", "scenario_gb1", "scenario_gfp", "scenario_aav9", "cao_pc3_upgrade"]}
    frozen_esm = {k: json.loads((S30 / f"frozen_refs/esm_{k}_summary.json").read_text()) for k in ["gba1", "rad51d"]}
    v30sum = {r["surface"]: r for r in json.loads((S30 / "results/summary.json").read_text())["rows"]}

    for row in rows:
        name = row["surface"]
        r = json.loads((S31 / f"results/{name}.json").read_text())
        g = audit[name]
        check(f"{name}:result_hash", r["protocol_sha256"] == digest)
        trow = table.loc[table["surface"] == name].iloc[0]
        check(f"{name}:table_trusts", bool(trow["v31_trusts"]) == g["gate_v31_trusts"] == row["v31_trusts"])
        c = r["contrasts"]["rgs_v31_minus_random"]
        check(f"{name}:table_rel", abs(trow["rgs_v31_rel_pct"] - r["arms"]["rgs_v31"]["relative_regret_reduction_pct"]) < 1e-9)
        check(f"{name}:table_p", abs(trow["rgs_v31_p"] - c["p"]) < 1e-12)
        z = np.load(boot_path(name))
        B = r["bootstrap_replicates"]
        trusts = g["gate_v31_trusts"]
        reg = z["reg_proxy"] if trusts else z["reg_fallback"]
        bt = z["boot_proxy"] if trusts else z["boot_fallback"]
        delta, ci, p = ci_p(z["boot_random"], bt, z["reg_random"], reg, B)
        check(f"{name}:boot_delta", abs(delta - c["delta"]) < 1e-9)
        check(f"{name}:boot_ci", max(abs(a - b) for a, b in zip(ci, c["ci95"])) < 1e-9)
        check(f"{name}:boot_p", abs(p - c["p"]) < 1e-12)
        sig = bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)
        check(f"{name}:boot_sig", sig == c["significant"] == row["significant_benefit"])
        # gate rule re-application (third degeneracy implementation)
        fr = np.load(frame_path(name), allow_pickle=True)
        dp, df = deg_third(fr["dev_primary"]), deg_third(fr["dev_fallback"])
        check(f"{name}:deg_p", dp["degenerate"] == g["degeneracy_primary"]["degenerate"]
              and dp["max_tie_group9"] == g["degeneracy_primary"]["max_tie_group9"])
        check(f"{name}:deg_f", df["degenerate"] == g["degeneracy_fallback"]["degenerate"]
              and df["max_tie_group9"] == g["degeneracy_fallback"]["max_tie_group9"])
        if dp["degenerate"] and df["degenerate"]:
            t = False
        elif dp["degenerate"]:
            t = False
        elif df["degenerate"]:
            t = True
        else:
            t = g["frozen_gate_trusts"]
        check(f"{name}:gate_reapply", t == g["gate_v31_trusts"])
        # frozen-reference cross-check (frozen arm, unchanged caliber surfaces)
        if name in OLD14 and name != "gse304851_gck":
            cf = r["contrasts"]["rgs_frozen_minus_random"]
            if name in frozen_v1:
                ref = frozen_v1[name]["contrasts"]["rgs_minus_random"]
            elif name in frozen_v2:
                ref = frozen_v2[name]["contrasts"]["rgs_minus_random"]
            else:
                ref = frozen_esm["gba1" if name == "gba1_esm" else "rad51d"]["contrasts"]["rgs_minus_random"]
            check(f"{name}:frozen_delta", abs(cf["delta"] - ref["delta"]) < 1e-9, f"{cf['delta']} vs {ref['delta']}")
            check(f"{name}:frozen_p", abs(cf["p"] - ref["p"]) < 1e-12)
        # v3.0 control cross-check for old surfaces
        if name in OLD14:
            check(f"{name}:v30_row_rel", abs(v30sum[name]["rgs_v3_rel_pct"]
                  - json.loads((S30 / f"results/{name}.json").read_text())["arms"]["rgs_v3"]["relative_regret_reduction_pct"]) < 1e-12)
        # perturbation
        pert = r["perturbation_1e-10"]
        if pert["mode"] == "selection_invariance_certificate":
            check(f"{name}:perturb_cert", pert["min_nonzero_raw_gap"] > 2e-10)
        else:
            zp = np.load(boot_path(name, "_perturb"))
            dj, cij, pj = ci_p(z["boot_random"], zp["boot_j"], z["reg_random"], zp["reg_j"], B)
            cj = pert["rgs_v31_perturbed_minus_random"]
            check(f"{name}:perturb_delta", abs(dj - cj["delta"]) < 1e-9)
            check(f"{name}:perturb_p", abs(pj - cj["p"]) < 1e-12)
        print(f"[round3] {name} checked", flush=True)

    by = {r["surface"]: r for r in rows}
    s1 = bool(by["rad51d_esm"]["v31_trusts"] and by["rad51d_esm"]["significant_benefit"])
    nondeg = [r for r in rows if not r["deg_primary"] and not r["deg_fallback"]]
    s2c = sum(r["frozen_trusts"] == r["v31_trusts"] for r in nondeg)
    s3c = sum(r["significant_benefit"] and r["selected_better_arm"] for r in rows)
    check("S1", summary["S1_rad51d_flip_and_significant"] == s1)
    check("S2", summary["S2_nondeg_consistent_count"] == s2c and summary["S2_met"] == (s2c >= 6))
    check("S3", summary["S3_significant_and_better_count"] == s3c and summary["S3_met"] == (s3c >= 7))
    check("success_flag", summary["all_success_rules_met"] == (s1 and s2c >= 6 and s3c >= 7))
    preds = summary["predictions"]
    check("P4_rbm20_null", preds["P4_rbm20_trust_nonsignificant"] == bool(by["rbm20_splice_esm"]["v31_trusts"]
          and not by["rbm20_splice_esm"]["significant_benefit"]))
    check("P6_gfp", preds["P6_gfp_trust_restored"] == by["scenario_gfp"]["v31_trusts"])
    check("P7_gse", preds["P7_gse304851_fallback"] == (not by["gse304851_gck"]["v31_trusts"]))
    man = json.loads((S31 / "results/input_manifest.json").read_text())
    after = json.loads((S31 / "results/input_manifest_after_frames.json").read_text())
    check("manifest_invariant", man == after)
    r2 = json.loads((S31 / "verification/round2_results.json").read_text())
    check("round2_passed", r2["passed"] is True)
    n_fail = sum(not c["passed"] for c in CHECKS)
    out = {"round": 3, "version": "v3.1", "n_checks": len(CHECKS), "n_failed": n_fail,
           "passed": n_fail == 0, "checks": CHECKS}
    (S31 / "verification").mkdir(parents=True, exist_ok=True)
    (S31 / "verification/round3_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({"n_checks": len(CHECKS), "n_failed": n_fail, "passed": n_fail == 0}, indent=1))
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())