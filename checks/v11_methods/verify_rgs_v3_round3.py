#!/usr/bin/env python3
"""Round-3 delivery-consistency verification of RGS v3 (local macOS, small arrays only).

Recomputes CI/p from saved per-replicate bootstrap arrays via an independent
manual linear-interpolation quantile path; re-applies the gate rule from saved
frames (third independent tie-neutral implementation); cross-checks the delivery
table against per-surface JSON, gate audit and frozen v1/v2/ESM summaries;
re-applies success rules and predictions; checks hashes and manifest invariance.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

STAGE = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".pool_staging/rgs_v3_staging")
TEAMS_REL = "paper1_rgs_v3"
V1_SEEDS = list(range(20261129, 20261329))
ESM_SEEDS = list(range(20261130, 20261330))
THRESHOLD = 0.5
CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "passed": bool(ok), "detail": detail})
    if not ok:
        print(f"FAIL {name}: {detail}", flush=True)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pct_linear(sorted_vals, q):
    """Independent percentile: linear interpolation on sorted array (no np.percentile)."""
    n = len(sorted_vals)
    pos = q * (n - 1)
    lo = int(np.floor(pos))
    hi = min(lo + 1, n - 1)
    frac = pos - lo
    return float(sorted_vals[lo] * (1 - frac) + sorted_vals[hi] * frac)


def ci_p_from_boot(boot_a, boot_b, reg_a, reg_b, B):
    dist = np.sort(boot_b - boot_a)
    ci = [pct_linear(dist, 0.025), pct_linear(dist, 0.975)]
    delta = float(np.mean(reg_b) - np.mean(reg_a))
    n_ge = int(np.count_nonzero(dist >= 0))
    n_le = int(np.count_nonzero(dist <= 0))
    p = min(1.0, 2 * min((n_ge + 1) / (B + 1), (n_le + 1) / (B + 1)))
    return delta, ci, p


def deg_third(scores):
    s9 = np.round(scores, 9)
    srt = np.sort(s9)
    boundaries = np.flatnonzero(np.diff(srt) != 0) + 1
    groups = np.split(srt, boundaries)
    sizes = [len(g) for g in groups]
    n = len(scores)
    return {"n_unique9": len(groups), "max_tie_group9": max(sizes),
            "max_tie_frac9": max(sizes) / n, "degenerate": max(sizes) / n >= THRESHOLD}


def tn_third(labels, scores, ids, origin):
    """Third implementation: explicit row walk with running group detection."""
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    if origin == "esm":
        tt = set(sorted(range(n), key=lambda i: (-labels[i], ids[i], i))[:k])
    else:
        tt = set(np.argsort(-labels, kind="stable")[:k].tolist())
    s9 = np.round(scores, 9)
    order = np.argsort(-s9, kind="stable")
    rem = k
    acc = 0.0
    i = 0
    while i < n and rem > 0:
        j = i
        while j < n and s9[order[j]] == s9[order[i]]:
            j += 1
        grp = order[i:j]
        t = sum(1 for x in grp if int(x) in tt)
        g = j - i
        if g <= rem:
            acc += t
            rem -= g
        else:
            acc += rem * t / g
            rem = 0
        i = j
    return acc / k


def main():
    proto = STAGE / "protocol/rgs_v3_frozen_protocol.json"
    digest = sha256(proto)
    check("protocol_hash", digest == (STAGE / "protocol/protocol_sha256.txt").read_text().strip())
    audit = json.loads((STAGE / "audit/gate_audit.json").read_text())
    summary = json.loads((STAGE / "results/summary.json").read_text())
    table = pd.read_csv(STAGE / "results/summary_table.tsv", sep="\t")
    check("summary_protocol_hash", summary["protocol_sha256"] == digest)
    rows = summary["rows"]
    check("table_rows", len(table) == len(rows) == 14)
    frozen_v1 = json.loads((STAGE / "frozen_refs/v1_summary.json").read_text())["surfaces"]
    frozen_v2 = {n: json.loads((STAGE / f"frozen_refs/v2_{n}.json").read_text())
                 for n in ["gse304851_gck", "scenario_gb1", "scenario_gfp", "scenario_aav9", "cao_pc3_upgrade"]}
    frozen_esm = {k: json.loads((STAGE / f"frozen_refs/esm_{k}_summary.json").read_text()) for k in ["gba1", "rad51d"]}

    for row in rows:
        name = row["surface"]
        r = json.loads((STAGE / f"results/{name}.json").read_text())
        g = audit["surfaces"][name]
        check(f"{name}:result_protocol_hash", r["protocol_sha256"] == digest)
        # table vs json vs audit consistency
        trow = table.loc[table["surface"] == name].iloc[0]
        check(f"{name}:table_trusts", bool(trow["v3_trusts"]) == g["gate_v3_trusts"] == row["v3_trusts"])
        check(f"{name}:table_frozen", bool(trow["frozen_trusts"]) == g["frozen_gate_trusts"])
        c = r["contrasts"]["rgs_v3_minus_random"]
        check(f"{name}:table_rel", abs(trow["rgs_v3_rel_pct"] - r["arms"]["rgs_v3"]["relative_regret_reduction_pct"]) < 1e-9)
        check(f"{name}:table_p", abs(trow["rgs_v3_p"] - c["p"]) < 1e-12)
        check(f"{name}:row_delta", abs(row["rgs_v3_delta"] - c["delta"]) < 1e-12)
        # independent CI/p from saved bootstrap arrays
        z = np.load(STAGE / f"results/boot/{name}.npz")
        B = r["bootstrap_replicates"]
        trusts = g["gate_v3_trusts"]
        reg_rgs = z["reg_proxy"] if trusts else z["reg_fallback"]
        boot_rgs = z["boot_proxy"] if trusts else z["boot_fallback"]
        delta, ci, p = ci_p_from_boot(z["boot_random"], boot_rgs, z["reg_random"], reg_rgs, B)
        check(f"{name}:boot_delta", abs(delta - c["delta"]) < 1e-9, f"{delta} vs {c['delta']}")
        check(f"{name}:boot_ci", max(abs(a - b) for a, b in zip(ci, c["ci95"])) < 1e-9, f"{ci} vs {c['ci95']}")
        check(f"{name}:boot_p", abs(p - c["p"]) < 1e-12, f"{p} vs {c['p']}")
        sig = bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)
        check(f"{name}:boot_sig", sig == c["significant"] == row["significant_benefit"])
        # arm means from per-seed regrets
        for arm, rk in (("blind_proxy", "reg_proxy"), ("fallback", "reg_fallback"), ("random", "reg_random")):
            check(f"{name}:arm_mean:{arm}", abs(float(z[rk].mean()) - r["arms"][arm]["mean_regret"]) < 1e-12)
        # gate rule re-application from frames (third implementation)
        fr = np.load(STAGE / f"results/frames/{name}.npz", allow_pickle=True)
        origin = str(fr["origin"])
        dl, dp, df = fr["dev_label"], fr["dev_primary"], fr["dev_fallback"]
        dids = fr["dev_id"].tolist()
        dgp, dgf = deg_third(dp), deg_third(df)
        check(f"{name}:deg_p", dgp["degenerate"] == g["degeneracy_primary"]["degenerate"]
              and dgp["max_tie_group9"] == g["degeneracy_primary"]["max_tie_group9"])
        check(f"{name}:deg_f", dgf["degenerate"] == g["degeneracy_fallback"]["degenerate"]
              and dgf["max_tie_group9"] == g["degeneracy_fallback"]["max_tie_group9"])
        tnp, tnf = tn_third(dl, dp, dids, origin), tn_third(dl, df, dids, origin)
        check(f"{name}:tn_p", abs(tnp - g["tie_neutral_recall_primary"]) < 1e-12)
        check(f"{name}:tn_f", abs(tnf - g["tie_neutral_recall_fallback"]) < 1e-12)
        if dgp["degenerate"] and dgf["degenerate"]:
            trusts_re = False
        else:
            rp = tnp if dgp["degenerate"] else g["frozen_recall_primary"]
            rf = tnf if dgf["degenerate"] else g["frozen_recall_fallback"]
            trusts_re = bool(rp > rf and g["dev_regret_primary"] < g["dev_regret_fallback"])
        check(f"{name}:gate_reapply", trusts_re == g["gate_v3_trusts"])
        # frozen-reference consistency when decision unchanged and selection identity holds
        ident = r["tie_robust_selection_identity_vs_frozen"]
        if not g["decision_changed"] and all(ident.values()):
            if origin == "v1":
                fc = frozen_v1[name]["contrasts"]["rgs_minus_random"]
            elif origin == "v2":
                fc = frozen_v2[name]["contrasts"]["rgs_minus_random"]
            else:
                fc = frozen_esm["gba1" if name == "gba1_esm" else "rad51d"]["contrasts"]["rgs_minus_random"]
            check(f"{name}:frozen_delta_match", abs(c["delta"] - fc["delta"]) < 1e-9,
                  f"{c['delta']} vs {fc['delta']}")
            check(f"{name}:frozen_p_match", abs(c["p"] - fc["p"]) < 1e-12)
        # perturbation record
        pert = r["perturbation_1e-10"]
        if pert["mode"] == "selection_invariance_certificate":
            check(f"{name}:perturb_cert", pert["min_nonzero_raw_gap"] > 2e-10)
        else:
            zp = np.load(STAGE / f"results/boot/{name}_perturb.npz")
            dj, cij, pj = ci_p_from_boot(z["boot_random"], zp["boot_j"], z["reg_random"], zp["reg_j"], B)
            cj = pert["rgs_v3_perturbed_minus_random"]
            check(f"{name}:perturb_delta", abs(dj - cj["delta"]) < 1e-9)
            check(f"{name}:perturb_p", abs(pj - cj["p"]) < 1e-12)
        print(f"[round3] {name} checked", flush=True)

    # success rules and predictions re-applied
    s1 = next(r for r in rows if r["surface"] == "rad51d_esm")
    check("S1", summary["S1_rad51d_flip_and_significant"] == bool(s1["v3_trusts"] and s1["significant_benefit"]))
    nondeg = [r for r in rows if not r["deg_primary"] and not r["deg_fallback"]]
    cnt = sum(r["frozen_trusts"] == r["v3_trusts"] for r in nondeg)
    check("S2", summary["S2_nondeg_consistent_count"] == cnt and summary["S2_met"] == (cnt >= 6))
    cnt3 = sum(r["significant_benefit"] and r["selected_better_arm"] for r in rows)
    check("S3", summary["S3_significant_and_better_count"] == cnt3 and summary["S3_met"] == (cnt3 >= 7))
    check("success_flag", summary["all_success_rules_met"] == (s1["v3_trusts"] and s1["significant_benefit"]
                                                              and cnt >= 6 and cnt3 >= 7))
    # manifests
    man = json.loads((STAGE / "results/input_manifest.json").read_text())
    after = json.loads((STAGE / "results/input_manifest_after_frames.json").read_text())
    check("manifest_invariant", man == after)
    r2 = json.loads((STAGE / "verification/round2_results.json").read_text())
    check("round2_passed", r2["passed"] is True)
    n_fail = sum(not c["passed"] for c in CHECKS)
    out = {"round": 3, "n_checks": len(CHECKS), "n_failed": n_fail, "passed": n_fail == 0, "checks": CHECKS}
    (STAGE / "verification").mkdir(parents=True, exist_ok=True)
    (STAGE / "verification/round3_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({"n_checks": len(CHECKS), "n_failed": n_fail, "passed": n_fail == 0}, indent=1))
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())