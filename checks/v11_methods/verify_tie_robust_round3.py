#!/usr/bin/env python3
"""Round-3 LOCAL independent verification of paper1_tie_robust_audit_v1 (macOS).

Small-array compute only (no large matmul). Recomputes, from the saved per-replicate bootstrap
arrays and per-seed regrets:
  - CI95 (via np.quantile method='linear', an independent API path) and two-sided sign p,
  - delta / relative reduction arithmetic, baseline vs frozen v1 summaries,
  - degeneracy metrics and deterministic jitter columns from the saved frames,
  - verdict / gate-verdict decision-rule application,
  - protocol hash, input-manifest invariance, round-2 PASS, downloaded-file hashes.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE / "round3_data"
CHECKS = []


def check(name, ok, detail=None):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": detail})
    print(("PASS " if ok else "FAIL ") + name + ("" if detail is None else f" | {detail}"), flush=True)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def ci95(dist):
    return [float(x) for x in np.quantile(dist, [0.025, 0.975], method="linear")]


def sign_p(dist):
    n = len(dist)
    return float(min(1.0, 2 * min((int((dist >= 0).sum()) + 1) / (n + 1),
                                  (int((dist <= 0).sum()) + 1) / (n + 1))))


def jitter(ids, eps):
    return np.array([eps * ((int(hashlib.sha256(("tieaudit-perturb:" + str(i)).encode()).hexdigest()[:16], 16)
                             / 2 ** 64) - 0.5) for i in ids], dtype=np.float64)


def deg(scores):
    scores = np.asarray(scores, dtype=np.float64)
    vals, counts = np.unique(scores, return_counts=True)
    gaps = np.diff(vals)
    return {"n": len(scores), "n_unique_raw": int(len(vals)),
            "n_unique_round9": int(len(np.unique(np.round(scores, 9)))),
            "n_unique_round6": int(len(np.unique(np.round(scores, 6)))),
            "largest_exact_tie_group": int(counts.max()),
            "frac_rows_in_ties": float(counts[counts > 1].sum() / len(scores)),
            "min_nonzero_gap": float(gaps.min()) if len(gaps) else None,
            "n_adjacent_gaps_lt_1e-10": int((gaps < 1e-10).sum()),
            "score_min": float(scores.min()), "score_max": float(scores.max()),
            "score_std": float(scores.std())}


def main():
    proto = DATA / "tie_robust_audit_frozen_protocol.json"
    recorded = (DATA / "protocol_sha256.txt").read_text().strip()
    check("protocol_hash", sha256(proto) == recorded, recorded)
    before = json.loads((DATA / "input_manifest.json").read_text())
    after = json.loads((DATA / "input_manifest_after.json").read_text())
    check("v1_inputs_unchanged_during_round1", before == after, f"{len(before)} files")
    r2 = json.loads((DATA / "round2_results.json").read_text())
    check("round2_pass", r2["status"] == "PASS" and r2["n_fail"] == 0, f"{r2['n_checks']} checks")

    ms_frozen = json.loads((DATA / "ms_summary.json").read_text())["surfaces"]
    gse_frozen = json.loads((DATA / "gse_summary.json").read_text())
    summary = json.loads((DATA / "summary.json").read_text())

    for name in ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden", "gse304851"]:
        audit = json.loads((DATA / f"{name}_audit.json").read_text())
        z = np.load(DATA / f"{name}_boot.npz")
        tf = pd.read_csv(DATA / f"{name}_test_frame.tsv.gz", sep="\t", float_precision="round_trip")
        is_gse = name == "gse304851"
        rand_key = "boot_random" if not is_gse else None
        if not is_gse:
            rand_point = float(z["test_regret_random"].mean())
            check(f"{name}.random_point_vs_frozen", rand_point == ms_frozen[name]["arms"]["random"]["mean_regret"])
        else:
            rand_point = audit["random_regret_mean"]
            check(f"{name}.random_point_vs_frozen", rand_point == gse_frozen["random_regret_mean"])
        for vn, vs in audit["variants"].items():
            boot = z[f"boot_{vn}"]
            dist = boot if is_gse else boot - z["boot_random"]
            ci = ci95(dist)
            p = sign_p(dist)
            check(f"{name}.{vn}.ci_p", ci == vs["ci95"] and p == vs["p"],
                  None if (ci == vs["ci95"] and p == vs["p"]) else json.dumps({"ci": ci, "p": p}))
            if is_gse:
                point = float(z[f"per_seed_{vn}"].mean())
                check(f"{name}.{vn}.point", point == vs["proxy_minus_random"])
                rel = 100.0 * (-point) / rand_point
                sig = bool(ci[1] < 0 and p < 0.05)
                check(f"{name}.{vn}.rel_sig", rel == vs["relative_regret_reduction_pct"]
                      and sig == vs["significant_benefit"])
            else:
                point = float(z[f"test_regret_{vn}"].mean())
                delta = float(point - rand_point)
                rel = 100.0 * (rand_point - point) / rand_point
                sig = bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)
                check(f"{name}.{vn}.delta_rel_sig", delta == vs["delta"]
                      and rel == vs["relative_regret_reduction_pct"] and sig == vs["significant"])
            if vn == "baseline":
                if is_gse:
                    fz = gse_frozen
                    ok = (vs["proxy_minus_random"] == fz["proxy_minus_random"] and ci == fz["ci95"]
                          and p == fz["p_two_sided_sign"])
                else:
                    fz = ms_frozen[name]["contrasts"]["rgs_minus_random"]
                    ok = vs["delta"] == fz["delta"] and ci == fz["ci95"] and p == fz["p"]
                check(f"{name}.baseline_vs_frozen_v1", ok)
        # degeneracy + jitter from frames
        if is_gse:
            check(f"{name}.deg_test", deg(tf["ridge"].to_numpy()) == audit["degeneracy"]["test"]["ridge"])
            j10 = jitter(tf["id"].tolist(), 1e-10)
            j12 = jitter(tf["id"].tolist(), 1e-12)
            check(f"{name}.jitter_cols", np.array_equal(tf["ridge_perturb10"].to_numpy(), tf["ridge"].to_numpy() + j10)
                  and np.array_equal(tf["ridge_perturb12"].to_numpy(), tf["ridge"].to_numpy() + j12))
        else:
            check(f"{name}.deg_test_proxy", deg(tf["proxy"].to_numpy()) == audit["degeneracy"]["test"]["proxy"])
            check(f"{name}.deg_test_ridge", deg(tf["ridge"].to_numpy()) == audit["degeneracy"]["test"]["ridge"])
            j10 = jitter(tf["id"].tolist(), 1e-10)
            j12 = jitter(tf["id"].tolist(), 1e-12)
            check(f"{name}.jitter_cols",
                  np.array_equal(tf["proxy_perturb10"].to_numpy(), tf["proxy"].to_numpy() + j10)
                  and np.array_equal(tf["ridge_perturb10"].to_numpy(), tf["ridge"].to_numpy() + j10)
                  and np.array_equal(tf["proxy_perturb12"].to_numpy(), tf["proxy"].to_numpy() + j12)
                  and np.array_equal(tf["ridge_perturb12"].to_numpy(), tf["ridge"].to_numpy() + j12))
            df = pd.read_csv(DATA / f"{name}_dev_frame.tsv.gz", sep="\t", float_precision="round_trip")
            check(f"{name}.deg_dev_proxy", deg(df["proxy"].to_numpy()) == audit["degeneracy"]["dev"]["proxy"])
            check(f"{name}.deg_dev_ridge", deg(df["ridge"].to_numpy()) == audit["degeneracy"]["dev"]["ridge"])
            flips = [k for k, g in audit["gate_audit"].items()
                     if isinstance(g, dict) and g.get("flips_vs_frozen")]
            gv = "GATE_SENSITIVE" if flips else "GATE_ROBUST"
            check(f"{name}.gate_verdict_rule", gv == audit["gate_verdict"], f"flips={flips}")
        # verdict rule
        if is_gse:
            keep = [audit["variants"][v]["significant_benefit"] and audit["variants"][v]["proxy_minus_random"] < 0
                    for v in ("perturb_1e-10", "idhash")]
        else:
            keep = [audit["variants"][v]["significant"] and audit["variants"][v]["delta"] < 0
                    for v in ("perturb_1e-10", "idhash")]
        verdict = "CONFIRMED_ROBUST" if all(keep) else ("FRAGILE" if any(keep) else "ARTIFACT")
        check(f"{name}.verdict_rule", verdict == audit["verdict"], verdict)
        check(f"{name}.summary_consistency", summary["surfaces"][name]["verdict"] == audit["verdict"])

    manifest = json.loads((DATA / "artifact_manifest.json").read_text())
    bad = []
    for rel, h in manifest["files"].items():
        p = DATA / rel
        if not p.exists() or sha256(p) != h:
            bad.append(rel)
    check("downloaded_artifact_hashes", not bad, bad if bad else f"{len(manifest['files'])} files")

    n_fail = sum(not c["pass"] for c in CHECKS)
    result = {"round": 3, "location": "local macOS (numpy/scipy small-array)",
              "n_checks": len(CHECKS), "n_fail": n_fail,
              "status": "PASS" if n_fail == 0 else "FAIL", "checks": CHECKS}
    out = HERE / "round3_results.json"
    out.write_text(json.dumps(result, indent=1) + "\n")
    print(f"ROUND3 {result['status']}: {len(CHECKS)} checks, {n_fail} failures")
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())