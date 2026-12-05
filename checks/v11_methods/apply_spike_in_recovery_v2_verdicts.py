#!/usr/bin/env python3
"""Apply the frozen v2 verdict-layer amendment to the v1 spike-in recovery artifacts.

Protocol: checks/v11_methods/spike_in_recovery_v2_verdict_protocol.json (SHA-256 frozen
BEFORE any boundary-surface v1 result was observed; motivating evidence = PC1/PC2 only).
Recomputes ONLY verdicts + spike-attribution diagnostics from frozen v1 artifacts.
Does NOT modify any v1 file. One-shot outputs: results_v2_verdicts.json, summary_v2.json.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_spike_in_recovery_v1"
RES = ROOT / "results"
REPO = Path("/home/proxy-function-gap")
PROTO = REPO / "checks/v11_methods/spike_in_recovery_v2_verdict_protocol.json"
PROTO_COPY = ROOT / "protocol/spike_in_recovery_v2_verdict_protocol.json"
SHA_RECORD = ROOT / "protocol/protocol_v2_sha256.txt"
BOUNDARY = ["hek", "cao_pc3", "gse349290", "rbm20_splice"]
PCS = ["pc1_tcell_r1", "pc2_gba1"]
ALL = BOUNDARY + PCS
ENRICH_FLOOR = 0.50
POWER_MIN = 30


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def freeze():
    text = PROTO.read_text()
    proto = json.loads(text)
    assert proto["predecessor_protocol_sha256"] == sha256(REPO / "checks/v11_methods/spike_in_recovery_frozen_protocol.json"), \
        "v1 protocol digest mismatch"
    PROTO_COPY.parent.mkdir(parents=True, exist_ok=True)
    PROTO_COPY.write_text(text)
    digest = sha256(PROTO)
    if SHA_RECORD.exists():
        assert SHA_RECORD.read_text().strip() == digest, "v2 already frozen with different digest"
    else:
        SHA_RECORD.write_text(digest + "\n")
    print(json.dumps({"v2_freeze": "OK", "sha256": digest}))


def load_v2():
    assert SHA_RECORD.exists(), "v2 freeze record missing"
    assert SHA_RECORD.read_text().strip() == sha256(PROTO), "v2 protocol changed after freeze"
    assert sha256(PROTO) == sha256(PROTO_COPY), "v2 copies diverge"
    return json.loads(PROTO.read_text())


def v2_verdict(rj, ev):
    primary = rj["primary_arm"]
    cj = rj["contrasts_arm_minus_random"][primary]
    tm = rj["tier_metrics"][primary]
    s2 = bool(cj["significant"] and cj["delta"] < 0)
    pct_a = tm["A"]["median_score_percentile"]
    present_a = tm["A"]["n_present_seeds"]
    spike_idx = set(int(i) for i in ev["spike_idx"])
    chosen = ev[f"chosen_{primary}"]
    regs = ev[f"reg_{primary}"]
    sel_mask = np.array([int(c) in spike_idx for c in chosen])
    n_spike_selected = int(sel_mask.sum())
    attribution = n_spike_selected >= 1
    enrich = pct_a >= ENRICH_FLOOR
    if present_a < POWER_MIN:
        verdict = "POWER_LIMITED"
    elif s2 and attribution and enrich:
        verdict = "RECOVERED"
    elif (not s2) and pct_a < ENRICH_FLOOR:
        verdict = "SCORING_BLINDSPOT"
    elif (not s2) and pct_a >= ENRICH_FLOOR:
        verdict = "EVALUATION_BLINDSPOT"
    else:
        verdict = "MIXED_INCONCLUSIVE"
    nc1 = rj.get("nc1_label_permutation")
    if nc1 and nc1["significant"]:
        verdict = "MIXED_INCONCLUSIVE"
    diag = {
        "n_spike_selected_seeds": n_spike_selected,
        "mean_regret_spike_selected_seeds": float(regs[sel_mask].mean()) if n_spike_selected else None,
        "mean_regret_no_spike_selected_seeds": float(regs[~sel_mask].mean()) if (~sel_mask).any() else None,
        "spike_selected_share": n_spike_selected / len(chosen),
    }
    flags = {"S2_regret_recovery": s2, "spike_attribution": attribution,
             "score_enrichment_floor": enrich, "cond_rate_A_descriptive": tm["A"]["conditional_selection_rate"],
             "S1_descriptive_pass_vs_0.80": bool(tm["A"]["conditional_selection_rate"] is not None
                                                 and tm["A"]["conditional_selection_rate"] >= 0.80)}
    return verdict, flags, diag


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "freeze":
        freeze()
        return
    proto = load_v2()
    out = RES / "results_v2_verdicts.json"
    assert not out.exists(), "one-shot guard: results_v2_verdicts.json exists"
    per = {}
    for s in ALL:
        rj = json.loads((RES / f"results_{s}.json").read_text())
        ev = np.load(RES / f"eval_{s}.npz")
        verdict, flags, diag = v2_verdict(rj, ev)
        others = []
        for a in rj["arms"]:
            if a == rj["primary_arm"]:
                continue
            cj = rj["contrasts_arm_minus_random"][a]
            tm = rj["tier_metrics"][a]
            spike_idx = set(int(i) for i in ev["spike_idx"])
            ch = ev[f"chosen_{a}"]
            nsel = sum(1 for c in ch if int(c) in spike_idx)
            if cj["significant"] and cj["delta"] < 0 and nsel >= 1 and tm["A"]["median_score_percentile"] >= ENRICH_FLOOR:
                others.append(a)
        qualifier = None
        if verdict not in ("RECOVERED", "POWER_LIMITED") and others:
            qualifier = f"arm-specific blind spot; evaluation machinery intact (recovered by {others})"
        per[s] = {"v1_verdict": rj["verdict"], "v2_verdict": verdict, "v2_flags": flags,
                  "spike_attribution_diagnostic": diag, "arm_specific_qualifier": qualifier,
                  "recovered_other_arms_v2": others,
                  "primary_arm": rj["primary_arm"],
                  "primary_rel_pct": rj["arm_summary"][rj["primary_arm"]]["relative_regret_reduction_pct"],
                  "primary_contrast": rj["contrasts_arm_minus_random"][rj["primary_arm"]],
                  "tierA_median_score_percentile": rj["tier_metrics"][rj["primary_arm"]]["A"]["median_score_percentile"],
                  "tier_cond_rates": {t: rj["tier_metrics"][rj["primary_arm"]][t]["conditional_selection_rate"] for t in "ABC"},
                  "nc1": rj.get("nc1_label_permutation")}
        print(f"{s}: v1={rj['verdict']} v2={verdict} flags={flags}", flush=True)
    pc_pass = all(per[s]["v2_verdict"] == "RECOVERED" for s in PCS)
    bv = {s: (per[s]["v2_verdict"] if pc_pass else "INVALID_HARNESS") for s in BOUNDARY}
    summary = {
        "analysis_id": proto["analysis_id"],
        "v2_protocol_sha256": sha256(PROTO),
        "predecessor_protocol_sha256": proto["predecessor_protocol_sha256"],
        "positive_control_gate_v2": {s: per[s]["v2_verdict"] for s in PCS} | {"pass": pc_pass},
        "boundary_verdicts_v2": bv,
        "n_recovered_v2": sum(1 for v in bv.values() if v == "RECOVERED"),
        "recovered_surfaces": [s for s, v in bv.items() if v == "RECOVERED"],
        "blindspot_surfaces": [s for s, v in bv.items() if v in ("SCORING_BLINDSPOT", "SELECTION_BLINDSPOT", "EVALUATION_BLINDSPOT")],
        "criterion_validity_finding": proto["prior_results_disclosure"]["criterion_validity_finding"],
        "nature": "verdict-layer amendment on frozen v1 artifacts; retrospective disclosed non-blind diagnostic; NO headline backfill; verdicts relative to tested frozen arms + cross-assay transfer assumption",
        "per_surface": per,
    }
    dump = json.dumps(summary, indent=1, sort_keys=True) + "\n"
    (RES / "summary_v2.json").write_text(dump)
    out.write_text(json.dumps(per, indent=1, sort_keys=True) + "\n")
    print(json.dumps({"boundary_verdicts_v2": bv, "pc_gate_v2": pc_pass}, indent=1))


if __name__ == "__main__":
    main()