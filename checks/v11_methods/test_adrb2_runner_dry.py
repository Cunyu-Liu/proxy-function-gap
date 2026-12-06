#!/usr/bin/env python3
"""Dry logic tests for the ADRB2 runner using SYNTHETIC numbers only.

No ADRB2 data, labels, embeddings, or GPU are touched. Verifies:
  1. regime_decision: competitive / dominant / boundary classification
  2. stage_summarize: Go gated on competitive regime; power ceiling; harm-avoidance branch
  3. one-shot guard: existing summary.json aborts summarize
  4. dev-audit-before-test: replay refuses to run without a non-rejected dev_audit.json
Run: python3 test_adrb2_runner_dry.py
"""
import json
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
if not (HERE / "esm_common.py").exists() and (HERE / "reference" / "esm_common.py").exists():
    sys.path.insert(0, str(HERE / "reference"))
sys.path.insert(0, str(HERE))
import run_prospective_double_arm_adrb2 as R

TAU = 0.02
CRIT = {"tau_sd": TAU,
        "competitive_regime": "abs(delta_dev) <= tau_sd AND abs(delta_pilot_mean) <= tau_sd",
        "dominant_regime": "otherwise -> dominant; utility-only hypothesis does NOT apply"}


def dev_audit(delta_dev, rejected=False):
    return {"candidate_rejected": rejected, "both_non_degenerate": not rejected,
            "primary": {"dev_spearman": 0.4}, "fallback": {"dev_spearman": 0.4},
            "regime_inputs": {"delta_dev": delta_dev}}


def replay(delta_pilot_mean, dual=True, sig=True, dominant_arm=None, oracle_frac=0.5):
    comp = {"dual_threshold_pass": dual, "replay_sig_favorable": sig}
    return {"comparisons": {"G_vs_always_primary": dict(comp), "G_vs_always_fallback": dict(comp),
                            "G_vs_target_guarded_dual_head": {"dual_threshold_pass": True},
                            "G_vs_source_utility_label_source": {"dual_threshold_pass": True}},
            "per_policy": {"always_primary": {"loss_sd": 0.02}, "always_fallback": {"loss_sd": 0.04}},
            "oracle_dominant_arm": dominant_arm, "oracle_primary_fraction": oracle_frac,
            "composition_drift": {"spearman_pilot_vs_rest_gap": 0.1},
            "regime_inputs": {"delta_pilot_mean": delta_pilot_mean}}


def deploy(sig=True):
    c = {"significant": sig, "delta": -0.01 if sig else 0.0}
    return {"contrasts": {"gated_minus_esm35": dict(c), "gated_minus_esm8": dict(c),
                          "gated_minus_random": dict(c)}}


def check_regime():
    P = {"regime_criterion": CRIT}
    cases = [(0.01, -0.015, True), (0.05, 0.0, False), (0.0, 0.03, False),
             (TAU, -TAU, True), (TAU + 1e-9, 0.0, False), (-0.019, 0.019, True)]
    for dd, dp, want in cases:
        got = R.regime_decision(dev_audit(dd), replay(dp), P)
        assert got["competitive_regime"] is want, (dd, dp, got)
        assert got["regime"] == ("competitive" if want else "dominant")
    print("regime_decision classification OK (6 cases incl. boundary)")


def run_summarize(tmp, da, rep, dep):
    root = Path(tmp)
    (root / "results").mkdir(parents=True, exist_ok=True)
    (root / "protocol").mkdir(parents=True, exist_ok=True)
    P = {"analysis_id": "synthetic", "surface": {"name": "synthetic"},
         "regime_criterion": CRIT, "disclosures": {}}
    proto = root / "synthetic_protocol.json"
    proto.write_text(json.dumps(P))
    import hashlib
    digest = hashlib.sha256(proto.read_bytes()).hexdigest()
    (root / "protocol/protocol_sha256.txt").write_text(digest + "\n")
    R.ROOT = root
    R.PROTOCOL_PATH = proto
    for nm, obj in (("dev_audit", da), ("replay_summary", rep), ("deploy_summary", dep),
                    ("fit_summary", {}), ("input_manifest", {})):
        (root / "results" / f"{nm}.json").write_text(json.dumps(obj))
    R.stage_summarize()
    return json.loads((root / "results/summary.json").read_text())


def check_summarize():
    with tempfile.TemporaryDirectory() as tmp:
        s = run_summarize(tmp, dev_audit(0.01), replay(-0.01), deploy())
        assert s["decision"]["go"] is True
        assert s["decision"]["applied_branch"] == "go_net_increment_established"
        assert s["predictions"]["P2"]["hit"] is True
    with tempfile.TemporaryDirectory() as tmp:
        s = run_summarize(tmp, dev_audit(0.06), replay(0.0), deploy())
        assert s["decision"]["go"] is False, "dominant regime must block Go even if all thresholds pass"
        assert s["decision"]["regime_gate_pass"] is False
        assert s["decision"]["regime_dependent_disclosure"]
        assert s["predictions"]["P2"]["hit"] is False
        assert s["decision"]["applied_branch"] == "gate_value_harm_avoidance_abstention"
    with tempfile.TemporaryDirectory() as tmp:
        s = run_summarize(tmp, dev_audit(0.0), replay(0.06), deploy())
        assert s["decision"]["go"] is False, "pilot-side dominance must block Go"
    with tempfile.TemporaryDirectory() as tmp:
        s = run_summarize(tmp, dev_audit(0.0), replay(0.0, dominant_arm="primary", oracle_frac=1.0), deploy())
        assert s["decision"]["go"] is False, "power ceiling must block Go"
        assert s["decision"]["power_ceiling"] is True
        assert s["decision"]["applied_branch"] == "gate_value_harm_avoidance_abstention"
    with tempfile.TemporaryDirectory() as tmp:
        s = run_summarize(tmp, dev_audit(0.0), replay(0.0, dual=False), deploy(sig=False))
        assert s["decision"]["go"] is False
        assert s["decision"]["applied_branch"] == "gate_value_limited_on_this_inventory"
    print("stage_summarize Go/regime/power-ceiling/harm-avoidance/limited branches OK (5 cases)")


def check_one_shot():
    with tempfile.TemporaryDirectory() as tmp:
        run_summarize(tmp, dev_audit(0.0), replay(0.0), deploy())
        try:
            R.stage_summarize()
        except AssertionError as exc:
            assert "one-shot" in str(exc)
            print("one-shot guard OK (summary.json existence aborts re-run)")
            return
        raise SystemExit("one-shot guard FAILED")


def check_dev_before_test():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root / "protocol").mkdir(parents=True)
        proto = root / "synthetic_protocol.json"
        proto.write_text(json.dumps({"analysis_id": "synthetic"}))
        import hashlib
        (root / "protocol/protocol_sha256.txt").write_text(
            hashlib.sha256(proto.read_bytes()).hexdigest() + "\n")
        R.ROOT = root
        R.PROTOCOL_PATH = proto
        try:
            R.stage_replay()
        except AssertionError as exc:
            assert "dev audit must precede" in str(exc)
        else:
            raise SystemExit("replay ran without dev audit: FAILED")
        (root / "results").mkdir(parents=True)
        (root / "results/dev_audit.json").write_text(json.dumps(dev_audit(0.0, rejected=True)))
        try:
            R.stage_replay()
        except AssertionError:
            pass
        else:
            raise SystemExit("replay ran after candidate rejection: FAILED")
        try:
            R.stage_deploy()
        except AssertionError:
            pass
        else:
            raise SystemExit("deploy ran after candidate rejection: FAILED")
        print("dev-audit-before-test ordering OK (missing audit / rejected candidate block replay+deploy)")


if __name__ == "__main__":
    check_regime()
    check_summarize()
    check_one_shot()
    check_dev_before_test()
    print("ALL DRY LOGIC TESTS PASSED (synthetic only; no ADRB2 labels/GPU touched)")