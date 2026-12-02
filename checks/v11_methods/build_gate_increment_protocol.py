#!/usr/bin/env python3
"""Freeze the gate-increment strong-baseline audit protocol (SHA-256) BEFORE compute.

Auditor task: test whether the v3.2 gate's benefit is merely 'better than weak RandomN',
by comparing gated vs always-proxy / always-fallback / oracle-gate (test-knowledge upper
bound) / uncertainty-threshold gate on the 16 v3.2 candidate surfaces (12 deployed + 4
abstained). All scores and cluster-bootstrap arrays are FROZEN read-only; zero new test
evaluation, zero new bootstrap randomness. Retrospective, NOT a blind test.

This builder reads frozen artifacts only to (a) pin input hashes and (b) extract the frozen
uncertainty-gate trust decisions. It writes gate_increment_frozen_protocol.json and
protocol_sha256.txt. The compute script asserts the hash before reading any test array.
"""
import hashlib, json, os
from pathlib import Path

REPO = Path("/home/proxy-function-gap")
R = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
HERE = REPO / "checks/v11_methods"
OUT_PROTO = HERE / "gate_increment_frozen_protocol.json"


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


# ---- 14 two-arm surfaces (v3.1 caliber, legacy cao_pc3 EXCLUDED) ----
OLD12 = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden",
         "gse349290", "gse304851_gck", "scenario_gb1", "scenario_gfp",
         "scenario_aav9", "cao_pc3_upgrade", "gba1_esm", "rad51d_esm"]
NEW2 = ["gck_missense_esm", "rbm20_splice_esm"]
ESM_ORIGIN = {"gba1_esm", "rad51d_esm", "gck_missense_esm", "rbm20_splice_esm"}

surfaces = {}
inputs = {}


def add_input(p):
    p = str(p)
    inputs[p] = sha256(p)


for name in OLD12 + NEW2:
    sub = "v3_1/results" if name in NEW2 else "results"
    boot = R / "paper1_rgs_v3" / sub / "boot" / f"{name}.npz"
    frame = R / "paper1_rgs_v3" / sub / "frames" / f"{name}.npz"
    frozen = R / "paper1_rgs_v3/v3_1/results" / f"{name}.json"
    origin = "esm" if name in ESM_ORIGIN else ("v2" if name in
             ("gse304851_gck", "scenario_gb1", "scenario_gfp", "scenario_aav9", "cao_pc3_upgrade") else "v1")
    surfaces[name] = {
        "kind": "two_arm", "origin": origin,
        "primary": "test_primary", "fallback": "test_fallback",
        "oracle_arm_set": ["primary", "fallback"],
        "boot_npz": str(boot), "boot_keys": {"primary": "boot_proxy", "fallback": "boot_fallback", "random": "boot_random"},
        "reg_keys": {"primary": "reg_proxy", "fallback": "reg_fallback", "random": "reg_random"},
        "frame_npz": str(frame), "frozen_json": str(frozen),
        "algorithm_seeds": ([20261130, 20261330] if origin == "esm" else [20261129, 20261329]),
        "frozen_contrast_keys": {"primary_minus_random": "blind_proxy_minus_random",
                                  "fallback_minus_random": "fallback_minus_random",
                                  "selected_minus_random": "rgs_v31_minus_random"},
    }
    for p in (boot, frame, frozen):
        add_input(p)

# ---- eTIS (two-arm: cnn primary / ridge fallback) ----
etis_boot = R / "paper1_etis_quasiprospective_v1/results/boot/etis.npz"
etis_frame = R / "paper1_etis_quasiprospective_v1/results/scores_all.npz"
etis_frozen = R / "paper1_etis_quasiprospective_v1/results/summary.json"
surfaces["etis_tie"] = {
    "kind": "two_arm", "origin": "etis",
    "primary": "cnn", "fallback": "ridge",
    "oracle_arm_set": ["primary", "fallback"],
    "boot_npz": str(etis_boot), "boot_keys": {"primary": "boot_cnn", "fallback": "boot_ridge", "random": "boot_random"},
    "reg_keys": {"primary": "reg_cnn", "fallback": "reg_ridge", "random": "reg_random"},
    "frame_npz": str(etis_frame), "frozen_json": str(etis_frozen),
    "algorithm_seeds": [20261201, 20261401],
    "frozen_contrast_keys": {"primary_minus_random": "blind_frozen_minus_random",
                              "fallback_minus_random": "ridge_minus_random",
                              "selected_minus_random": "rgs_minus_random"},
}
for p in (etis_boot, etis_frame, etis_frozen):
    add_input(p)

# ---- HEK v4 (five-arm family; primary=blind_proxy incumbent, fallback=ensemble_fallback) ----
hek_boot = R / "paper1_hek_n50_v4/results/bootstrap_cluster.npz"
hek_reg = R / "paper1_hek_n50_v4/results/test_arm_regrets_k1000.npz"
hek_frozen = R / "paper1_hek_n50_v4/results/summary.json"
hek_frame = R / "paper1_hek_n50_v3/results/all_scores.tsv.gz"
HEK_DEPLOYABLE = ["blind_proxy", "onehot_ridge", "kmer_ridge", "cnn_trainonly", "ensemble_fallback"]
surfaces["hek_n50_v4"] = {
    "kind": "multi_arm", "origin": "hek_v4",
    "primary": "blind_proxy", "fallback": "ensemble_fallback",
    "oracle_arm_set": HEK_DEPLOYABLE,
    "boot_npz": str(hek_boot), "boot_keys": {a: a for a in HEK_DEPLOYABLE + ["random"]},
    "reg_npz": str(hek_reg), "reg_keys": {a: a for a in HEK_DEPLOYABLE + ["random"]},
    "frame_npz": str(hek_frame), "frozen_json": str(hek_frozen),
    "algorithm_seeds": [20261129, 20262129],
    "gated_deployed_sensitivity_arm": "cnn_trainonly",
    "frozen_contrast_keys": {"primary_minus_random": "blind_proxy_minus_random",
                              "fallback_minus_random": "ensemble_fallback_minus_random",
                              "selected_minus_random": "rgs_v3_minus_random"},
    "jitter_guard_source": "frozen tie_robust_guards (HEK v4 already froze 1e-10/round9 per-arm guards)",
}
for p in (hek_boot, hek_reg, hek_frozen, hek_frame):
    add_input(p)

# ---- frozen v3.2 decisions (gated policy source) ----
v32 = R / "paper1_rgs_v3_2_abstain/results/summary.json"
add_input(v32)
v32j = json.loads(v32.read_text())
v32rows = {r["surface"]: r for r in v32j["rows"]}
candidates = list(v32j["deployed_surfaces"]) + list(v32j["abstained_surfaces"])
assert set(candidates) == set(surfaces), (set(candidates) ^ set(surfaces))
assert len(candidates) == 16

# ---- frozen uncertainty-gate trust decisions (ensemble disagreement mean<=median) ----
v1base = R / "paper1_gate_policy_baselines_v1/results/summary.json"
v2gate = R / "paper1_rgs_multisurface_v2/audit/gate_audit.json"
add_input(v1base); add_input(v2gate)
v1j = json.loads(v1base.read_text())
v2j = json.loads(v2gate.read_text())["surfaces"]
uncertainty = {}
for r in v1j["rows"]:
    s = r["surface"]
    if s in surfaces and r.get("uncertainty_gate") is not None:
        trust = bool(abs(r["uncertainty_gate"] - r["always_proxy"]) < 1e-9)
        uncertainty[s] = {"trusts_primary": trust, "source": "gate_policy_baselines_v1",
                          "dev_mean_std_le_median": trust}
for s, g in v2j.items():
    if s in surfaces and "uncertainty" in g:
        uncertainty[s] = {"trusts_primary": bool(g["uncertainty"]["trusts"]),
                          "source": "rgs_multisurface_v2_gate_audit",
                          "dev_mean_std": g["uncertainty"]["dev_mean_std"],
                          "dev_median_std": g["uncertainty"]["dev_median_std"]}
# surfaces without frozen ensemble disagreement -> uncertainty N/A
for s in surfaces:
    if s not in uncertainty:
        uncertainty[s] = {"trusts_primary": None, "source": "no_frozen_ensemble_disagreement",
                          "note": "uncertainty-threshold baseline undefined here; excluded from that contrast denominator"}

# ---- per-surface gated arm (from frozen v3.2 decision; abstain -> fallback) ----
gated_arm = {}
for s in candidates:
    row = v32rows[s]
    if row["decision"] == "deploy":
        sel = row["frozen_selected_arm"]
        if s == "etis_tie":
            gated_arm[s] = "fallback" if sel in ("fallback", "ridge") else "primary"
        elif s == "hek_n50_v4":
            gated_arm[s] = sel  # cnn_trainonly (deployed sensitivity only; main abstain)
        else:
            gated_arm[s] = "primary" if sel == "primary" else "fallback"
    else:
        gated_arm[s] = "fallback"  # abstain operational default = safe fallback scorer
# HEK main caliber abstains -> gated = fallback (ensemble_fallback)
assert v32rows["hek_n50_v4"]["decision"] == "abstain"
gated_arm["hek_n50_v4"] = "fallback"

protocol = {
    "analysis_id": "paper1_gate_increment_v1",
    "version": "gate-increment-v1",
    "nature": ("Retrospective strong-baseline audit of gate decision quality. NOT a blind test. "
               "Zero new test evaluation, zero retraining, zero re-scoring, zero new bootstrap randomness: "
               "every cluster-bootstrap array and per-seed regret array is read read-only from frozen artifacts. "
               "oracle-gate uses test knowledge to pick the better arm and is an UPPER BOUND, not a deployable policy."),
    "question": ("Is the gate's benefit merely 'better than weak RandomN'? Quantify gated increment over "
                 "always-proxy / always-fallback and gap to the oracle-gate upper bound, plus the "
                 "uncertainty-threshold gate, on all 16 v3.2 candidate surfaces. Report negatives honestly."),
    "surface_set": {"candidates": candidates, "n_candidates": 16,
                     "deployed": list(v32j["deployed_surfaces"]), "abstained": list(v32j["abstained_surfaces"]),
                     "legacy_excluded": "cao_pc3 (full-pool old proxy) is NOT a candidate; HEK v1 replaced by frozen v4.",
                     "surfaces": surfaces},
    "strategies": {
        "gated": ("v3.2 deployment policy: deploy -> frozen selected arm (v3.1 degeneracy-aware choice; eTIS ridge); "
                  "abstain -> fallback arm (operational default: revert to safe non-proxy scorer). "
                  "Abstain->fallback coincides with always-fallback on gse349290/gse304851_gck/hek_n50_v4; "
                  "on rbm20_splice_esm it switches from the frozen ESM choice to the one-hot fallback."),
        "always_proxy": "primary arm on every surface (HEK: blind_proxy incumbent).",
        "always_fallback": "fallback arm on every surface (HEK: ensemble_fallback).",
        "oracle_gate": ("argmin of FULL-TEST mean regret over oracle_arm_set (two-arm: primary/fallback; "
                        "HEK: 5 deployable arms). Test-knowledge upper bound on any gate's achievable regret; "
                        "NOT deployable. RBM20 oracle selects the one-hot id-artifact arm (disclosed)."),
        "uncertainty_gate": ("Frozen project ensemble-disagreement rule: trust primary iff dev mean ensemble std "
                             "<= dev median std. Reused verbatim from frozen v1/v2 artifacts where available; "
                             "N/A (undefined) on surfaces with no frozen ensemble disagreement."),
        "gated_arm_per_surface": gated_arm,
        "uncertainty_decisions": uncertainty,
        "hek_sensitivity": ("S4: if HEK were deployed at alpha_arm=0.025 the frozen selected arm is cnn_trainonly; "
                            "reported as gated_deployed sensitivity, main caliber remains abstain->ensemble_fallback."),
    },
    "estimator": {
        "regret": "BoN-16 measured regret = oracle_value(label) - label[selected], averaged over frozen algorithm seeds; tie-robust round9+id+permutation caliber (frozen arrays).",
        "point_mean": "mean of frozen per-seed regret array (reg_keys).",
        "relative_regret_reduction_pct": "100*(random_mean - arm_mean)/random_mean.",
        "bootstrap": "frozen cluster-bootstrap arrays (5000 replicates; HEK primary cluster bootstrap 5000). Paired diffs use the identical frozen resample stream.",
        "contrast_convention": "a_minus_b: delta = mean(reg_a) - mean(reg_b); dist = boot_a - boot_b; CI95 = percentile(dist,[2.5,97.5]); p = sign_p(dist,5000).",
        "sign_p": "min(1, 2*min((#{dist>=0}+1)/(B+1), (#{dist<=0}+1)/(B+1))), B=5000.",
        "significant_improvement_of_a_over_b": "CI95[1] < 0 and p < 0.05 (a lower regret).",
        "significant_worse_of_a_vs_b": "CI95[0] > 0 and p < 0.05 (a higher regret).",
        "replicates": 5000,
    },
    "contrasts_required": ["gated_minus_always_proxy", "gated_minus_always_fallback", "gated_minus_oracle",
                            "gated_minus_uncertainty (where defined)", "gated_minus_random",
                            "always_proxy_minus_random", "always_fallback_minus_random", "oracle_minus_random"],
    "tie_robust": {
        "caliber": "frozen round9+id+permutation arrays are the tie-robust caliber.",
        "jitter_guard": ("recompute point regrets of primary/fallback under sha256-id-keyed jitter 1e-10 and 1e-12 "
                         "on raw test scores (sorted-key selection, origin seeds); report arm-ranking and oracle flips. "
                         "HEK uses its frozen tie_robust_guards. RBM20 one-hot fallback lower mean is an id artifact "
                         "(frozen disclosure: 1e-12 collapses to -2.41%); oracle-gate there is NOT a real achievement."),
        "perturbation_amplitudes": [1e-10, 1e-12],
    },
    "anchors": {
        "deployed_gated_minus_random": "must equal frozen v3.2 row test_delta/test_ci95/test_p AND frozen v3.1 rgs_v31_minus_random (delta<1e-9, CI<1e-9, p exact).",
        "abstained_gated_minus_random": "gated=fallback; must equal frozen fallback_minus_random contrast.",
        "arm_means": "primary/fallback/random point means must equal frozen per-surface json arm mean_regret (<1e-9; HEK/eTIS per their frozen summaries).",
        "always_proxy_minus_random": "must equal frozen blind_proxy_minus_random (HEK blind_proxy; eTIS blind_frozen).",
        "always_fallback_minus_random": "must equal frozen fallback_minus_random (HEK ensemble_fallback; eTIS ridge).",
    },
    "predictions": {
        "P1_gate_beats_fallback_strong": "gated significantly better than always-fallback on >=6 of the 10 strong-proxy deployed surfaces (tcell_r1,tcell_r2,hepg2,ogden,gfp,aav9,cao_upgrade,gba1,rad51d,gck_missense).",
        "P2_gb1_negative": "gated significantly WORSE than always-proxy on scenario_gb1 (frozen selected_better_arm=False; dev-representativeness failure).",
        "P3_gated_equals_oracle_when_correct": "gated_minus_oracle delta==0 (|delta|<1e-9) on every deployed surface whose frozen selected arm is the test-better arm.",
        "P4_uncertainty_collapses_to_fallback": "uncertainty_gate arm == fallback on all surfaces where it is defined (frozen mean>median everywhere).",
        "P5_rbm20_oracle_artifact": "RBM20 oracle-gate selects the one-hot id-artifact fallback; jitter guard exposes it; not counted as a real gate gain.",
        "P6_falsification_of_only_beats_random": "If gated fails to significantly beat BOTH always-proxy and always-fallback on a majority of the 12 deployed surfaces, the 'gate decision quality beyond weak baseline' claim is weakened; report honestly either way.",
    },
    "aggregates_required": [
        "n_deployed_gated_sig_better_always_fallback", "n_deployed_gated_sig_better_always_proxy",
        "n_deployed_gated_sig_worse_always_proxy", "n_deployed_gated_sig_worse_always_fallback",
        "n_deployed_gated_equals_oracle", "n_deployed_oracle_gap_sig", "oracle_gap_magnitudes",
        "n_uncertainty_defined", "n_gated_sig_better_uncertainty",
    ],
    "disclosures_mandatory": [
        "Retrospective, NOT blind; zero new test evaluation; frozen read-only arrays.",
        "oracle-gate is a test-knowledge upper bound, not deployable.",
        "Abstain->fallback is an operational default; abstained published forgone-cost numbers are the frozen SELECTED arm, not fallback (rbm20/hek differ).",
        "GB1 gated worse than always-proxy (negative).",
        "GCK-full always-proxy is a degenerate arm (tie frac 0.950); its lower test mean is partly id artifact.",
        "RBM20 one-hot fallback / oracle is an id artifact (jitter collapses).",
        "uncertainty-threshold baseline undefined on surfaces lacking frozen ensemble disagreement (denominator disclosed).",
        "HEK only 4 test clusters -> wide cluster-bootstrap CI; primary inference per frozen v4.",
    ],
    "inputs_sha256": inputs,
    "compute": "CPU only; frozen read-only arrays; pandas round_trip; no GPU needed.",
}

OUT_PROTO.write_text(json.dumps(protocol, indent=1, ensure_ascii=False, sort_keys=True) + "\n")
digest = sha256(OUT_PROTO)
(R / "paper1_gate_increment_v1/protocol").mkdir(parents=True, exist_ok=True)
(R / "paper1_gate_increment_v1/protocol/protocol_sha256.txt").write_text(digest + "\n")
print("PROTOCOL FROZEN:", OUT_PROTO)
print("SHA-256:", digest)
print("inputs:", len(inputs), "candidates:", len(candidates),
      "uncertainty_defined:", sum(1 for v in uncertainty.values() if v["trusts_primary"] is not None))
print("gated_arm:", json.dumps(gated_arm))