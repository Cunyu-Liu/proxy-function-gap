#!/usr/bin/env python3
"""Build + freeze the GB1 repeated-split calibration protocol (SHA-256 before compute).

Writes checks/v11_methods/gb1_repeated_split_frozen_protocol.json and the remote
protocol/protocol_sha256.txt one-shot freeze record. Read-only on all frozen inputs.
"""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_gb1_repeated_split_v1"
PROTO = HERE / "gb1_repeated_split_frozen_protocol.json"

OLD14 = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden",
         "n50_hek293t_r1", "cao_pc3", "gse349290", "gse304851_gck",
         "scenario_gb1", "scenario_gfp", "scenario_aav9", "cao_pc3_upgrade",
         "gba1_esm", "rad51d_esm"]
NEW2 = ["gck_missense_esm", "rbm20_splice_esm"]
SURFACES17 = OLD14 + NEW2 + ["etis_tie"]
FOCAL = "scenario_gb1"
SEEDS = list(range(20261501, 20261521))  # K=20 pre-registered hash-split seeds


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def input_paths():
    paths = []
    for n in OLD14:
        paths.append(TEAMS / f"paper1_rgs_v3/results/frames/{n}.npz")
        paths.append(TEAMS / f"paper1_rgs_v3/v3_1/results/{n}.json")
    for n in NEW2:
        paths.append(TEAMS / f"paper1_rgs_v3/v3_1/results/frames/{n}.npz")
        paths.append(TEAMS / f"paper1_rgs_v3/v3_1/results/{n}.json")
    for n in SURFACES17:
        paths.append(TEAMS / f"paper1_exchangeability_note_v1/{n}_clusters.npz")
    paths += [
        TEAMS / "paper1_exchangeability_note_v1/cluster_structure.json",
        TEAMS / "paper1_rgs_v3/v3_1/audit/gate_audit.json",
        TEAMS / "paper1_rgs_v3/v3_1/results/summary.json",
        TEAMS / "paper1_etis_quasiprospective_v1/results/gate_audit.json",
        TEAMS / "paper1_etis_quasiprospective_v1/results/scores_all.npz",
        TEAMS / "paper1_rgs_v3/results/boot/scenario_gb1.npz",
        TEAMS / "paper1_gate_increment_v1/results/per_surface.json",
        TEAMS / "paper1_gate_increment_v1/results/summary.json",
        TEAMS / "paper1_rgs_multisurface_v2/results/cache/scenario_gb1.npz",
        ROOT / "audit/gb1_dev_structure.json",
        HERE / "rgs_v3_1_frozen_protocol.json",
        HERE / "run_rgs_multisurface.py", HERE / "run_rgs_multisurface_v2.py",
        HERE / "esm_common.py", HERE / "run_rgs_v3.py", HERE / "run_rgs_v3_1.py",
        HERE / "run_etis_quasiprospective.py", HERE / "cluster_structure_v1.py",
        HERE / "audit_gb1_dev_structure.py",
    ]
    return paths


def build():
    inputs = {str(p): sha(p) for p in input_paths()}
    proto = {
        "analysis_id": "paper1_gb1_repeated_split_v1",
        "version": "v1",
        "date_frozen": "2026-12-02",
        "title": "GB1 dev representativeness repair: repeated hash-split calibration (K=20) + 16-surface sensitivity",
        "task_scope": "Focal GB1 repeated-split calibration; sensitivity on the other 16 frozen v3.1 surfaces. No other task files touched.",
        "four_question_audit": {
            "q1_failure_point": "GB1 dev has only 5 positions (3705 rows, 25 clusters). The v3.1 dual-condition gate is calibrated on this single frozen dev split: recall_p=0.045822 < recall_f=0.207547 AND dev regret_p=3.204888 > regret_f=2.595371 -> reject (fallback). Frozen test shows proxy is the better arm (34.19% vs fallback 3.42%; gate_increment cost +1.053 regret, p=0.0008, perturbation-stable = real wrong-arm selection). Single-split calibration on 5 dev positions is not representative.",
            "q2_problem_independence": "Calibration representativeness is a real deployment problem independent of GB1: any dev-calibrated arm selector inherits the noise/composition of the particular dev split it was calibrated on. Repeated-split calibration is a general robustness diagnostic for dev-calibrated gates.",
            "q3_mechanism": "Hypothesis: averaging dev statistics over K=20 pre-registered cluster-respecting hash re-partitions of the frozen dev set reduces single-split noise and should select the better (proxy) arm. Each split partitions dev clusters into two folds; per-fold origin-caliber tail-recall and BoN-16 regret are computed; split-level statistics = equal-weight mean of the two folds; dual condition applied to averaged statistics; final decision = majority trust over the 20 splits (pre-registered tie rule).",
            "q4_predictability": "Pre-registered prediction P1: repeated calibration selects proxy (trust). Success rule requires BOTH trust AND frozen proxy-vs-random significance. If repeated calibration still rejects, record honestly and diagnose whether the dev position structure is intrinsically insufficient (dev-only audit: 4/5 positions favor fallback on both conditions; leave-one-cluster-out flip count 0/25). K is fixed at 20; no tuning K or thresholds to force a flip."
        },
        "nature_disclosure": {
            "retrospective_non_blind": True,
            "statement": "Retrospective calibration-robustness ablation, NOT a blind test. All test halves were previously evaluated under frozen protocols. Zero retraining, zero re-scoring, zero new test evaluation, zero new bootstrap randomness: test arm regrets and cluster-bootstrap arrays are read-only from frozen artifacts; counterfactual contrasts are deterministic sign-transforms of frozen paired arrays anchored bitwise.",
            "dev_only_design_audit": "audit/gb1_dev_structure.json was produced by a read-only dev-only structural audit BEFORE this protocol freeze (permitted design audit, v3.2 precedent). It reads no test label/score. Its hash is pinned below.",
            "no_k_tuning": "K=20 and the seed list are frozen here before any repeated-split decision is computed. If the hypothesis is falsified, K is NOT adjusted."
        },
        "focal_surface": FOCAL,
        "surfaces_17": SURFACES17,
        "sensitivity_surfaces_16": [s for s in SURFACES17 if s != FOCAL],
        "K": 20,
        "hash_split_seeds": SEEDS,
        "split_procedure": {
            "cluster_source": "frozen paper1_exchangeability_note_v1/{surface}_clusters.npz dev_cluster (str, row-aligned to the frozen v3.1 dev frame; built by cluster_structure_v1.py with id anchors / same-order masks, 514+168-item verified). GB1 additionally anchored elementwise to paper1_rgs_multisurface_v2 cache dev clusters.",
            "assignment": "For seed s: sort the surface's dev cluster keys ascending by sha256(f'{s}:{cluster}').hexdigest(); fold A = first ceil(n_clusters/2) clusters, fold B = the remainder. Both folds non-empty for all 17 surfaces (min dev clusters = 4). This is the project's frozen hash-split idiom (v1_split_and_fallback).",
            "row_order": "Fold rows preserve the frozen dev frame row order (no re-sorting), so origin tie-break behavior is deterministic.",
            "fold_as_pool": "Each fold is treated as a standalone calibration pool: oracle = fold-internal max label (tie-break id, row); BoN-16 permutations are default_rng(seed).permutation(n_fold) over fold rows; tail-recall true-top is fold-internal."
        },
        "per_split_statistics": {
            "caliber": "EXACT origin caliber per surface (v1/v2: raw scores, stable-argsort tail_recall, sorted-key (-score,id,row) BoN-16 choose; esm: round9 scores, sorted-key recall/choose; etis: round9, sorted-key recall + lexsort select_batch). Algorithm seed lists identical to origin (v1/v2: range(20261129,20261329); esm: range(20261130,20261330); etis: range(20261201,20261401)); 200 seeds each.",
            "k_rule": "k = max(3, ceil(0.1 * n_fold)) per fold (origin rule applied to fold size).",
            "statistics": "Per fold f in {A,B}: recall_p(f), recall_f(f), regret_p(f), regret_f(f).",
            "split_aggregation": "Split-level statistic = equal-weight mean of the two folds: recall_p_bar=(recall_p(A)+recall_p(B))/2, likewise recall_f_bar, regret_p_bar, regret_f_bar.",
            "dual_condition": "trust_split = (recall_p_bar > recall_f_bar) AND (regret_p_bar < regret_f_bar). Strict inequalities, origin convention."
        },
        "gate_decision": {
            "aggregation": "repeated_decision = majority trust over the K=20 trust_split votes.",
            "tie_rule": "If trust votes == 10 (10:10 tie), repeated_decision = reject (fallback). Conservative, uniform across all surfaces, frozen before compute.",
            "degeneracy_branch": "The frozen v3.1 surface-level degeneracy audit (full dev, max_tie_frac9 >= 0.5) is kept FIXED. Repeated calibration applies ONLY to the both-non-degenerate dual-condition branch. For surfaces with a degenerate arm (gse304851_gck primary; scenario_gfp/gba1_esm/rad51d_esm/gck_missense_esm/rbm20_splice_esm fallback), the repeated-split decision is LOCKED to the v3.1 degeneracy-rule decision; the dual-condition vote is reported as diagnostic only and cannot change the decision."
        },
        "test_evaluation_readonly": {
            "policy": "Zero new test evaluation. Frozen arm test regrets + 5000-replicate cluster-bootstrap arrays read from paper1_rgs_v3/results/boot/scenario_gb1.npz (bootstrap_seed 20261412). Counterfactual repeated-gated contrasts are computed from these frozen paired arrays and anchored to gate_increment per_surface.json frozen contrasts (delta/CI < 1e-9, p exact).",
            "if_trust": "repeated_gated = primary(proxy): rel% = frozen always_proxy 34.18841181716274; repeated_gated_minus_random = frozen always_proxy_minus_random; repeated_gated_minus_always_fallback = -(frozen gated_minus_always_proxy) [CI endpoints negated+reordered, p identical by sign_p symmetry]; repeated_gated_minus_always_proxy = 0; repeated_gated_minus_oracle = 0 (oracle=primary).",
            "if_reject": "repeated_gated = fallback: identical to frozen v3.1 gated (rel 3.422831302452723); decision unchanged.",
            "sensitivity_test_flags": "For the 16 sensitivity surfaces, frozen v3.1 test rel%/p/significant flags are read-only from v3_1/results/{surface}.json; no recomputation."
        },
        "success_rule_gb1": {
            "definition": "success = (repeated_decision == trust) AND (frozen proxy_minus_random significant: CI95[1] < 0 AND p < 0.05).",
            "both_directions_binding": True,
            "on_falsification": "If repeated_decision == reject, record P1 falsified honestly; mandatory diagnosis: per-position dual statistics + leave-one-cluster-out flip count to determine whether dev position structure is intrinsically insufficient (composition shift) vs single-split subsampling noise. Do NOT tune K, seeds, tie rule, or thresholds."
        },
        "predictions": {
            "P1_gb1_repeated_selects_proxy": "repeated_decision(scenario_gb1) == trust. [mechanism hypothesis; falsifiable]",
            "P2_gb1_proxy_frozen_significant": "frozen always_proxy_minus_random CI95[1] < 0 AND p < 0.05 (34.19%, p=0.0004). [anchored fact]",
            "P3_no_significant_trust_surface_breaks": "No both-non-degenerate surface with v3.1 decision == trust AND frozen significant benefit flips to reject under repeated calibration.",
            "P4_degenerate_branch_locked": "All 6 degenerate-arm surfaces keep their v3.1 decision (locked by construction).",
            "P5_diagnostic_expectation": "Dev-only design audit (pre-freeze) shows 4/5 GB1 dev positions favor fallback on BOTH conditions and leave-one-cluster-out flip count = 0/25; if P1 is falsified this supports 'intrinsic dev position insufficiency / dev->test composition shift' rather than subsplit noise."
        },
        "sensitivity_rule": {
            "decision_comparison": "For each of the 16 non-focal surfaces: repeated_decision vs frozen v3.1 decision; record flip direction, trust vote count /20, and frozen test significance. Degenerate surfaces locked (P4).",
            "break_definition": "A 'broken' surface = v3.1 trust AND frozen significant AND repeated reject. Report count; P3 predicts 0."
        },
        "input_hashes": inputs,
        "n_inputs": len(inputs),
        "git_discipline": "Only this task's new files are git-added; no commit, no push (main session owns commits).",
        "environment": "Remote CPU only (frozen scores read-only); Python /root/miniconda3/envs/lucaone_cu128/bin/python; CUBLAS_WORKSPACE_CONFIG=:4096:8; PYTHONPATH=checks; pandas round_trip; SSH retry <= 5."
    }
    PROTO.write_text(json.dumps(proto, indent=1) + "\n")
    digest = sha(PROTO)
    pdir = ROOT / "protocol"
    pdir.mkdir(parents=True, exist_ok=True)
    (pdir / "gb1_repeated_split_frozen_protocol.json").write_text(PROTO.read_text())
    rec = pdir / "protocol_sha256.txt"
    if rec.exists():
        assert rec.read_text().strip() == digest, "protocol already frozen with different hash"
    else:
        rec.write_text(digest + "\n")
    print("protocol_sha256", digest)
    print("n_inputs", len(inputs))
    return digest


if __name__ == "__main__":
    build()