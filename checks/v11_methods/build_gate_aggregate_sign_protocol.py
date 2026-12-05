#!/usr/bin/env python3
"""Build + freeze the pre-registered aggregate sign-test protocol (gate_aggregate_sign_v1).

Read-only aggregate re-analysis of the FROZEN gate_increment contrasts (R6, protocol
0393ae21...4d57). The protocol is frozen (SHA-256 recorded) BEFORE any aggregate
computation. Input hashes below were read from the remote frozen artifacts and
cross-checked against the local staging copies (identical).
"""
import hashlib, json, os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "gate_aggregate_sign_frozen_protocol.json")

R = "/teams/HoulabData_1788502323/liucunyu/proxy_function_gap"
GI = R + "/paper1_gate_increment_v1"
REPO = "/home/proxy-function-gap"

DEPLOYED = [
    "cao_pc3_upgrade", "defined_hepg2_r1", "defined_tcell_r1", "defined_tcell_r2",
    "etis_tie", "gba1_esm", "gck_missense_esm", "ogden", "rad51d_esm",
    "scenario_aav9", "scenario_gb1", "scenario_gfp",
]

proto = {
    "analysis_id": "paper1_gate_aggregate_sign_v1",
    "version": "gate-aggregate-sign-v1",
    "question": (
        "Across the 12 v3.2 deployed surfaces, does the gate show an AGGREGATE net gain "
        "over always-proxy (and over always-fallback)? Pre-registered aggregate sign test "
        "(primary) + exact Wilcoxon signed-rank (secondary) + mean paired difference with "
        "surface-level cluster-bootstrap CI, on the frozen gate_increment paired contrasts. "
        "Success = significantly better than always-proxy (net gain); non-significance = "
        "claim narrows to harm-avoidance + abstention, reported honestly."
    ),
    "nature": (
        "Retrospective aggregate re-analysis of FROZEN read-only contrasts. NOT a blind test. "
        "The per-surface contrasts were already frozen and audited in R6 (gate_increment, "
        "protocol 0393ae21893c942866807afa12d1f7ceb996717fb2e93c14cd21c04a075d4d57); this "
        "pre-registration fixes the aggregate analysis BEFORE computing it. Zero new test "
        "evaluation, zero retraining, zero re-scoring, zero new within-surface bootstrap. "
        "The ONLY new randomness is the surface-level cluster bootstrap with the frozen seed "
        "below. CPU only."
    ),
    "four_qa": {
        "q1_specific_failure_point": (
            "SOTA_ROOTCAUSE U: no pre-registered aggregate gated-vs-always-proxy test exists; "
            "all net-increment evidence is per-surface. Oracle-match 10/12 does not "
            "distinguish the gate from always-proxy (also 10/12)."
        ),
        "q2_worth_studying_without_method": (
            "Yes: whether a deployment gate has aggregate net value over simply always "
            "trusting the proxy is the core deployment question. A null aggregate result is "
            "itself decision-relevant: it bounds the claim to harm-avoidance + abstention."
        ),
        "q3_mechanism": (
            "Two-arm selector structure: on each surface gated is identically one blind arm, "
            "so gated-minus-always-proxy is exactly 0 on the 10 trust-primary surfaces; the "
            "only non-zero differences are eTIS (harm avoidance, -559.678) and GB1 (wrong "
            "arm, +1.053). The sign test is scale-free but its effective n is the number of "
            "non-zero surfaces (n_eff=2 -> two-sided p floor 0.5). The raw mean is dominated "
            "by the eTIS regret scale; a normalized scale and leave-one-out sensitivities "
            "are pre-registered to expose this."
        ),
        "q4_new_falsifiable_predictions": "P1-P5 below, frozen before computation.",
    },
    "population": {
        "surfaces": DEPLOYED,
        "n": 12,
        "source": "gate_increment per_surface.json deployed==true (v3.2 deployed set).",
    },
    "inputs_sha256": {
        GI + "/results/per_surface.json":
            "41d4ffe51206277028fd086601d28863357aaba849392a090f20f802e6925f11",
        GI + "/results/summary.json":
            "651a8d026f5ebc3a0534f4dc8bd31709b3f7659e5570381b55959db6f25077c1",
        REPO + "/checks/v11_methods/gate_increment_frozen_protocol.json":
            "0393ae21893c942866807afa12d1f7ceb996717fb2e93c14cd21c04a075d4d57",
    },
    "estimand": {
        "paired_difference": (
            "d_i = frozen contrasts.gated_minus_always_proxy.delta (primary) and "
            "gated_minus_always_fallback.delta (same battery), raw BoN-16 regret units; "
            "negative = gated better (lower regret)."
        ),
        "zero_rule": (
            "|d_i| <= 1e-12 counts as an exact structural zero (gated identically equals "
            "the blind arm on that surface); zeros are dropped from sign/Wilcoxon, counted "
            "and disclosed (n_zero, n_eff)."
        ),
        "normalized_scale": (
            "d_norm_i = d_i / random_mean_regret_i (same sign convention); reported x100 as "
            "percentage-point difference of relative regret reduction. Pre-registered "
            "secondary scale because raw regret scales differ by ~3 orders of magnitude "
            "across surfaces (eTIS ~572 vs GBA1 ~0.75)."
        ),
    },
    "tests": {
        "primary": (
            "Exact two-sided sign test on the n_eff non-zero d_i, alpha=0.05: "
            "p = min(1, 2 * sum_{i=0..min(n_neg,n_pos)} C(n_eff,i) / 2^n_eff). "
            "SUCCESS (net gain) requires p < 0.05 AND n_neg > n_pos (direction: gated better)."
        ),
        "secondary_wilcoxon": (
            "Exact two-sided Wilcoxon signed-rank on non-zero d_i (average ranks for tied "
            "|d|; full 2^n_eff sign enumeration, no normal approximation): "
            "p = min(1, 2*min(P(W+<=w), P(W+>=w))). Reported with W+/W-; scale-sensitive, "
            "hence secondary."
        ),
        "mean_ci": (
            "Mean paired difference with surface-level cluster bootstrap: clusters = "
            "surfaces; resample n surfaces with replacement, B=10000, "
            "rng = numpy.random.default_rng(20261204), "
            "idx = rng.integers(0, n, size=(B, n)), statistic = mean of resampled d; "
            "percentile 95% CI (np.percentile, linear). Computed on raw and normalized "
            "scales with the SAME resample indices. For leave-one-out subsets the rng is "
            "re-seeded with 20261204 and size=(B, n_subset). Frozen deltas are treated as "
            "fixed observations: within-surface uncertainty is NOT propagated; the CI is "
            "descriptive/secondary and the primary verdict is governed by the sign test."
        ),
        "per_surface_sign_table": (
            "Required output: per surface d_proxy, d_fallback, frozen CI95/p, sign "
            "(better/worse/zero), normalized d."
        ),
    },
    "sensitivities": {
        "loo_gb1": (
            "REQUIRED: drop scenario_gb1 (the only surface where gated is significantly "
            "WORSE than always-proxy), re-run the full gated-minus-always-proxy battery on "
            "the remaining 11 surfaces."
        ),
        "loo_etis": (
            "Secondary: drop etis_tie (dominates raw magnitude), re-run the "
            "gated-minus-always-proxy battery on 11 surfaces; exposes single-surface "
            "dependence of the raw-mean CI."
        ),
    },
    "predictions": {
        "P1_proxy_aggregate_net_gain": (
            "Primary sign test gated-minus-always-proxy significant (p<0.05) in favor of "
            "gated. POWER CEILING DISCLOSED BEFORE COMPUTE: 10/12 surfaces are structural "
            "zeros, n_eff=2, minimum achievable two-sided p = 0.5, so P1 cannot be met "
            "regardless of the observed signs; this is a structural property of two-arm "
            "gating, not a tuning choice."
        ),
        "P2_fallback_aggregate_net_gain": (
            "Primary sign test gated-minus-always-fallback significant (p<0.05) in favor "
            "of gated (n_eff=10: 9 negative, 1 positive)."
        ),
        "P3_gb1_loo_no_flip": (
            "Leave-one-GB1-out does NOT make gated-minus-always-proxy significant "
            "(n_eff=1, two-sided p=1.0); the aggregate null is not driven by GB1 alone."
        ),
        "P4_etis_dominance": (
            "The raw-mean gated-minus-always-proxy point estimate is negative only because "
            "of eTIS; leave-one-eTIS-out flips the raw mean to positive (GB1 remains)."
        ),
        "P5_falsification_claim_rule": (
            "If P1 is unmet, the claim MUST narrow to harm-avoidance (eTIS rejection of a "
            "harmful proxy) + abstention; no aggregate 'better than always-proxy' claim is "
            "permitted. Report honestly either way; no threshold tuning after compute."
        ),
    },
    "decision_rule": (
        "verdict_proxy = 'net_gain' iff P1 met else 'no_aggregate_net_gain_claim_narrowed'. "
        "verdict_fallback likewise from P2. Wilcoxon/mean-CI disagreements with the primary "
        "sign test are reported, not used to override it."
    ),
    "disclosures_mandatory": [
        "Retrospective, NOT blind; aggregate re-analysis of R6-frozen contrasts; zero new test evaluation.",
        "Structural identity: gated == one blind arm per surface -> 10/12 exact zeros vs always-proxy; sign-test n_eff=2, two-sided p floor 0.5 (power ceiling frozen before compute).",
        "eTIS raw regret scale (~560) dominates the raw mean; normalized scale + LOO-eTIS pre-registered.",
        "Surfaces are heterogeneous tasks/scales; surface-level bootstrap treats frozen deltas as fixed; within-surface uncertainty not propagated; CI descriptive, sign test primary.",
        "GB1 negative is real (jitter-stable, R6/R7 repeated-split 0/20); LOO-GB1 reported, not used to hide it.",
        "Non-significant P1 -> claim narrows to harm-avoidance + abstention (pre-registered branch).",
        "This analysis cannot substitute for the missing prospective dual-informative-arm surface (R11 C / P0-1).",
    ],
    "compute": "CPU only; frozen read-only JSON; pandas round_trip in verification; no GPU.",
    "verification": (
        "Three rounds: R1 main run (exact math.comb sign test + full-enumeration Wilcoxon + "
        "numpy bootstrap); R2 remote independent pure-Python (Fraction binomial + "
        "independent rank/enumeration + independent high-B bootstrap cross-check); R3 local "
        "scipy.stats.binomtest/wilcoxon + pandas round_trip + independent code path."
    ),
}

with open(OUT, "w") as f:
    json.dump(proto, f, indent=1, ensure_ascii=False, sort_keys=True)
    f.write("\n")
sha = hashlib.sha256(open(OUT, "rb").read()).hexdigest()
with open(os.path.join(HERE, "protocol_sha256.txt"), "w") as f:
    f.write(sha + "\n")
print("frozen protocol:", OUT)
print("SHA-256:", sha)