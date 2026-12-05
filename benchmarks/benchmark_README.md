# Functional-regret equal-budget benchmark + RGS harness (v1, manifest extended to 18 surfaces)

Reusable acceptance-standard toolkit released with the RGS methods paper.

## Harness
`src/proxy_function_gap/rgs.py` provides model-agnostic, CPU-only primitives:
- `tail_recall(labels, scores, fraction, min_k, *, ids, tie_robust)` — unified top-decile tail reliability
- `bon_random_regrets(labels, scores, ids, seeds, cap, *, tie_robust)` — equal-budget BoN-B vs RandomN realized regrets (nested PCG64 prefixes; lexicographic tie rule)
- `cluster_bootstrap_ci(per_cluster_values, replicates, seed)` — percentile 95% CI + two-sided sign p over biological clusters
- `rgs_gate(dev_labels, dev_primary, dev_fallback, dev_ids, seeds, cap, *, tie_robust)` — the pre-registered held-out gate (tail-recall AND regret conditions); returns (trusts, audit)
- `tie_robust(scores)` / `ROUND_DECIMALS` — the frozen tie-robust score caliber (round to 1e-9)

Two calibers, both matching frozen run scripts:
- **legacy (default, backward compatible)** — raw scores, stable argsort / `(id, row)` BoN tie-break, as in `checks/v11_methods/run_rgs_multisurface.py`.
- **tie-robust (`tie_robust=True`, requires `ids`)** — scores rounded to 9 decimals with deterministic `(-score, id, row)` keys in both tail recall and BoN selection, identical to `checks/v11_methods/esm_common.py` used by the frozen ESM/v3 tie-robust runs. Degenerate near-constant arms collapse to one round-9 group so selection follows the id key instead of float noise (id-artifact protection). Unit tests in `tests/test_rgs_tie_robust.py` prove byte-level agreement with the frozen caliber and backward compatibility of the default.

## Benchmark manifest
`benchmarks/functional_regret_benchmark_v1.json` (version 1.1, extended 2026-12-04) lists **18 evaluation surfaces** = the 17-surface v3.1 diagnostic main table + the 18th analysis-prospective surface (eTIS GSE324577 RiboScan_HEK_library4-sublibrary1). Each surface carries its frozen protocol, an authoritative frozen summary pointer (`rgs_summary`, team-store relative to `summary_root`) with a live-verified **SHA-256**, a `row_key` for multi-surface summaries, and additional frozen pointers where a later batch revised the caliber (HEK v4 precision revision; RBM20 v2/35M counter-evidence; ESM scale ablation; architecture upgrade; GB1 repeated-split negative result). The former `tem1_amp` entry is retained under `historical_surfaces` (not part of the paper's 17/18-surface caliber).

Caliber disclosures (must travel with any citation):
- All surfaces are retrospective / non-blind; **no publication-prospective blind test exists**. The 18th surface is analysis-prospective (protocol frozen before label access, not before download/publication).
- Deployment headline is the v3.2 abstention caliber: **12/12 deployed surfaces significant vs equal-budget RandomN (weak baseline) and 7/12 material (>=10%, project-internal anchor)**; 4 abstentions (2 correct intrinsic-null, 2 disclosed conservative costs).
- Strong fixed-arm facts: gated beats always-fallback 5/12 and always-proxy 1/12; significantly worse than always-proxy on GB1 (+1.053, p=0.0008, 30.77pp); oracle matching 10/12 does not distinguish gated from always-proxy.
- HEK main-table row is v1; the current precision caliber is v4 (K=1000, 8.65% p=0.0004, non-blind, no-escalation). RBM20 v1 citations must carry v2/35M counter-evidence. eTIS library1 73.75% is ceiling separation (62.3% censoring), not within-gate discrimination.

## Acceptance rule
A proxy is accepted on a surface only if its equal-budget BoN-B regret beats RandomN with the cluster-bootstrap 95% CI excluding zero AND a pre-registered material magnitude. The RGS gate decides trust-vs-fallback on held-out dev data (fallback trained on train only; dev unseen by both). Significance = CI excluding zero AND sign-p<0.05; material = rel>=10% (internal anchor below the weakest historical positive scenario 17.7%, not a field standard). Beating RandomN does not imply beating strong fixed arms.

## Reproduce
Each surface's frozen protocol (SHA-256 hashed before computation) specifies split, seeds, cap, bootstrap unit and success/failure rule. Independent recomputation rounds re-derive primary estimands from raw artifacts; delivery rounds check reported numbers against frozen summaries. See `checks/v11_methods/` and `paper1_v11_verification/`. Manifest extension protocol: team store `paper1_engineering_compliance_v1/protocol/ENGINEERING_COMPLIANCE_PROTOCOL_20261204.md` (SHA-256 recorded in the manifest).

## Licenses
Raw public datasets remain under their original licenses; only derived scores, protocols and metrics are released here. GBA1 CC0; RAD51D article CC BY-NC-ND 4.0; RBM20 CC BY 4.0; the GEO surfaces (eTIS/GSE349290/GSE304851) carry no explicit data license and are not claimed as CC0.