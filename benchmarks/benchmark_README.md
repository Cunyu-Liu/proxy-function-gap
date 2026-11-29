# Functional-regret equal-budget benchmark + RGS harness (v1)

Reusable acceptance-standard toolkit released with the RGS methods paper.

## Harness
`src/proxy_function_gap/rgs.py` provides model-agnostic, CPU-only primitives:
- `tail_recall(labels, scores)` — unified top-decile tail reliability
- `bon_random_regrets(labels, scores, ids, seeds, cap)` — equal-budget BoN-B vs RandomN realized regrets (nested PCG64 prefixes; lexicographic tie rule)
- `cluster_bootstrap_ci(per_cluster_values, replicates, seed)` — percentile 95% CI + two-sided sign p over biological clusters
- `rgs_gate(dev_labels, dev_primary, dev_fallback, dev_ids, seeds)` — the pre-registered held-out gate (tail-recall AND regret conditions); returns (trusts, audit)

## Benchmark manifest
`benchmarks/functional_regret_benchmark_v1.json` lists 11 surfaces (mRNA / protein / gene therapy / enzyme), each with endpoint, cluster unit, frozen protocol path and result path, plus the baseline family and the acceptance rule.

## Acceptance rule
A proxy is accepted on a surface only if its equal-budget BoN-B regret beats RandomN with the cluster-bootstrap 95% CI excluding zero AND a pre-registered material magnitude. The RGS gate decides trust-vs-fallback on held-out dev data (fallback trained on train only; dev unseen by both).

## Reproduce
Each surface's frozen protocol (SHA-256 hashed before computation) specifies split, seeds, cap, bootstrap unit and success/failure rule. Independent recomputation rounds re-derive primary estimands from raw artifacts; delivery rounds check reported numbers against frozen summaries. See `checks/v11_methods/` and `paper1_v11_verification/`.

## Licenses
Raw public datasets remain under their original licenses; only derived scores, protocols and metrics are released here.
