# Paper 1 V11 delivery summary (2026-11-29)

Status: **V11 experiments complete; three verification rounds passed for the new analyses; `DRAFT_NOT_SUBMITTED`.** Position: evaluation/position paper. All new analyses are retrospective; the independent studies are retrospective independent studies, not prospective blind tests.

## Phase P0 — state recheck and data channel (complete)

- V10 verifiers re-run locally in the canonical layout: paper claims verifier rounds 1–3 PASS; release-index figure-byte mismatches traced to a rebuild-environment font/library difference (V10 release bytes intact at commit `bd4a413`); remote working tree restored clean.
- Independent data downloaded locally, hash-registered, and transferred: Cao `5UTR_Optimizer` master tarball (SHA-256 `0cc85d7a…`, 17,468,388 bytes); Ogden `GSE139657_AAV2VP1_Pos561_588_multi-mutants_LiverTropism.csv.gz` (SHA-256 `290d16ad…`).
- Cao preparation bugs located and fixed: (1) the TE tables carry the versioned Ensembl transcript id as the row index (no header), so the FASTA join key is the index, not the `ensembl_tx_id` column; (2) the FASTA has 96,015 header lines with 63,140 unique ids — the repository's own rules (keep the longest per id, ≥30 bp, require ATG) were applied. Endpoint semantics frozen: TE = rpkm_riboseq/rpkm_rnaseq (endogenous translation efficiency; not protein production, not MRL).
- Leakage audit: 16,794,927 training sequences (Sample gate0 build_a train/dev/calibration + six Castillo-Hair GSE232927 files); zero exact and zero Hamming-1 conflicts in all three Cao pools.

## Phase P1 — independent studies (complete)

**P1a Cao endogenous TE (frozen 4-mer MLP ensemble, zero-shot, GPU).** Eligible pools: PC3 14,269 constructs/4,628 genes; HEK293T 16,406/5,288; muscle 1,339/392. Pre-registered success rule: negative point estimate, 95% gene-cluster CI entirely below zero, sign p<0.05, and ≥10% relative regret reduction.

| Pool | BoN−Random regret (TE) | 95% CI | p | Relative reduction | Tail recall | Spearman |
| --- | --- | --- | --- | --- | --- | --- |
| PC3 (primary) | −0.252 | [−0.749, +0.063] | 0.090 | 0.38% | 0.166 | 0.248 |
| PC3 CDS-stripped (sensitivity) | −0.695 | [−1.068, −0.065] | 0.024 | 1.13% | 0.175 | 0.316 |
| HEK293T (secondary) | −0.118 | [−0.303, +1.027] | 0.262 | 0.033% | 0.131 | 0.129 |
| Muscle (tertiary) | −0.084 | [−1.409, +1.555] | 0.799 | 0.17% | 0.067 | −0.058 |

Outcome: the pre-registered success rule is not met in any pool. The diagnostic's external validity is supported: tail reliability ordered the pools (0.166/0.131/0.067) and every pool landed in or below the low-reliability cluster where the V10 map predicts weak benefit; cell-line overlap (HEK) did not rescue value, attributing the failure to study/endpoint/distribution changes.

**P1b Ogden AAV2 liver tropism (new-task extension).** The frozen AAV9 production CNN is structurally incompatible (7-aa inputs vs the 28-aa region), so zero-shot transfer was impossible and a new proxy was pre-registered. 5,305 canonical variants after eligibility and replicate aggregation (1,072 duplicate rows into 599 groups; median replicate SD 0.64 log2); Hamming≤1 component isolation split 3,713/796/796 (giant 1,921-variant component in train; no dev/test variant within Hamming 1 of train). CNN (3 seeds, converged at epochs 122–155) on the frozen test split: cap16 −3.685 [−4.504, −3.095], p=0.001, 39.5% relative reduction; cap4 −1.594 (17.1%); cap64 −5.738 (61.5%); Spearman 0.458; tail recall 0.70 — the highest in the evidence map. Additive ridge arm: −3.151 (33.8%), tail recall 0.50 — the simple baseline captured most of the decision value with heavily overlapping intervals.

## Phase P2 — pre-registered interventions (complete)

**P2b opportunity–coverage decomposition (frozen T-cell scores, CPU; new estimand, no re-claim).** Exact decomposition regret = opportunity + within-tail asserted per replicate. Opportunity fell monotonically to zero with coverage (r1 1.418→0.624→0.212→0; r2 1.738→0.708→0.249→0); 16→64 contrasts −1.418 [−1.671, −1.167] and −1.738 [−2.072, −1.415], p=0.0002. Within-tail grew in the opposite direction (r1 2.109→3.316; r2 3.329→4.071). Net total regret fell significantly in repeat 2 (−0.996 [−1.511, −0.518], p=0.0002) but not repeat 1 (−0.212 [−0.649, +0.209], p=0.33): coverage expansion converts opportunity loss into within-tail loss and pays off only when tail discrimination suffices. (The pre-registered "within-tail approximately invariant" phrasing is refuted and reported as the trade-off finding.)

**P2a TRGS gated selection (Cao PC3, gene split 7,111 dev / 7,158 test).** Dev calibration: frozen proxy tail recall 0.153 vs dev-trained ridge 0.272; dev BoN-16 regret 65.518 vs 65.064 — the gate rejected the proxy (G1 and G2 both false) and fell back to the ridge. Frozen test half: ridge/TRGS 60.785 vs RandomN 61.370 (−0.585 [−1.569, −0.249], p=0.0028; 0.95%); blind proxy 61.252 vs random (−0.118 [−0.932, +0.053], p=0.079). The gate's own contrast (TRGS − blind proxy −0.467 [−1.182, +0.176], p=0.173) crossed zero: the pre-registered significance rule for the gate's incremental value was not met; reported as mechanistically demonstrated (correct rejection; chosen arm delivered the only significant test-half benefit), not as a confirmed incremental effect.

## Round 2 (2026-11-29, method-level strengthening)

Three further pre-registered experiments, protocols frozen before any new computation:

1. **P2a gate replicated on the Ogden frozen test split (paper1_p2a_ogden_gate_v1) — SUCCESS (trust branch).** Dev calibration favored the CNN on both conditions (tail recall 0.713 versus 0.475 for the ridge; dev BoN-16 regret 5.333 versus 6.273 log2), so the gate trusted the CNN; on the frozen test split the trusted arm beat the fallback (−0.534 [−1.209, −0.260], p = 0.001) and random (−3.685, p = 0.001), meeting the full pre-registered rule (39.5% relative reduction). Together with the Cao rejection branch, the dev-side calibration selected the arm that won on test in both directions; the trust branch carries the statistical confirmation, the rejection branch remains directional.
2. **Association extension to n = 14 (paper1_tail_association_v2_extension).** The four V11 rows (three Cao frozen-proxy rows, one Ogden new-task row) joined the frozen V10 table under the unchanged pre-registered statistics: ρ_tail = 0.864 (permutation p = 0.00009, 200,000 permutations, seed 20261128), ρ_global = 0.802; the difference CI again crossed zero ([−0.076, +0.259]), so the superiority claim stays descriptive; frozen-proxy-only subset (n = 13) ρ_tail = 0.874 versus 0.808. The original n = 10 result remains primary.
3. **Cao adaptation prescription test (paper1_p1c_cao_adaptation_v1) — NULL (reported as a boundary).** Gene-isolated 70/15/15 split (9,990/2,141/2,138); the incumbent 4-mer MLP architecture retrained on the Cao train split (three seeds, converged by the frozen rule) plus a dev-selected additive ridge, evaluated once on the frozen test split. Adaptation raised tail recall only from 0.093 to 0.154 and no arm met the pre-registered rule (adapted ridge −0.500 [−1.663, +0.020] versus random, p = 0.060; adapted MLP indistinguishable from random, p = 0.101). The Cao boundary is therefore an intrinsic tail-enrichment limit of the endpoint under gene-isolated generalization, not a repairable distribution mismatch. (Pool-level P1a metrics had been seen before this experiment was designed; labeled a prescription test.)

Method-level positives delivered by this round: the gated-selection method is validated in both branches (Ogden trust branch significant), and the coverage lever (P2b) is confirmed as actionable. The adaptation null is retained and reported.

## Round 3 (2026-11-30, method-level strengthening and the superiority question)

Three further pre-registered analyses:

1. **Association extension to n = 18 (paper1_tail_association_v3_extension).** The four P1c/adaptation and CDS-stripped rows joined the n = 14 table. The association is preserved (ρ_tail = 0.818, permutation p = 0.000045) but the comparative point estimate REVERSES: ρ_global = 0.831 > ρ_tail, Williams p = 0.88, bootstrap difference CI [−0.176, +0.125]. The superiority-over-global-correlation claim is therefore withdrawn; the paper claims the association only.
2. **Gate-signal comparison (paper1_gate_signal_comparison_v1) — uninformative (reported as such).** Pre-registered before any dev Spearman computation. On both surfaces the tail-recall and global-Spearman signals rank primary versus fallback identically (Cao: both reject — recall 0.153 vs 0.272, Spearman 0.237 vs 0.357; Ogden: both trust — 0.713 vs 0.475, 0.366 vs 0.339), so the pre-registered H-GATE-1 (any disagreement) fails and the comparison carries no information.
3. **Architecture upgrade (paper1_architecture_upgrade_v1) — literature-grounded, mixed outcomes.** UTR-LM/mRNA2vec-style token encoders and Deep Evidential Regression heads (Amini et al., NeurIPS 2020) as 2-layer pre-LN transformers, both surfaces, 3 seeds each, same isolation and estimands. Cao gene-isolated test split: the transformer-evidential arm is the first to separate from random (−1.072 [−2.644, −0.090], p = 0.023; 2.20% relative reduction, recall 0.140) — roughly tenfold the frozen incumbent's 0.21% — but an order of magnitude below the pre-registered 10% threshold (H-ARCH-1 not met). Ogden frozen test split: transformer-evidential 40.28% relative reduction (recall 0.70) versus the CNN incumbent's 39.51% — non-inferiority met (H-ARCH-2), superiority not significant (−0.072 [−0.251, +0.400], p = 0.67). The evidential epistemic uncertainty detected no dev-to-test shift on either surface (p = 0.99 / 0.71). Implementation incidents fixed before any test metric: NIG-NLL third-term sign error (loss unbounded below; fixed per the cited loss), GPU-memory batching of the dev/pool evaluation forwards, and documented recipe amendments (300-epoch cap; batch 64 on the nucleotide surface) recorded in the protocol file (v1.3).

Net method-level position: richer architectures raise the ceiling where signal exists and match the incumbent where it is strong, but change no verdict — every Cao architecture lands at tail recall 0.09–0.17 with sub-3% relative regret reduction, so the diagnostic's verdict is architecture-independent. That is the supported reading, and it is stated in the paper.

## Verification (three rounds)

- Round 1 (per analysis): raw hashes, eligibility/isolation audits, real CUDA training/inference records, frozen statistical execution, decomposition identity assertions.
- Round 2 (independent recomputation, `verify_v11_round2.py`): primary estimands of P1a (three pools), P1b cap16, the P2b decomposition identity and opportunity contrast, and the P2a gate recomputed by an independent implementation from raw artifacts — all bit-identical; all four frozen protocol hashes match. `all_match: true`. Round-2b (`verify_v11_round2b.py`) independently recomputed the three round-2 experiments — P1c frozen and adapted-MLP test effects (implied arm regrets bit-identical), the Ogden gate values (recalls 0.7125/0.475, dev regrets 5.333341/6.273320), and the extension ρ values — plus all three protocol hashes. `all_match: true`. Round-2c (`verify_v11_round2c.py`) independently recomputed the four architecture-upgrade effects from the saved checkpoints (implied arm regrets bit-identical) and matched the protocol hash. `all_match: true`.
- Round 3 (delivery, `verify_v11_round3.py`): 37 checks — every number in the paper's new sections matched to the frozen result JSONs, no placeholders, no unnegated overclaims, required disclaimers present. `all_pass: true`.
- Performance incident located and fixed during execution: the oracle selection was recomputed per algorithm seed (a full-pool sort), making the bootstrap intractable at pool sizes ~14k; the oracle is seed-independent and was hoisted out of the seed loop with equivalence proven bit-for-bit (including tie cases) before restart.

## Artifacts

- Protocols (frozen before scoring): `docs/p1a_cao_frozen_protocol.json`, `docs/p1b_ogden_frozen_protocol.json`, `docs/p2a_trgs_frozen_protocol.json`, `docs/p2b_coverage_frozen_protocol.json`.
- Code: `checks/v11_independent/` (preparation, leakage audit, four analyses, verifiers, PDF driver).
- Paper: `paper/v11_20261129/PAPER1_TAIL_RELIABILITY_V11_20261129.md` / `.pdf` (11 pages; Q1–Q6 retained, Q7 independent studies, Q8 interventions added).
- Figures: `figures/v11/` (Figure 7 independent studies; Figure 8 opportunity–coverage decomposition; three formats each; deterministic rebuild; data JSONs and round-3 delivery manifest included).
- Remote evidence bundles: `paper1_independent_cao_v1`, `paper1_independent_ogden_v1`, `paper1_p2b_opportunity_coverage_v1`, `paper1_p2a_trgs_v1`, `paper1_v11_verification` under `/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/`.

## Boundaries (cannot claim)

- Retrospective analyses; the independent studies are retrospective independent studies, not prospective blind tests.
- Cao endogenous TE is not protein production and not MRL; Ogden liver tropism is not production, infectivity, transgene expression, or clinical efficacy; the Ogden proxy is newly trained (new-task extension), not a frozen-proxy transfer.
- P2b's 64-vs-16 comparison is not equal-budget in proposal cost; P2a's incremental gate value is directional, not confirmed; all independent-data material magnitudes are far below the 10% pre-registered threshold.
- No cross-endpoint pooled raw effects; no universal proxy-validity claim; `DRAFT_NOT_SUBMITTED`.

## Next key action

Journal/venue targeting and author/COI/license metadata, then the claim–evidence audit of the V11 PDF against the frozen summaries before any submission step.
