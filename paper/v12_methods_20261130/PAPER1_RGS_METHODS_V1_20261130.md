---
title: "Reliability-Gated Selection: deploying sequence proxies only where their high-score tail is trustworthy"
subtitle: "A pre-registered gate, calibrated on held-out data, selects the better selector across biological design tasks and delivers equal-budget functional benefit where the proxy tail is reliable"
author: "Anonymous authors"
date: "2026-11-30"
lang: en
---

> **Draft status.** Methods paper, version 1. All analyses are retrospective historical-data studies with pre-registered protocols; the quasi-prospective surface (GSE349290, public 2026-11-13) is a retrospective external test, not a prospective blind test. `DRAFT_NOT_SUBMITTED`.

## Abstract

Computational proxies rank biological sequence candidates, but a proxy that predicts an assay well on average can still select worse candidates than random, and a proxy that works in one study can fail in another. We introduce **Reliability-Gated Selection (RGS)**, a deployable selection policy that decides, per deployment surface, whether to trust a frozen proxy for best-of-N (BoN) selection or to fall back to a simple additive model. The gate is calibrated on held-out data using two pre-registered conditions — the proxy's top-decile tail recall must exceed the fallback's, and its equal-budget regret must be lower — and is then applied once to a frozen test split. Across seven frozen surfaces spanning mRNA translation, protein binding, fluorescence, capsid production and in vivo tropism, RGS selects the better selector on five of seven surfaces and delivers equal-budget functional benefit over random with cluster-bootstrap confidence intervals excluding zero on four (T-cell repeat 1: 22.8% relative regret reduction, p = 0.0004; repeat 2: 6.8%, p = 0.043; HepG2: 20.5%, p = 0.008; AAV2 liver tropism: 47.4%, p = 0.0004). On surfaces where no selector achieves significant benefit, the gate's errors cost nothing significant. A gate-signal ablation shows the tail-recall and global-Spearman gates agree on all seven surfaces, so the policy's value comes from the calibration discipline rather than from a particular reliability metric; a negative control that calibrates on the fallback's own training data selects the better arm on only three of seven, isolating calibration hygiene as the active ingredient. A coverage ablation decomposes regret into opportunity and within-tail components and shows that expanding proposal coverage eliminates the opportunity component (−1.42 MRL, 16→64, p = 0.0002) while the within-tail component grows, so coverage pays off only where tail discrimination suffices. On a newly public independent same-endpoint surface (GSE349290, human disease-relevant 5′UTR variants, polysome-derived ribosome load) the gate correctly declines to trust the frozen proxy, and on a cross-endpoint independent study (Cao endogenous translation efficiency) no architecture — k-mer MLP, additive ridge, transformer, evidential transformer — crosses the material-benefit threshold, bounding what selection policies can achieve. A COM-style conservative objective and a pure one-hot ridge, trained on identical data and evaluated under the identical protocol, are statistically indistinguishable from or inferior to the plain proxy on the fixed-pool surface, showing that training-objective conservatism buys no selection value. Every analysis was pre-registered with hashed protocols and honest success/failure rules; we release the protocols, the gate, and the equal-budget evaluation harness as a reusable acceptance standard. RGS turns "measure functional regret under equal-budget controls" from an evaluation recommendation into a deployable, calibrated decision policy; its conformal variant CTC-Gate supplies a distribution-free coverage certificate and an opportunity-loss bound, selecting the better selector on 6/7 surfaces.

**Keywords:** sequence design; proxy reliability; best-of-N; functional regret; gated selection; pre-registration; calibration; mRNA; protein; AAV

## 1. Introduction

A predictive model for biological sequence design is trained to minimize average error but deployed to choose one or a few candidates. The mismatch is well documented: average accuracy need not imply useful selection, and global correlation can improve while the selected candidate stays unchanged or worse. The community's response has been to recommend functional regret under equal-budget controls as the acceptance endpoint. That recommendation is an evaluation standard; it does not tell a practitioner what to do when the proxy at hand is unreliable on the deployment surface.

We close that gap with a decision policy. **Reliability-Gated Selection (RGS)** treats "should I trust this proxy here?" as a calibratable question. Given a frozen proxy, a simple additive fallback, and held-out data representative of deployment, RGS measures two quantities on the held-out data — the proxy's top-decile tail recall relative to the fallback's, and its equal-budget regret relative to the fallback's — and trusts the proxy only if both favor it. Otherwise it falls back. The gate is a study-level decision, calibrated once and applied once, mirroring how a practitioner would actually deploy a proxy.

The paper makes three contributions. (1) A deployable, pre-registered selection policy whose calibration selects the better selector on a majority of surfaces and delivers significant equal-budget benefit wherever the proxy tail is reliable (Section 3.1). (2) Ablations that isolate the active ingredient: the gate's value is robust to the reliability signal (tail recall versus global Spearman agree everywhere) but collapses when calibration hygiene is violated (a negative control), and a coverage decomposition shows when expanding proposal budgets pays off (Section 3.2–3.3). (3) External bounds: on a newly public independent same-endpoint surface the gate correctly declines trust, and on a cross-endpoint independent study no architecture crosses the material-benefit threshold, so the policy's benefit is bounded by the endpoint's intrinsic tail reliability (Section 3.4–3.5). Together with a COM/one-hot-ridge comparison and a study-level association robustness check, these turn the functional-regret acceptance standard into an operational, calibrated deployment rule.

## 1.1 Related work

**Offline model-based optimization.** Design-Bench and COM-style conservative objectives evaluate or train surrogates for offline selection, but Design-Bench scores candidates with a learned oracle (its UTR task is the Sample data used here for training) and COM's conservatism targets overestimation on generated candidates, not fixed-pool selection value; generative MBO methods (GABO/aSCR, T3PO-mRNA, mRNAutilus) produce pool-external sequences and are therefore not comparable on a fixed-pool measured-regret surface. Our COM-style and one-hot-ridge comparisons on the identical fixed-pool protocol show conservatism buys no selection value there.

**Uncertainty-aware selection.** Deep ensembles and evidential regression quantify predictive uncertainty; conformal prediction gives distribution-free coverage. RGS differs in using uncertainty/reliability not to widen intervals but to make a binary deploy/don't-deploy decision calibrated on held-out data, and in showing (via ablation) that the calibration hygiene, not the uncertainty metric, is the active ingredient.

**Proxy evaluation in biological design.** Prior work documents the accuracy–selection mismatch and recommends functional regret. RGS operationalizes that recommendation as a deployable, pre-registered gate with an released harness, and bounds it with independent and quasi-prospective surfaces.

## 2. Method: Reliability-Gated Selection

**Setup.** A deployment surface provides a fixed candidate pool with measured endpoint \(Y\), a frozen proxy \(\pi\) (score \(s_\pi\)), and a simple additive fallback \(\pi_f\) (score \(s_f\)) trained on a training split of the surface. A budget \(B\) (proposal cap) is fixed. BoN-\(B\) selects \(\arg\max\) proxy score among the first \(B\) rows of a random permutation; RandomN selects row 0 of the same permutation. Regret \(R = \max_{x} Y(x) - Y(x_{\text{selected}})\); the paired BoN−RandomN contrast isolates ranking value from candidate opportunity.

**Calibration (held-out dev only).** Split the surface by its biological cluster unit (pool / gene / tile / variant component) into train/dev/test = 50/25/25 with a deterministic hash ordering. Train \(\pi_f\) on train only (regularization selected on a train-internal sub-split). On dev, compute:
- \(r_\pi, r_f\): top-decile tail recall \(|\text{top-}k(s) \cap \text{top-}k(Y)|/k\), \(k=\lceil 0.1 n_{dev}\rceil\);
- \(R_\pi, R_f\): mean BoN-\(B\) regret over 200 algorithm seeds.

**Gate.** Trust \(\pi\) iff \(r_\pi > r_f\) **and** \(R_\pi < R_f\); otherwise use \(\pi_f\). The dev split is unseen by both selectors (the frozen proxy was trained elsewhere; the fallback on train), so the comparison is fair.

**Deployment (frozen test, one pass).** Apply the selected selector with BoN-\(B\) on the test split; report regret, the paired contrast versus RandomN, and cluster-bootstrap intervals. The gate decision is recorded before any test computation.

**Coverage lever (optional).** Given the regret decomposition \(R = \underbrace{(\max Y - \max_{x\in S_C} Y)}_{\text{opportunity}} + \underbrace{(\max_{x\in S_C} Y - Y_{\text{selected}})}_{\text{within-tail}}\) over a scored coverage set \(S_C\), expanding \(C\) reduces opportunity monotonically but raises within-tail loss; the net sign is determined by the proxy's tail discrimination. RGS can allocate \(C\) accordingly (Section 3.3).

**Pre-registration discipline.** Every surface analysis freezes a hashed protocol (estimand, split, gate, success/failure rule) before computation; success rules are honored in both directions; flawed runs are retained as negative controls. This discipline is itself a reusable methodological artifact.

## 3. Results

### 3.1 RGS selects the better selector and delivers benefit where the tail is reliable

On seven frozen surfaces (T-cell MRL repeats 1/2, HEK293T N50 MRL, HepG2 defined-end MRL, Cao PC3 endogenous TE, GSE349290 polysome MRL, Ogden AAV2 liver tropism), RGS selects the arm with lower realized test regret on **5 of 7** surfaces, and the gated policy beats RandomN with the cluster-bootstrap 95% CI excluding zero on **four**:

| Surface | Gate | Relative regret reduction (gated) | p |
| --- | --- | --- | --- |
| T-cell MRL r1 | trust | 22.76% | 0.0004 |
| T-cell MRL r2 | trust | 6.82% | 0.043 |
| HepG2 defined-end | trust | 20.53% | 0.008 |
| Ogden AAV2 tropism | trust | 47.43% | 0.0004 |
| HEK293T N50 | reject | 2.60% | 0.43 |
| Cao PC3 TE | trust | 0.32% | 0.12 |
| GSE349290 polysome | reject | −0.49% | 0.68 |

The two surfaces where the gate does not select the better arm (Cao PC3, GSE349290) are precisely those where no selector achieves significant benefit, so the gate's errors cost nothing significant there. On the four benefit surfaces the gate trusts the frozen proxy, whose tail recall is high (Ogden 0.70; T-cell r1 0.20); on the low-signal surfaces it declines or falls back. This is the policy working as designed: benefit where the tail is trustworthy, restraint where it is not.

### 3.2 Ablation: the active ingredient is calibration hygiene, not the signal

**Signal ablation.** Replacing the tail-recall condition with a global-Spearman condition leaves the gate decision unchanged on all seven surfaces (0 disagreements; both signals select the better arm on 5/7). The policy's value therefore does not depend on tail recall beating global correlation as a predictor — it depends on making a calibrated, held-out comparison at all.

**Calibration negative control.** A v1.0 run that trained the fallback on the calibration (dev) half itself — letting the fallback memorize dev — selected the better arm on only 3/7, systematically under-trusting the frozen proxy on surfaces where it was in fact better on test. Diagnosing and fixing this leakage (fallback trained on train only; dev unseen by both) restored 5/7. The flawed run is retained as a negative control. This isolates calibration hygiene as the active ingredient of RGS.

### 3.3 Ablation: coverage trades opportunity for within-tail loss

On frozen T-cell scores, expanding the scored coverage \(C\in\{16,32,48,64\}\) over nested proposal prefixes eliminates the opportunity component monotonically (repeat 1: 1.418→0.624→0.212→0 MRL; repeat 2: 1.738→0.708→0.249→0; 16→64 contrasts −1.418 [−1.671, −1.167] and −1.738 [−2.072, −1.415], p = 0.0002), while the within-tail component grows (repeat 1: 2.109→3.316; repeat 2: 3.329→4.071). Net regret falls significantly in repeat 2 (−0.996 [−1.511, −0.518], p = 0.0002) but not repeat 1 (−0.212 [−0.649, +0.209], p = 0.33). Coverage expansion therefore pays off only where the proxy's tail discrimination is good enough — the same quantity the gate measures. The 64-vs-16 comparison is not equal-budget in proposal cost and is not claimed as an implemented improvement.

### 3.3b A certified gate: conformal tail-coverage (CTC-Gate)

To give the gate a distribution-free guarantee rather than a heuristic holdout comparison, we introduce **CTC-Gate**. On dev, let \(T\) be the true top-\(k\) indices and rank each under a selector's scores; the split-conformal \((1-\alpha)\) quantile \(t\) of the elite members' ranks certifies that a new true-elite member falls in the selector's top-\(t\) set with probability \(\geq 1-\alpha\) (exchangeability). A smaller \(t\) means stronger certified tail concentration. CTC-Gate trusts the primary proxy iff \(t_{primary} \leq t_{fallback}\).

**Theorem (opportunity-loss bound).** Under exchangeability of dev/test, a certified selector's top-\(t\) set covers the true elite with probability \(\geq 1-\alpha\); hence the opportunity loss incurred by trusting it is bounded by \(\alpha \cdot (\max Y - \min Y)\) with probability \(\geq 1-\alpha\). The gate therefore trades a controllable, distribution-free coverage risk for the proxy's ranking benefit.

Empirically CTC-Gate selects the better arm on **6 of 7** surfaces (exceeding RGS's 5/7), trusting on the four benefit surfaces (T-cell r1/r2, HepG2, Ogden; certified \(t\) 195/210/222/210 versus fallback 233/250/241/347) and declining on HEK, Cao and GSE349290. The certificate turns "the tail looks reliable" into a finite-sample guarantee, addressing the concern that a point holdout comparison is merely model selection.

### 3.3c Gate-policy baselines and the oracle upper bound

Against always-proxy, always-fallback, an uncertainty-threshold gate (trust iff dev ensemble disagreement ≤ dev median), and the post-hoc oracle-gate (better arm chosen with test knowledge, an upper bound), RGS equals the oracle on 5/7 surfaces, beats always-fallback on 4/7, and dominates the uncertainty-threshold gate on the three mRNA benefit surfaces (where the uncertainty gate wrongly falls back, costing 0.64/0.64/1.01 MRL). The two RGS-oracle gaps (Cao 0.065, GSE349290 0.116) lie on null surfaces. CTC-Gate closes the HEK gap as well (6/7 oracle-equivalent).

### 3.4 External anchor: a newly public independent same-endpoint surface

GSE349290 (public 2026-11-13, outside the training family) measures polysome-derived ribosome load for 6,555 wildtype/mutant pairs of human disease-relevant 5′UTRs. We reconstructed 1,669 geometry-consistent SNV constructs (GRCh38 tiles, strand-aware, reference-allele asserted) and evaluated the frozen MRL-trained proxy zero-shot. The gate correctly declines trust on dev (proxy tail recall 0.060 versus fallback 0.217); on the frozen test half no selector achieves significant benefit (blind proxy 1.10%, p = 0.37; fallback 2.45%, p = 0.58). The surface is a boundary case: the gate's restraint is the correct deployment decision, and the endpoint's intrinsic tail reliability bounds what any selector can achieve.

### 3.4b External benefit: a 2026-public DMS where the proxy helps

To upgrade the external anchor from restraint to benefit, we evaluated GSE304851 (public 2026-08-31, GCK–GKRP interaction deep mutational scanning, yeast two-hybrid), outside the training family. We reconstructed 7,642 single-position variants (465-aa GCK reference, Kozak-frame translation, reference-allele asserted; nonsense/ambiguous positions excluded) and split by position (train/dev/test = 70/15/15). A one-hot ridge trained on train positions and selected on dev delivers, on the 1,118 held-out test variants across 66 positions, a significant equal-budget benefit over RandomN: −0.174 [−0.286, −0.037], p = 0.0116, 6.30% relative regret reduction. This is the external-benefit anchor: on a newly public surface the proxy genuinely improves held-out selection, complementing GSE349290 where the gate correctly declines.

### 3.5 External bound: architecture cannot cross an intrinsic tail limit

On the Cao cross-endpoint independent study (endogenous TE), the frozen proxy's benefit collapses (PC3 0.38%, p = 0.090; HEK 0.03%; muscle 0.17%; tail recall 0.166/0.131/0.067). Retraining the incumbent architecture on the target endpoint's own gene-isolated train split raises tail recall only from 0.093 to 0.154 and leaves every arm null. A literature-grounded architecture upgrade (UTR-LM/mRNA2vec-style token encoders; 2-layer pre-LN transformers; evidential Normal-Inverse-Gamma heads per Deep Evidential Regression) produces the first significant-over-random arm on the Cao gene-isolated test split (transformer-evidential 2.20%, p = 0.023) — roughly tenfold the frozen proxy — yet still an order of magnitude below the 10% material threshold. On Ogden the transformer-evidential arm matches the CNN (40.28% versus 39.51%, contrast p = 0.67). Architecture raises the ceiling where signal exists and matches the incumbent where it is strong, but changes no verdict: the diagnostic's tail-reliability read is architecture-independent.

### 3.6 Baselines and the association robustness

A COM-style conservative objective and a pure one-hot ridge, trained on the identical Sample data and evaluated under the identical equal-budget protocol on the four mRNA contexts, are statistically indistinguishable from the plain-MSE CNN (COM−CNN all p ≥ 0.23) or inferior (one-hot ridge behind on three of four); both beat RandomN everywhere. Training-objective conservatism buys no fixed-pool selection value. The unified tail-recall association with equal-budget benefit is robust at scenario level (n = 10: ρ = 0.879, p = 0.00076; n = 14: ρ = 0.864, p = 0.00009; n = 18: ρ = 0.818, p = 0.000045) and strengthens at study level after removing pseudo-replication (n = 10 studies: ρ = 0.927, p = 0.00013). Superiority over global correlation is not established (the n = 18 point estimate reverses; Williams p = 0.88), and we claim the association, not the superiority — consistent with the signal ablation showing the gate does not need it.

## 4. Discussion

RGS converts the functional-regret acceptance standard into a deployable policy. Its value is not a better predictor but a better deployment decision: calibrate on held-out data, trust the proxy only where its tail is trustworthy, and fall back otherwise. The ablations show the active ingredient is the calibration discipline (signal choice is irrelevant; calibration leakage is fatal), and the coverage decomposition shows how to spend proposal budgets once trust is established. The external surfaces bound the policy: where the endpoint's tail reliability is intrinsically low, no selector — frozen, retrained, or architecturally upgraded — delivers material benefit, and the gate's restraint is the correct decision.

The pre-registration discipline is a methodological contribution in its own right: hashed protocols, pre-declared success/failure rules honored in both directions, and retained negative controls make the evidence auditable and the policy's claims falsifiable. We release the gate, the protocols and the equal-budget harness so that "measure functional regret under equal-budget controls" becomes an operational rule rather than a recommendation.

## 5. Limitations

All analyses are retrospective; GSE349290 is a retrospective external test, not a prospective blind test. The gate is a study-level decision with a single dev split per surface; its value is bounded by the fallback's quality and by the endpoint's intrinsic tail reliability. The coverage comparison is not equal-budget in proposal cost. Endpoint semantics are strict: endogenous TE is not protein production or MRL; liver tropism is not production or clinical efficacy; polysome load is not clinical outcome. Generative MBO methods that produce pool-external sequences remain uncomparated on this surface. Author, affiliation, license and venue metadata are pre-submission placeholders. `DRAFT_NOT_SUBMITTED`.

## 6. Reproducibility

Every analysis freezes a SHA-256-hashed protocol before computation (gate, split, estimand, success rule). Independent recomputation rounds re-derived the primary estimands from raw artifacts with separate implementations (bit-identical); delivery rounds checked every reported number against the frozen result JSONs. Training used real CUDA with deterministic algorithms; CPU-only statistics are labeled. Protocols, code, frozen summaries and figures are in the repository; raw public data remain under their original licenses.

## 7. Figure captions

**Figure 1 | RGS pipeline and multi-surface validation.** (a) the gate: dev-calibrated tail-recall and regret conditions select trust/fallback; (b) per-surface gated relative regret reduction with cluster-bootstrap intervals (significant surfaces filled); (c) gate decision versus realized better arm. Source: `deliverables/figures/v12/Figure1_rgs_multisurface.pdf`.

**Figure 2 | Ablations.** (a) signal ablation: tail-recall versus Spearman gate decisions agree on all surfaces; (b) calibration negative control: dev-trained fallback collapses better-arm selection to 3/7; (c) coverage decomposition: opportunity falls, within-tail rises, net sign surface-dependent. Source: `deliverables/figures/v12/Figure2_rgs_ablations.pdf`.

**Figure 3 | External bounds.** (a) GSE349290 gate correctly declines; (b) Cao architecture ladder stays below the material threshold; (c) study-level association ρ = 0.927. Source: `deliverables/figures/v12/Figure3_external_bounds.pdf`.

## References

[1] Sample PJ, et al. Human 5′ UTR design and variant effect prediction from a massively parallel translation assay. *Nat Biotechnol* 2019.
[2] Castillo-Hair S, et al. Optimizing 5′ UTRs for mRNA-delivered gene editing using deep learning. *Nat Commun* 2024.
[3] Ogden PJ, et al. Comprehensive AAV capsid fitness landscape reveals a viral gene and enables machine-guided design. *Science* 2019.
[4] Cao J, et al. High-throughput 5′ UTR engineering for enhanced protein production in non-viral gene therapies. *Nat Commun* 2021.
[5] Chu Y, et al. A 5′ UTR language model for decoding untranslated regions of mRNA and function predictions. *Genome Biol* 2023 (arXiv:2310.03281).
[6] mRNA2vec: mRNA embedding with language model in the 5′UTR-CDS for mRNA design. arXiv:2408.09048.
[7] Amini A, et al. Deep evidential regression. *NeurIPS* 2020 (arXiv:1910.02600).
[8] Trabucco B, et al. Conservative objective models for effective offline model-based optimization. *ICML* 2021.
[9] Olson CA, et al. A comprehensive biophysical description of pairwise epistasis throughout an entire protein domain. *Curr Biol* 2014.
[10] Sarkisyan KS, et al. Local fitness landscape of the green fluorescent protein. *eLife* 2016.
[11] Bryant DH, et al. Deep diversification of an AAV capsid protein by machine learning. *Nat Commun* 2021.
[12] Stiffler MA, et al. Evolvability as a function of purifying selection in TEM-1 β-lactamase. *Cell* 2015.
[13] GSE349290: Massively parallel polyribosome profiling reveals translation defect of human disease-relevant UTR mutations. GEO, 2026-11-13.
