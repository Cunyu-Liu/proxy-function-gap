# Frozen sequence models read composition, not function: a proxy–function gap in long-tailed RNA-binding protein prediction

**Authors:** [Author list to be finalized — e.g., Cunyu Liu¹, …, corresponding author¹]
**Affiliations:** [¹ Zhejiang University; … to be finalized]
**Correspondence:** [to be finalized]

**Preprint draft v3 — method-paper structure (updated 2026-11-30). Status: Intro/Related Work/Methods/R1/R2 (M-A, M-LDAM, M-B all judged negative)/R4/R5/Discussion/Limitations/Conclusion complete; R3 capacity control pending (LoRA/full matrix running). No unaccepted performance claim appears in this draft.**

![Graphical abstract](../figures/Fig0_graphical_abstract_proxy_function_gap_20261129.png)

## Abstract [capacity verdict pending]

Frozen RNA language models are widely assumed to provide transferable representations for RNA-binding protein (RBP) specificity, with the largest gains expected on data-poor (tail) RBPs. We show that this assumption hides a mechanism: under strict, leakage-controlled evaluation, the binding discrimination of frozen representations is carried largely by a **composition proxy that does not transfer across RBPs or negative-reference protocols**. Linear probes recover nucleotide-composition statistics with R²$\approx$ 0.995 from two independent encoders; removing the composition proxy (composition-matched negatives) collapses binding discrimination for 12/12 RBPs; and cross-RBP transfer is governed by k-mer spectrum similarity (Spearman $\rho$=0.440) rather than functional relatedness. We formalize this as a **proxy–function gap** and test whether principled long-tail interventions close it. Both prespecified head-level candidates are negative under the strict contract: frequency-aware within-class margins (LDAM, three strengths, all 292 tasks) leave every test tier within |$\Delta$|$\leq$ 0.004 of the baseline, and a validation-selected shared-proxy + low-rank residual (rank 16) amplifies the asymmetry the mechanism predicts — it gains on proxy-available negatives (neg1c tail +0.015 AUROC) but loses decisively where the proxy is removed (neg2 tail $-$ 0.088). Test-time aggregation of diverse experts (SADE-style, three seeds) is likewise negative: against the strongest single expert, tail differences are within ±0.002 with confidence intervals spanning zero on both tracks. [PENDING: capacity (LoRA/full) verdict]. The mechanism predicts *where* frozen representations help (proxy-available closed sets) and *where* they fail (proxy-matched negatives, whole-RBP holdouts), and strict measurement contracts are required to see it at all. Our contribution is therefore a mechanism with directional predictions, a prespecified empirical boundary showing that principled long-tail fixes do not close the proxy–function gap at the head or by aggregation, and the evaluation contracts that keep both visible.

**Keywords:** RNA-binding proteins; foundation models; long-tailed learning; proxy–function gap; out-of-distribution evaluation

## Introduction

A practitioner can reproduce the following paradox in an afternoon. Take a frozen RNA foundation model, train a small head per RNA-binding protein (RBP), and evaluate against carefully constructed negatives: the neural head beats a homology-deduplicated retrieval baseline on every frequency stratum, including the rarest RBPs. Now change only the negative reference — from composition-mismatched random windows to composition-matched binding sites of *other* RBPs — and the same representation loses much of its advantage. Hold out whole RBPs and the ordering reverses again; the score that best ranks out-of-distribution sequences is not the score that minimizes selective-prediction risk. None of these observations requires a new architecture to explain. They require asking what the representation actually encodes.

Two classes of explanation are usually offered for such instability. The first is **measurement**: homology leakage, negative construction, and protocol effects can manufacture or destroy apparent advantages [@horlacher2023systematic; @vannostrand2020large]. We confirmed this class concretely: an independent loader audit found unassigned-fold positives entering every historical training fold, and repairing the contract (strict three-fold training, cluster-deduplicated splits, validation-only selection) preserved a bounded neural-over-retrieval advantage across 12 prespecified slices. The second explanation is **mechanistic**, and it is the subject of this paper: the representation may solve the benchmark by reading a signal that is real, learnable, and abundant — but is not the function of interest.

We test this directly with a prespecified probe suite on two independent encoders (RNA-FM [@chen2022rnafm] and RiNALMo [@penic2025rinalmo]). Three registered predictions — composition dominance, proxy-removal collapse, and similarity-governed transfer — were confirmed on both encoders; a fourth (linking proxy reliance to whole-RBP OOD degradation) was tested on the E5 holdout set and not confirmed (binding-drop $\rho$=0.38, p=0.23, n=12), and remains open. (i) Nucleotide-composition statistics are almost linearly decodable from frozen embeddings (U-fraction probe R² = 0.9945 and 0.9979). (ii) RBP identity is decodable above chance but weakly (accuracy 0.431/0.448 versus permutation controls 0.144/0.139), so functional identity is present yet dwarfed by composition. (iii) Replacing composition-mismatched negatives with composition-matched negatives reduces binding-probe AUROC for **every** RBP in the representative probe subset (mean 0.867$\to$ 0.781 and 0.893$\to$ 0.801): most of what the probe "knows" about binding is composition. (iv) Cross-RBP transfer of binding heads is predicted by k-mer spectrum similarity between source and target (Spearman $\rho$ = 0.440, p = 1.3×10$^{-7}$), not by functional relatedness: what transfers is the proxy.

We call this the **proxy–function gap**: the fraction of a frozen representation's task performance that is carried by a non-transferable surrogate signal. The gap is not a defect of one encoder or one benchmark; it is a property of learning binding discrimination from limited, frequency-skewed data when a cheaper signal suffices. It also makes a directional prediction that ordinary accuracy reporting cannot test: interventions should help exactly where the proxy is available (closed-set, composition-mismatched negatives) and fail where it is removed (composition-matched negatives, whole-RBP holdouts).

The gap reframes long-tailed learning for biological sequences. The computer-vision long-tail literature offers three principled families: decoupling representation learning from classifier balancing [@kang2020decoupling], frequency-aware decision boundaries via logit adjustment [@menon2021logit] or label-distribution-aware margins [@cao2019ldam; @cui2019classbalanced], and test-time aggregation of diverse experts when the target distribution is unknown [@zhang2022sade]. Transferring these ideas to per-RBP binary heads requires care: a post-hoc logit bias cannot change a ranking metric, and a per-task scalar reweighting is close to a learning-rate rescaling. We therefore test interventions that genuinely move decision boundaries, share statistical strength, or aggregate diverse experts — a shared proxy head with a low-rank functional residual, frequency-aware within-class margins, and test-time expert aggregation — under the same strict contracts, with prespecified falsification gates. All three candidates — shared residual, frequency-aware margins, and test-time expert aggregation — are archived negative results under these gates; the failures are directional, occurring exactly where the mechanism predicts the proxy cannot substitute for function.

Our contributions are:

- **A mechanism, not a metaphor.** A prespecified, cross-encoder probe suite that identifies a proxy–function gap in frozen RNA representations, with permutation and transfer controls that exclude trivial explanations (Results R1).
- **A directional test of the mechanism.** Method candidates derived from the gap are evaluated where the mechanism predicts they should help and fail; negative results are reported as boundary evidence, not packaged as wins (Results R2–R3).
- **Strict measurement contracts as the substrate.** Leakage-controlled splits, two explicit negative tracks, validation-only selection, convergence-to-early-stop training, and multi-metric OOD reporting; the accepted benchmark matrix (eCLIP, RNAcompete, PAR-CLIP, GRIMM, CAFA3) is retained as secondary evaluation beds (Methods; Results R4–R5).

## Related Work

### RBP binding benchmarks and sequence representations

ENCODE eCLIP provides condition-resolved binding measurements across hundreds of RBP experiments [@vannostrand2020large]; systematic benchmarking showed that negative construction materially changes protein–RNA interaction prediction [@horlacher2023systematic]. PAR-CLIP supplies an independent experimental protocol rather than a replicate of eCLIP [@mukherjee2019deciphering], and RNAcompete provides in-vitro continuous binding intensities for short RNAs [@ray2013compendium]. RNA-FM [@chen2022rnafm] and RiNALMo [@penic2025rinalmo] learn general RNA representations from unannotated sequence; ESM Cambrian provides protein-side representations [@hayes2025simulating]. Parameter-efficient adaptation such as LoRA [@hu2022lora] offers an alternative to frozen probes. These works establish representation quality on aggregate benchmarks; they do not identify *which signal* carries a benchmark advantage on rare targets, which is the question we address.

### Long-tailed recognition: from reweighting to boundaries and experts

Deep long-tailed learning is commonly organized into class re-balancing, information augmentation, and module improvement [@zhang2023longtailsurvey]; the remedies most relevant to our frozen-representation-plus-head setting lie in the first and third categories, and they share an implicit premise — that the representation is functional and the classifier or decision rule is the biased component. Classical remedies reweight or resample the loss by class frequency; class-balanced losses use the effective number of samples [@cui2019classbalanced]. Kang et al. showed that decoupling representation learning from classifier balancing is surprisingly strong [@kang2020decoupling], motivating our frozen-representation-plus-head design. Logit adjustment adds frequency-dependent offsets with Fisher-consistency guarantees for balanced error [@menon2021logit]; LDAM instead enforces larger margins for rare classes during training [@cao2019ldam]. A subtlety central to our setting: for *independent per-task binary heads* evaluated by ranking metrics (AUROC/AUPRC), post-hoc logit offsets are exact no-ops, and scalar per-task reweighting approximates learning-rate rescaling; only interventions that move the decision boundary (within-class margins) or share parameters across tasks (multi-task residuals) can change the outcome. When the target label distribution is unknown at test time, SADE aggregates diverse experts with self-supervised signals [@zhang2022sade] — the route we prespecified and executed after single-head interventions failed (Results R2).

### OOD detection and selective prediction

Maximum softmax probability [@hendrycks2017baseline], energy scores [@liu2020energy], and deep nearest-neighbor distance [@sun2022deepknn] rank distribution shift; selective prediction asks how risk changes as low-confidence examples are rejected [@geifman2017selective]. These objectives are not interchangeable: AUROC-OOD measures ranking, FPR95 a particular operating point, AURC the accumulated risk under coverage. Our whole-RBP holdouts show that the winner differs across these metrics in 23/24 groups, so we report all three rather than a single favorable summary.

### Protein function and time-staged evaluation

GRIMM introduces genetically stratified, paired closed-/open-set enzyme-function tests [@babjac2026grimm]; CAFA3 provides time-staged community evaluation of protein-function annotation [@zhou2019cafa]. We use both as cross-modal and temporal boundary tests for the RNA-side observations, with pseudo-OOD and descriptive evidence explicitly labeled.

## Methods

### Study design and evidence labels

The analysis is organized by inferential question, not execution chronology. The mechanism probe suite (P0) is the primary scientific object; method candidates derived from it are tested under prespecified falsification gates; the accepted benchmark matrix (eCLIP main, PAR-CLIP external, whole-RBP holdout, RNAcompete, GRIMM, CAFA3) is retained as secondary evaluation beds with the evidence labels of the v2 contract. Three training seeds quantify computational repeatability; they are not independent biological replicates. Every performance claim is tied to an accepted run identifier; prespecified gates, not post-hoc selection, decide promotion.

### Data and measurement contracts

The frozen eCLIP source set contains 223 experiments and 150 RBPs; the main set comprises the 73 RBPs measured in both K562 and HepG2 (146 experiments). Peak processing follows the source benchmark [@horlacher2023systematic]: replicate peaks intersected with transcript regions, reciprocal 50% same-strand intersections combined by union, SMInput fold-change $\geq$ 2 filtering, a 20,000-peak cap, and strand-oriented 101-nt windows (±50 nt) around the crosslink 5$\prime$ base on GRCh38/GENCODE v42 BASIC [@frankish2023gencode]. Positive windows were clustered at 90% identity with CD-HIT-EST [@li2006cdhit]; connected components of clusters were assigned as units to five folds (split seed 20261122; 2,168,739 windows, 1,117,660 clusters).

Two negative tracks define separate tasks. **neg1c** samples BASIC-frame windows matched to the positive count, excluding ±300-nt neighborhoods of target-RBP sites; **neg2** uses other RBPs' observed sites (same-RBP sites in either cell line and 1-bp overlaps excluded), sampled with replacement 1:1. The tracks differ in negative population and class-conditional composition (positive-minus-negative U-fraction difference $-$ 0.041 vs $-$ 0.007); cross-track differences are not causal estimates of a sampling intervention. A legacy track (neg1f) is retained only for implementation auditing.

An independent loader audit found 21,420 positive windows (0.9877%) with `fold=-1` entering every historical training fold; all affected claims were withdrawn. The repaired **strict3train** contract (`e0-v2-id90-strict3train-main`) trains on exactly three explicitly assigned folds, validates on `(f+1) mod 5`, tests on fold `f`, and admits no `fold=-1` example into training. Validation and test assignments are those of the frozen split.

### P0 probe suite (mechanism identification)

The probe suite was prespecified with four falsifiable predictions before execution (P0 probe preregistration record, 2026-11-29; repository preregistration directory). Probes are linear and trained on cached frozen embeddings (RNA-FM 640-D masked-mean; RiNALMo 1280-D for cross-encoder replication); encoders are never trained. Probe train/test splits are window-random 80/20 with fixed seed — probes are representation analyses, not task evaluations, so id90 folds do not apply; cross-RBP transfer instead uses whole-RBP holdout. Measurements: (i) **composition probe** — linear regression of U-fraction/GC from embeddings (R²); (ii) **RBP-identity probe** — multi-class classification over positive windows, with a label-permutation control and chance reference; (iii) **binding probes** — per-RBP positives versus neg1c and versus neg2 (AUROC/AUPRC); (iv) **cross-RBP transfer matrix** — a binding probe trained on RBP A (positives vs neg1c) evaluated on RBP B, correlated against inter-RBP 3-mer spectrum similarity (Spearman). Predictions P0-1 (composition dominance), P0-2 (similarity-governed transfer, $\rho$>0.3), P0-3 (neg2 < neg1c for all RBPs) were confirmed on both encoders; P0-4 (proxy reliance vs whole-RBP OOD degradation) was tested on the E5 holdout RBPs and not confirmed (Results R1). Triple verification comprised independent metric recomputation, permutation controls, and cross-encoder replication. Probes establish linear decodability and transfer structure, not interventional causality.

### Method candidates derived from the gap

All candidates use the strict3train contract, frozen embeddings unless stated, validation-only selection, and the convergence contract below. Promotion is staged: a fold-0 seed-0 dual-track screen against the strongest accepted baseline (frozen BCE and cluster-deduplicated kNN, best per metric), with an identity-shuffle control for the residual candidate, then three-seed paired-bootstrap confirmation; head cost is bounded at $\leq$ 1 point AUROC / $\leq$ 2 points AUPRC. Any failed gate archives the candidate as a negative result without further extension (stopping rule).

- **M-A (shared proxy + low-rank functional residual).** `z_r(x) = g(h(x)) + a_r^T U h(x)`: a shared proxy MLP `g`, shared low-rank directions `U` (rank $\in$ {4,8,16}), and per-RBP coefficients `a_r` with shrinkage $\in$ {0.1,1,10} selected on fold-0 validation tail AUPRC only. The residual is input-dependent, so it changes rankings (unlike post-hoc logit offsets, which are exact no-ops for AUROC/AUPRC).
- **M-LDAM (frequency-aware within-class margin).** Following LDAM [@cao2019ldam], positive logits are trained with a per-RBP margin `Δ_r = m_max · (n_min/n_r)^{1/4}` (n_r from audited site counts; m_max $\in$ {0.5,1,2} validation-selected), applied to positive targets only. This moves the decision boundary rather than rescaling the loss; a per-task scalar reweighting would approximate learning-rate rescaling and is not a valid frequency intervention for independent heads.
- **M-B (test-agnostic expert aggregation; triggered and executed).** After M-A and M-LDAM both failed their gates, diverse accepted experts (BCE seed axis s0/s1/s2, kNN, LDAM m0.5) were aggregated at test time by self-supervised reliability signals following SADE [@zhang2022sade], with uniform averaging as the control lower bound. Aggregation never touches test labels; weights use test inputs and expert outputs only; selection uses validation tail macro AUPRC. LoRA experts are excluded because the fine-tuning runs retain test predictions only, leaving no validation predictions for label-free selection. Archived negative (Results R2).
- **Capacity control (LoRA / full fine-tuning).** RNA-FM LoRA (rank $\in$ {4,8,16}) and full fine-tuning under the same contract test whether additional parameters close the proxy–function mapping gap; five-fold extension is gated on fold-0 acceptance and the remaining-time rule.

### Baselines and statistical comparison

The neural baseline is a 256-hidden-unit MLP trained with BCE, AdamW [@loshchilov2019adamw], and label smoothing 0.02; checkpoints are selected per task by validation AUPRC (patience 20, minimum improvement 1e-4; 1000 epochs is only a failsafe) and the best checkpoint restored. Retrieval retains one representative per frozen id90 cluster among training positives (negatives unchanged); cosine kNN uses k $\in$ {5,10,20} selected by tail-RBP validation macro AUPRC (all main selections chose k=20). Head/mid/tail strata contain 100/28/18 experiments. For the primary comparison, five-fold test predictions are pooled within experiment, windows resampled pairwise 10,000 times, metrics averaged over three seeds, and differences macro-averaged over experiments; percentile 95% CIs and finite-sample-corrected two-sided sign tests are reported (minimum attainable p = 0.00019998). A low-homology descriptive slice (test positives d_hom<0.60) is reported with its changed class prior noted; a post-hoc supplementary AUROC bootstrap (three seeds, 10,000 within-experiment window resamples) is reported alongside without upgrading the prespecified descriptive label, and AUPRC for the slice remains observed-only.

### Secondary evaluation beds

**PAR-CLIP external (descriptive).** Nine overlapping RBPs; eCLIP folds 2/3/4 train, fold 1 validation; PAR-CLIP positives never participate in training or selection. Three negative references are reported separately (eCLIP fold-0 neg1c, eCLIP fold-0 neg2, same-protocol matched neg2); AUROC primary, nine-RBP macro within seed then mean±SD across seeds.

**Whole-RBP holdout OOD (pilot descriptive).** Twelve RBPs each fully excluded from training/validation/known test; MSP [@hendrycks2017baseline], energy [@liu2020energy], and deep-kNN [@sun2022deepknn] evaluated for 12 RBPs × 2 tracks × 3 seeds (72 pairs). AUROC-OOD, FPR95 (95% OOD sensitivity), and AURC are reported jointly because they answer different questions; the prespecified label is descriptive, with a post-hoc supplementary AUROC-OOD window bootstrap reported in R5 (no upgrade of the label).

**RNAcompete Ray2013 (accepted five-fold).** 219,990 short RNAs, 244 intensity outputs [@ray2013compendium]; frozen RNA-FM embeddings shared by regularized linear, shallow MLP, and masked cosine kNN regression; masked MSE; missing intensities neither imputed nor treated as negatives. Sequence track (exact dedup + id90 clusters, strict3train) and whole-RBP-OOD track (species-by-gene holdout) are separate; fold-0/seed-0 validation macro Spearman selects hyperparameters once, frozen thereafter; 70/70 evaluations accepted.

**GRIMM EC_v2 (five-split) and CAFA3 (time holdout).** Frozen ESMC-300M 960-D embeddings [@hayes2025simulating]; linear BCE versus deep-kNN (k=20); validation macro AUPRC over labels with training support <100 controls early stopping and threshold selection. Test-1 frequency-bucket differences use within-split EC-label pairwise bootstrap (10,000 resamples); Test-2 is explicitly **pseudo-OOD**. CAFA3 adds a temporal axis (time-staged labels) with the same convergence contract; its matrix is completing and contributes no claim until accepted.

### Training and compute contract

All training and GPU evaluation run on CUDA with an explicit numeric device probe; CPU fallback is forbidden and any silent degradation halts the run with evidence preserved. Models train to convergence under early stopping (patience 20, min improvement 1e-4), never truncated by a step budget; the 1000-epoch failsafe must not trigger. Code and commits live in `/home`; large data, weights, and artifacts in `/teams/HoulabData_1788502323/liucunyu/`. Every run is logged (config, code hash, data version, device probe) to an append-only experiment log; accepted results pass independent audit and triple verification before entering any document.

## Results

### R1. A composition proxy carries most of the binding discrimination (mechanism, accepted)

The prespecified probe suite confirmed three registered predictions on both encoders (Fig. 1; Table 1). Composition is almost linearly decodable: U-fraction probe R² = 0.9945 (RNA-FM) and 0.9979 (RiNALMo). RBP identity is decodable above chance but weakly — accuracy 0.431/0.448 against permutation controls 0.144/0.139 (chance 0.083) — so functional identity is present yet dwarfed by composition. Binding probes separate positives from composition-mismatched negatives (neg1c) at mean AUROC 0.867/0.893, but fall to 0.781/0.801 against composition-matched negatives (neg2), a drop shared by **all 12 RBPs of the probe subset**; the largest drops occur in tail RBPs (UTP18 $-$ 0.186, WDR43 $-$ 0.191), which have the least data to learn a functional mapping independently. Cross-RBP transfer is limited (off-diagonal mean 0.700/0.718 versus diagonal 0.923/0.945) and is governed by sequence-proxy similarity: transfer AUROC correlates with inter-RBP 3-mer spectrum similarity at Spearman $\rho$ = 0.440 (p = 1.3×10$^{-7}$).

**Table 1. P0 probe suite, cross-encoder (accepted; triple-verified).**

| Encoder | Composition R² | Identity acc / permutation | Binding neg1c$\to$neg2 | Transfer off / diag |
|---|---:|---:|---:|---:|
| RNA-FM 640-D | 0.9945 | 0.431 / 0.144 | 0.867$\to$ 0.781 | 0.700 / 0.923 |
| RiNALMo 1280-D | 0.9979 | 0.448 / 0.139 | 0.893$\to$ 0.801 | 0.718 / 0.945 |

![Figure 1](../figures/Fig9_P0_proxy_function_mechanism_v2_20261129.png)

**Figure 1 | The proxy–function gap.** (a) Composition probe R² and RBP-identity accuracy versus permutation, cross-encoder. (b) Per-RBP paired binding-probe drop from neg1c to neg2. (c) Cross-RBP transfer AUROC against k-mer spectrum similarity ($\rho$ = 0.440). Data: `p0_report.json`, `p0_report_rinalmo.json`, `p0_kmer_transfer.json`.

Two boundaries are essential. First, high composition R² is partly a trivial property of mean pooling; the mechanism claim is not "embeddings contain composition" but "binding discrimination *relies* on a composition proxy that does not transfer", which is carried by the neg2 collapse and the transfer structure, not by R² alone. Second, probes establish linear decodability and transfer structure, not interventional causality. The fourth registered prediction — that RBPs relying more on the proxy lose more under whole-RBP holdout — was tested on the twelve E5 holdout RBPs and **not confirmed**: the binding-drop linkage is directionally consistent but underpowered (Spearman $\rho$=0.38, p=0.23, n=12), and the transfer-drop operationalization shows no linkage ($\rho$=$-$ 0.15, p=0.65) (Fig. 2). Proxy reliance is also heterogeneous: 9/12 holdout RBPs show a neg1c$\to$neg2 drop, versus 12/12 in the representative probe subset, so the universal-collapse statement is scoped to that subset. Within these boundaries, the gap explains the benchmark paradox directionally: evaluation protocols differ in how far they permit composition to substitute for function.

![Figure 2](../figures/Fig12_P0_4_linkage_20261129.png)

**Figure 2 | P0-4 linkage tested and not confirmed.** Per-RBP proxy reliance (transfer drop, left; binding neg1c$\to$neg2 drop, right) against whole-RBP-OOD degradation (closed-set AUROC minus holdout AUROC-OOD) on the twelve E5 holdout RBPs. Neither correlation is significant at n=12; the binding-drop direction matches the prediction. Descriptive, no causal claim. Data: `p0_4_e5holdout_v1/p0_4_linkage.tsv`.

### R2. Method candidates derived from the gap: principled fixes do not close it

Three prespecified interventions were tested under the strict contract — two head-level (M-A, M-LDAM) and one test-time aggregation (M-B) — and all are archived negative results, consistent with the mechanism.

**M-A (shared proxy + low-rank residual).** Validation-only selection over rank $\in$ {4,8,16} × shrinkage $\in$ {0.1,1,10} (fold 0, seed 0, neg1c) chose rank 16 / shrinkage 0.1 (val tail AUPRC 0.86028 versus 0.85317 for frozen BCE; higher rank monotonically improved validation, Fig. 3). The selected configuration's isolated test verdict is mechanism-consistent but **fails the prespecified dual-track gate**: neg1c tail $\Delta$AUROC/$\Delta$AUPRC +0.0153/+0.0110 (AUROC bootstrap CI [0.0046, 0.0231] excludes zero; head cost $-$ 0.004 within bounds), yet neg2 loses at every tier (tail $-$ 0.0879/$-$ 0.0968, CI excludes zero; head $-$ 0.086/$-$ 0.096) (Fig. 4). Relative to the first rank-8 configuration, doubling the rank amplified both the proxy-available gain (neg1c tail +0.0153 vs +0.0124) and the proxy-removed loss (neg2 tail $-$ 0.088 vs $-$ 0.037): the residual learns more proxy dependence, not a functional mapping. The identity-shuffle control confirms this: shuffling the RBP-to-coefficient assignment erases the neg1c tail gain (+0.015 $\to$ $-$ 0.047). **Archived as a negative result.**

![Figure 3](../figures/Fig13_M_A_selection_landscape_20261129.png)

**Figure 3 | M-A validation selection landscape.** Validation tail AUPRC (neg1c, fold 0, seed 0) over rank × shrinkage; each cell shows the value and its difference from the frozen BCE reference (0.85317). Higher rank monotonically improves validation; the red outline marks the selected configuration (rank 16, shrinkage 0.1). Validation-only selection; test verdict in Fig. 4.

**M-LDAM (frequency-aware within-class margin).** All three margins (0.5/1.0/2.0) completed 292 tasks; validation tail AUPRC is essentially identical across margins (~0.7799), and every test-tier difference against the same-fold baseline is |$\Delta$|$\leq$ 0.004 (Fig. 5). The margin was verified to be applied (frequency-ordered $\Delta$_r), so the near-baseline result is genuine, not an implementation artifact. **Archived as a negative result.**

**M-B (test-time expert aggregation).** Triggered by the two head-level failures, SADE-style aggregation of BCE (three seeds), kNN, and LDAM experts selected confidence weighting (A1) on validation in all three seeds. Against the strongest single expert (per-task max of BCE, kNN, LDAM), the three-seed paired bootstrap gives neg1c tail $\Delta$AUROC/$\Delta$AUPRC $-$ 0.0011/$-$ 0.0015 (CIs [$-$ 0.0026, 0.0003] / [$-$ 0.0042, 0.0008]) and neg2 tail +0.0009/+0.0018 (CIs [$-$ 0.0014, 0.0030] / [$-$ 0.0005, 0.0041]): no significant improvement on either track. The tiny positive neg2 direction is mechanism-consistent (aggregation slightly compensates where the proxy is removed) but far below noise. **Archived as a negative result.**

The shared root cause is the mechanism of R1: when the frozen representation is proxy-dominated and does not linearly expose the functional mapping, neither a shared residual, nor a moved decision boundary, nor test-time aggregation of expert outputs can recover it. This directional failure — fixes help only where the proxy is available — is itself evidence for the gap account.

![Figure 4](../figures/Fig14_M_A_selected_verdict_20261129.png)

**Figure 4 | Selected M-A configuration (rank 16, shrinkage 0.1): mechanism-consistent, gate-failing.** Per-tier test differences against the same-fold frozen BCE baseline (fold 0, seed 0). Solid bars: main evaluation; hatched bars: RBP-identity-shuffled control. The neg1c tail gain vanishes under shuffling (+0.015 $\to$ $-$ 0.047), while neg2 loses at every tier in both evaluations.

![Figure 5](../figures/Fig11_LDAM_near_baseline_20261129.png)

**Figure 5 | Frequency-margin intervention is near-baseline.** Tail test differences for LDAM margins 0.5/1.0/2.0 against the same-fold baseline (fold 0, seed 0); the gray band marks ±0.005. Effects are negligible across all three margins.

### R3. Capacity control [PENDING — results not yet accepted]

The mechanism locates the gap in the representation, so the decisive control asks whether adapting the encoder itself — rather than the head, the loss, or the aggregation — alters the picture. We prespecified two arms. (i) *LoRA adaptation*: a validation-only rank search (r $\in$ {4, 8, 16}) on fold0, then the selected rank trained to convergence (patience 20) with three fold0 seeds and five-fold coverage of the main set; the fold0 three-seed bootstrap anchors seed variance. (ii) *Full fine-tuning capacity probe*: full encoder adaptation on a matched, tier-stratified subset of 12 experiments (3 head / 3 mid / 6 tail, chosen lexicographically within tier independently of any fine-tuning outcome), fold0, three seeds, two negative tracks, compared against LoRA on the identical subset. The probe is a targeted capacity control, not a full-matrix claim; full five-fold adaptation is infeasible under the compute and storage contract (Section Methods). The mechanism yields a falsifiable pair of predictions: **(A)** if full adaptation learns transferable functional features beyond composition, the neg2 collapse and whole-RBP-holdout degradation should attenuate relative to frozen/LoRA features; **(B)** if adaptation merely amplifies the proxy (as the low-rank residual did in R2), the gap persists or widens. Either outcome bounds the mechanism; we report it only after the independent audit, paired bootstrap, and retention gates pass. [PENDING: LoRA rank selection / five-fold and full-probe runs in progress; no performance claim is made here until acceptance.]

### R4. Secondary bed: the accepted strict3train benchmark matrix (accepted)

Under the repaired contract, all 12 prespecified BCE-minus-kNN effects were positive with 95% CIs excluding zero (10,000 within-experiment paired window resamples; finite-sample-corrected p = 0.00019998, the minimum attainable). Tail pooled $\Delta$AUROC/$\Delta$AUPRC: neg1c +0.031365/+0.043649; neg2 +0.024114/+0.034854 (Table 2). The descriptive low-homology slice (d_hom<0.60) agreed in direction (neg1c $\Delta$AUROC +0.044580; neg2 +0.038785). A post-hoc supplementary three-seed paired window bootstrap (10,000 resamples, scores averaged across seeds before metric computation) confirms the AUROC effect with tight intervals: neg1c +0.0472 [0.0467, 0.0476], neg2 +0.0421 [0.0416, 0.0427], two-sided p=0.0002 (146 experiments); AUPRC is reported as observed only (+0.088/+0.073) because the slice changes the class prior. This supplement does not upgrade the prespecified descriptive label of the slice. Cross-encoder replication on RiNALMo confirmed 12/12 positive effects with smaller tail margins (neg1c +0.0207/+0.0322; neg2 +0.0196/+0.0297; Fig. 6). These comparisons bound the claim to the two specified baselines; they do not rank fine-tuning or other model families, and — per R1 — a closed-set advantage is silent about whether the learned mapping is functional.

![Figure 6](../figures/Fig15_cross_backbone_tail_20261130.png)

**Figure 6 | Cross-backbone replication of the tail advantage.** Tail BCE-minus-kNN differences with percentile 95% CIs (10,000 within-experiment paired window resamples, three seeds) for RNA-FM and RiNALMo on both negative tracks. The advantage persists across encoders and is smaller for RiNALMo; per R1, a closed-set advantage is silent about whether the mapping is functional.

**Table 2. Strict3train main-set paired bootstrap effects (BCE minus cluster-deduplicated cosine kNN).**

| Track | Stratum | Metric | Difference | Percentile 95% CI |
|---|---|---|---:|---:|
| neg1c | Tail | AUROC | +0.031365 | [0.029428, 0.033362] |
| neg1c | Tail | AUPRC | +0.043649 | [0.041139, 0.046228] |
| neg1c | Middle | AUROC | +0.035647 | [0.034915, 0.036366] |
| neg1c | Middle | AUPRC | +0.046167 | [0.045193, 0.047131] |
| neg1c | Head | AUROC | +0.039102 | [0.038837, 0.039363] |
| neg1c | Head | AUPRC | +0.051634 | [0.051269, 0.051988] |
| neg2 | Tail | AUROC | +0.024114 | [0.021317, 0.026865] |
| neg2 | Tail | AUPRC | +0.034854 | [0.031653, 0.038104] |
| neg2 | Middle | AUROC | +0.032881 | [0.031925, 0.033836] |
| neg2 | Middle | AUPRC | +0.045078 | [0.043893, 0.046283] |
| neg2 | Head | AUROC | +0.036123 | [0.035800, 0.036436] |
| neg2 | Head | AUPRC | +0.051136 | [0.050699, 0.051579] |

Other accepted beds delimit the claim. **PAR-CLIP** (nine overlapping RBPs, descriptive): macro AUROC 0.646192/0.607869/0.655701 across the three negative references, highly heterogeneous per RBP — a fixed eCLIP head does not stably transfer across protocols. **RNAcompete** (70/70 accepted): sequence-track tail Spearman MLP 0.475605 > linear 0.430202 > kNN 0.352559, but whole-RBP-OOD reverses the ordering (kNN 0.185360 > MLP 0.111699 > linear 0.098188) with uniformly weak correlations. **GRIMM** (five official splits): BCE beats deep-kNN in 25/25 frequency buckets with per-bucket CIs excluding zero; Test-2 remains pseudo-OOD. The protein direction thus differs from the RNA retrieval reversal, bounding any cross-modal rule.

### R5. Secondary bed: rejection has no uniform winner (accepted, descriptive)

On twelve whole-RBP holdouts (72 RBP×track×seed pairs), deep-kNN attained the best AUROC-OOD and FPR95 yet both were near-useless in absolute terms (AUROC-OOD 0.507697/0.508286; FPR95 0.947266/0.945827), while the best AURC belonged to energy (neg1c, 0.155127) and MSP (neg2, 0.473079). **23 of 24 RBP×track groups exhibit metric-winner conflicts.** Ranking, operating-point, and risk-curve questions therefore cannot be answered by a single "rejection score"; all three are reported jointly, per RBP (three-seed descriptive). A post-hoc supplementary window bootstrap (2,000 resamples per pair, all 72 pairs) confirms that the effect sizes are negligible: mean AUROC-OOD is 0.5077/0.5083 for deep-kNN and 0.5057 for energy/MSP on neg1c, but 0.4513 for energy/MSP on neg2 (below chance, i.e., direction inverted); although most 95% CIs exclude 0.5 at ~890k windows per pair, the deviations from chance in the useful direction are $\leq$ 0.008, so no score provides practically meaningful rejection. This supplement does not upgrade the prespecified descriptive label. This is the OOD-side manifestation of the same lesson as R1: what a score measures depends on the protocol, and aggregate winners hide it.

## Discussion

The central finding is a mechanism, not a model ranking. Under strict contracts, the binding discrimination of frozen RNA representations is carried largely by a composition proxy that does not transfer across RBPs or negative-reference protocols. This single account explains observations that otherwise look contradictory: a closed-set tail advantage (the proxy is available), a collapse against composition-matched negatives (the proxy is removed), a reversal under whole-RBP holdout (the proxy does not transfer), and metric-dependent rejection winners (different scores read different fractions of the proxy). The measurement contracts are what make the mechanism visible at all; without them, leakage and negative construction manufacture or mask the same effects.

The gap also reframes a standard assumption of the long-tail literature. Decoupling representation learning from classifier balancing [@kang2020decoupling] presumes the representation is functional and the classifier is the biased component. Our probes show the opposite emphasis for frozen RNA encoders on rare RBPs: the representation itself is proxy-dominated, so balancing a classifier on top cannot recover a functional mapping that the representation does not linearly expose. This is why we test interventions that share statistical strength across tasks (M-A), move decision boundaries during training (M-LDAM), or aggregate experts at test time (M-B), rather than post-hoc offsets, which are exact no-ops for ranking metrics. Read against the taxonomy of [@zhang2023longtailsurvey], the three prespecified negatives are not failures of tuning but confirmations of a mechanism-level prediction: class re-balancing (M-LDAM), module improvement by shared residuals (M-A), and test-time expert aggregation (M-B) all act on the head, the loss, or the aggregation, and none can close a gap that lives in the representation. The mechanism further predicts that these remedies appear to help only where the proxy is available (proxy-matched closed sets) and fail where it is removed — exactly the asymmetry isolated in R2.

The selected M-A configuration illustrates the discipline the mechanism demands. Validation chose the largest residual (rank 16), and the isolated test showed exactly the asymmetry the mechanism predicts: a gain where the proxy is available (neg1c tail, +0.015 AUROC, CI excluding zero) and a decisive loss where it is removed (neg2 tail, $-$ 0.088). Doubling the rank relative to the first configuration amplified both sides — the residual learns more proxy dependence, not function. Reporting the neg1c slice as a victory would repeat the error the paper diagnoses: letting a favorable slice stand in for a functional claim. Test-time aggregation (M-B) fails the same way: averaging expert outputs cannot create a functional mapping the representation does not expose, and its only positive direction (neg2, +0.002 AUPRC) is below noise. With all three principled candidates archived as prespecified negatives, the contribution is the mechanism plus the demonstrated boundary of intuitive fixes; the capacity control (R3) tests whether changing the representation itself, rather than the head or the aggregation, alters this picture. [PENDING: capacity verdict.]

Two further boundaries deserve emphasis. The probe suite is correlational: it shows what is linearly decodable and what transfers, not what an intervention on the representation would cause. And the fourth registered prediction (proxy reliance predicting whole-RBP OOD degradation) was tested on the E5 holdout set and not confirmed (binding-drop $\rho$=0.38, p=0.23; transfer-drop $\rho$=$-$ 0.15; n=12); the mechanism account of the OOD reversal therefore rests on the transfer structure, not on a per-RBP linkage.

## Limitations

The mechanism evidence is linear-probe decodability on a 12-RBP representative subset (six tail, six head, K562) of the 146-experiment main set, replicated on a second encoder; it is not an interventional causal estimate, and high composition R² is partly a trivial property of mean pooling — the load-bearing evidence is the neg2 collapse and the similarity-governed transfer, not R² alone. P0-4 (proxy-reliance–OOD linkage) was tested on the E5 holdout set and not confirmed (n=12, underpowered); it remains open. Method-candidate evidence is fold-0: M-LDAM (validation-selected across three margins) and M-A (validation-selected across eight rank/shrinkage configurations, with an identity-shuffle control) are accepted negatives at seed 0, and M-B (test-time aggregation) is an accepted negative across three seeds; no method claim is made before three-seed dual-track paired-bootstrap gates pass, and none passed.

The accepted eCLIP comparison remains limited to frozen RNA-FM BCE and cluster-deduplicated cosine kNN (RiNALMo replication accepted); LoRA/full and CAFA3 matrices are completing and contribute no claim until accepted. All seed-based variability describes computational repetition, not independent biological replication. PAR-CLIP is external and descriptive; whole-RBP OOD is pilot descriptive (a post-hoc supplementary AUROC-OOD bootstrap is reported in R5 without upgrading the label); protein cross-split summaries are equally weighted descriptions.

Negative labels remain imperfect: neg2 sites can include unobserved target-RBP binding events, and replacement sampling retains duplicates; AUPRC comparisons across tracks or filtered slices are sensitive to class priors. RNAcompete measures normalized in-vitro intensities for short RNAs, not in-vivo crosslink sites; SetA/SetB are not biological replicates, and whole-RBP-OOD correlations are weak with a shared rather than target-specific kNN consensus. Pretraining contamination cannot be excluded for RNA-FM, RiNALMo, or ESMC-300M: the id90 split controls realized training-fold assignment, not pretraining exposure; low-homology stratification is descriptive, not causal. GRIMM Test-2 is pseudo-OOD (304 of 694 split-1 labels also occur in training; per-label clustering is not global sequence exclusivity). AURC has task-specific semantics (RNA: classification errors; protein pseudo-OOD: accumulated OOD proportion), so cross-modal AURC comparison is inappropriate.

## Conclusion [capacity verdict pending]

Frozen RNA sequence models read composition more than function on rare RBP targets, and strict measurement contracts are required to see it. The proxy–function gap is identified by a prespecified, cross-encoder probe suite and predicts where closed-set advantages survive and where they reverse. Three principled long-tail interventions derived from the gap — a shared low-rank functional residual, frequency-aware within-class margins, and test-time expert aggregation — were tested under prespecified falsification gates and all archived as negative results: they help, if at all, only where the composition proxy is available, and fail where it is removed, with larger residual capacity amplifying the asymmetry. Whether changing the representation itself (capacity control, completing) alters this picture, the contribution stands: a mechanism with directional predictions, an honest empirical boundary of intuitive repairs, and the evaluation contracts that keep both visible.

## Reproducibility and Data Availability

The repository is [Cunyu-Liu/proxy-function-gap](https://github.com/Cunyu-Liu/proxy-function-gap). It contains analysis code, accepted small aggregate artifacts, verification reports, and the figure set (mechanism Fig. 1 = `Fig9_P0_proxy_function_mechanism_v2_20261129`, P0-4 linkage Fig. 2 = `Fig12_P0_4_linkage_20261129`, selection landscape Fig. 3 = `Fig13_M_A_selection_landscape_20261129`, method-verdict Fig. 4 = `Fig14_M_A_selected_verdict_20261129`, LDAM Fig. 5 = `Fig11_LDAM_near_baseline_20261129`, cross-backbone Fig. 6 = `Fig15_cross_backbone_tail_20261130`, plus the accepted benchmark figures). Large embeddings, checkpoints, and per-window arrays are not claimed to be included in the repository snapshot. Source datasets and annotations are available from the [RBP benchmark](https://github.com/mhorlacher/Benchmark-RBP), [GENCODE release 42](https://www.gencodegenes.org/human/release_42.html), [GRIMM](https://huggingface.co/datasets/HoarfrostLab/GRIMM), and the [RNAcompete Eukarya supplementary data](https://hugheslab.ccbr.utoronto.ca/supplementary-data/RNAcompete_eukarya/); original publications are cited above.

Figures regenerate from the repository root:

```bash
python3 figures/make_figures_v2_20261128.py   # accepted benchmark figures
python3 figures/make_p0_figure.py            # Fig. 1 mechanism (P0)
python3 code_rareseq/p0_4_linkage.py --report <p0_report.json> --holdout <holdout_per_rbp.tsv> --e1 <modern_results.tsv> --out <dir>   # Fig. 2 P0-4 linkage
python3 figures/make_ma_selection_figure.py  # Fig. 3 M-A validation selection landscape
python3 figures/make_ma_selected_figure.py   # Fig. 4 selected M-A verdict (main vs shuffled)
python3 figures/make_ldam_figure.py          # Fig. 5 LDAM verdict (three margins)
python3 figures/make_cross_backbone_figure.py # Fig. 6 cross-backbone tail effects
```

**Accepted run ledger.** Aggregate runs identify the exact evidence packages; legacy runs are not reaccepted.

| Evidence | Accepted run identifiers |
|---|---|
| RNA process audit | `E0-leakage-quant-20261122-102238-ZDLg6Y`; `E0-window-identity-20261122-104517-ZDLg6Y`; `E0-frozen-probe-20261122-100702-ZDLg6Y` |
| strict3train audit and aggregation | `E1-main-independent-audit-20261126-032635-ZDLg6Y`; `E1-cv-prediction-combine-20261126-064253-ZDLg6Y`; `E1-cv-summary-20261126-065042-ZDLg6Y`; `E1-paired-bootstrap-20261126-065044-ZDLg6Y`; `E1-stratified-analysis-20261126-104609-ZDLg6Y`; `E1-main-independent-recalculation-20261126-105611-ZDLg6Y` |
| P0 mechanism probes | `p0_proxy_probe_v1/p0_report.json`; `p0_report_rinalmo.json`; `p0_kmer_transfer.json` (triple-verified: permutation, independent recompute, cross-encoder) |
| PAR-CLIP patience 20 | `E5-parclip-cross-protocol-contract-p20-20261125-065228/065619/065953-ZDLg6Y` |
| Whole-RBP OOD | `E5-holdout-convergence-summary-20261126-112101-ZDLg6Y` |
| RNAcompete five-fold acceptance | `final_gate.json` SHA256 `83ec4cfef1c25c91839e8e51d40dc34272bb901f76d681d61ad6c199b41fe15b` (70/70) |
| Protein five-split | `E6-grimm-frozen-baselines-20261124-*` (5 splits); `E6-ood-metric-recompute-v2-20261125-072246-ZDLg6Y`; `E6-five-split-summary-20261125-080318-ZDLg6Y`; `E6-five-split-independent-verification-20261125-080348-ZDLg6Y` |
| M-LDAM verdict (negative) | `m_ldam_v1/f0_m{0.5,1.0,2.0}_s0`; M-LDAM fold0 verdict record (2026-11-29), repository evidence directory |
| M-A selection verdict (negative) | `m_a_functional_calibration_v1/f0_neg1c_r16_sh0.1_s0/test_eval{,_perm}`; M-A selected-configuration verdict record (2026-11-30), repository evidence directory |
| M-B aggregation verdict (negative) | `m_b_sade_v1/f0_s{0,1,2}`; M-B SADE verdict record (2026-11-30), repository evidence directory |

Method-candidate runs (M-A, M-LDAM, M-B, capacity) are logged to the append-only experiment log with config, code hash, data version, and CUDA device probe; negative verdicts are archived with their run identifiers above, and no performance claim is made from any failed gate.

## Author Contributions [to be finalized]

[Placeholder — e.g., C.L. conceived the study, designed the contracts and probe suite, ran experiments, and wrote the manuscript; …]

## Funding [to be finalized]

[Placeholder — grant numbers to be added.]

## Competing Interests

The authors declare no competing interests. [To be confirmed by all authors.]

## Acknowledgements [to be finalized]

[Placeholder — compute resources (matpool RTX 5090 cluster), ENCODE/eCLIP and RNAcompete data producers, benchmark authors.]
