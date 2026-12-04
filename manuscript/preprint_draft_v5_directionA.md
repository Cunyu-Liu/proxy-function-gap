---
title: "Trained heads on frozen RNA representations outperform retrieval for sparsely profiled RNA-binding proteins under two eCLIP negative references"
subtitle: "Research manuscript · working version 5"
date: "4 December 2026"
fontsize: 11pt
bibliography: references.bib
csl: numeric.csl
geometry: "margin=0.86in"
colorlinks: true
linkcolor: black
urlcolor: blue
---

## Abstract

Crosslinking assays record sites occupied by an RNA-binding protein (RBP), leaving the choice of negative examples to the analyst. A predictor may therefore rank new sites for a familiar protein well while learning little that transfers to a new protein. We compared a shallow classifier with cosine nearest-neighbor retrieval on the same frozen RNA representations across 73 human RBPs measured in K562 and HepG2 cells. Positive sequences were clustered at 90% identity before fold assignment. When both methods received exactly the same training rows, the classifier improved mean average precision across the nine lowest-frequency proteins by 4.27 percentage points for RNA-FM against transcript-background windows and by 3.59 points against sites occupied by other RBPs. Corresponding gains for RiNALMo were 3.26 and 3.29 points. All nine proteins showed gains in all four within-cell comparisons. Transferring the trained predictors between the two cell lines retained mean gains of 1.61–4.03 points, with one protein-level reversal. In a separate panel of 12 proteins, similarity between positive-site 3-mer spectra correlated with transfer of a linear classifier across proteins. Preserving protein identities as the unit of permutation gave two-sided probabilities of 0.0478 and 0.0482 for RNA-FM and RiNALMo, respectively. In this panel, subtracting the embedding component linearly predicted from composition reduced mean AUROC by 2.93–4.47 points across the four encoder–reference combinations. Against same-gene ecCLIP reference sites in a third cell line, SSB retained a smaller average-precision gain of 0.44–1.32 points. In an in-vitro assay, predictor ordering changed on whole-protein holdout. These results identify a reproducible benefit for ranking new sites of known rare proteins and delimit what that benefit establishes about transfer to unfamiliar targets.

## Introduction

For an RBP with few observed sites, an experimentalist can rank candidates by similarity to known sites or fit a classifier to pretrained RNA sequence representations. Evaluating the choice requires holding out similar sequences as groups so that the test does not reward retrieval of a training example.

ENCODE eCLIP supplies protein- and cell-resolved observations of RNA binding [@vannostrand2020large]. Horlacher and colleagues compared negative references and both transfer directions for the same 73 shared RBPs [@horlacher2023systematic]. The base-resolution predictor iDeepB also evaluates cross-cell transfer [@liu2025ideepb]. A 94-dataset preprint examined how background choice changes the apparent contribution of a sequence model [@kesavan2026negatives]. We ask whether training a head improves on retrieval for individual sparse proteins under both references, whether that gain crosses cell lines, and whether resemblance between two proteins’ known sites predicts classifier transfer. The last comparison accounts for reuse of each protein in multiple pairs.

\newpage

## Results

### A trained head improves average precision for each of nine sparsely profiled proteins

We evaluated 146 protein–cell-line experiments under two negative references, yielding 292 binary tasks per encoder and fold. Both methods received embeddings from the same frozen RNA-FM or RiNALMo encoder [@chen2022rnafm; @penic2025rinalmo]. The shallow head used binary cross-entropy (BCE). The retrieval baseline retained one positive representative per training sequence cluster. On the primary analysis that first pooled each experiment's out-of-fold predictions, the mean tail average-precision gains over retrieval were 4.36 and 3.49 percentage points for RNA-FM and 3.22 and 2.97 for RiNALMo, in transcript-background and other-RBP order.

We next averaged paired differences within each protein and gave the proteins equal weight. Against cluster-deduplicated retrieval, the tail gains were 4.34 and 3.72 points for RNA-FM and 3.33 and 3.24 for RiNALMo. All nine tail, 14 intermediate and 50 abundant proteins showed positive differences under both references and encoders.

Cluster deduplication removed a mean of 19.23% of eligible training positives across the 18 tail experiments and five folds. To isolate the effect of fitting a head from the choice of training library, we reran retrieval with every training row used by the classifier. RNA-FM retained a mean gain of 4.27 points (95% protein bootstrap interval 3.53–4.95) against transcript background and 3.59 (3.20–3.95) against other sites. RiNALMo gained 3.26 (2.84–3.72) and 3.29 (2.70–3.79). All nine tail proteins improved on both metrics in all four comparisons (Fig. 1). Giving retrieval the omitted examples therefore did not explain the head's advantage.

![](../figures/Fig19_rbp_equal_library.pdf){width=84%}

**Figure 1. Gains for nine tail proteins with identical training libraries.** Points average paired differences across the two cell lines, five test folds and three head-training seeds. Bars show 95% intervals from 10,000 resamples of the nine observed proteins. Retrieval used all eligible positives and negatives, with $k$ selected on validation.

\newpage

### The benefit persists on average when the same protein is tested in the other cell line

We transferred each source classifier and its complete retrieval library from K562 to HepG2 and in the reverse direction. Each classifier used the original source-cell checkpoint. Retrieval used only source-cell validation to select its neighbor count. Against transcript background the cross-cell AP gain averaged 4.03 points for RNA-FM (95% protein bootstrap interval 3.39–4.63) and 2.91 for RiNALMo (2.61–3.24). Against other RBP sites the corresponding gains were 2.65 (1.79–3.47) and 1.61 (0.88–2.18). All eight means computed separately by source direction, encoder and reference were positive.

The mean masks a protein-level exception (Fig. 2). With RiNALMo and other-RBP negatives, SUPV3L1 had AP 0.457 for the head and 0.466 for retrieval, a loss of 0.81 points. The other eight proteins favored the head in that comparison. Checking the 275,637 target rows across tracks and folds found no sequence identical to a row of its corresponding source training or validation set. This check retains the possibility of close homologues and shared transcripts. The two cell lines belong to the same eCLIP collection.

![](../figures/Fig21_tail_cross_cell.pdf){width=76%}

**Figure 2. Paired changes in ranking performance within and across cell lines.** Each point denotes one of the nine tail proteins. Gains are the classifier AP minus full-library retrieval AP on matched target rows. The cross marks the equal-protein mean. The diagonal indicates identical gains for the two settings. SUPV3L1 is the sole negative cross-cell result.

\newpage

### Positive-site composition is associated with which protein pairs transfer well

We examined a separate K562 panel comprising six lowest-coverage and six highest-coverage eligible RBPs. For each ordered pair, we compared the target AUROC of a linear classifier fitted on the source with the cosine similarity of the two proteins' positive-site 3-mer profiles. The raw Spearman correlations were 0.440 for RNA-FM and 0.434 for RiNALMo. The 132 directed pairs share 12 protein identities. Simultaneously permuting row and column identities within the two abundance strata gave exact two-sided probabilities of 0.0478 and 0.0482. Both encoders used the same sites and permutations.

Some proteins may provide generally effective training data and some may be easy targets for almost any classifier. In an exploratory analysis, we removed average source and target effects from the ranks of each matrix. The residual correlations were 0.672 for RNA-FM and 0.649 for RiNALMo (12 and 7 extreme permutations, respectively, out of 518,400). Omitting each protein in turn gave ranges of 0.571–0.759 and 0.556–0.732. Thus particular protein pairings carry information beyond the mean performance of a source or target in this panel (Fig. 3). Shared motifs, transcript occupancy and cell-specific sampling remain plausible explanations.

![](../figures/Fig18_transfer_pairing.pdf){width=100%}

**Figure 3. Protein pairs with unusually similar spectra often show unusually good transfer.** Each matrix gives off-diagonal rank residuals after fitting separate source and target effects, standardized within matrix. Blue indicates values below the additive prediction and red values above it. Grey diagonal cells were excluded. Lines separate the six lowest-coverage from the six highest-coverage proteins. The spectrum is symmetric, while model transfer is directional.

The source and target assays can record identical windows. Reconstructing the original capped training indices identified 2,202 exact sequence matches among 2,919,334 target-row evaluations across the directed pairs. The largest pair-specific share was 2.10%, for TBRG4 to SUPV3L1. An evaluation counts once for each source applied to a target row. Even if every matching target sequence were deleted, the raw rank correlations would remain at least 0.418 for RNA-FM and 0.416 for RiNALMo, holding the source probes and composition profiles fixed (Methods). These bounds address the direction of the raw association. Near-homology and shared transcripts remain possible contributors.

\newpage

### A linear composition component contributes to ranking under both references

In the same 12 K562 experiments, we asked how a linear probe performs after subtracting the component of a frozen embedding predicted by U content, GC content and the 64 three-nucleotide frequencies. The projection was fitted only to training positives. The original and residual probes used identical training examples and were scored on the same held-out genomic windows.

AUROC and AP decreased in every protein for both encoders and references (Fig. 4). Under transcript background, mean RNA-FM AUROC fell from 0.8700 to 0.8318 and RiNALMo from 0.8948 to 0.8654. Under other-RBP negatives the changes were 0.7783 to 0.7335 and 0.7958 to 0.7554. Corresponding AP losses were 5.30 and 4.29 percentage points for transcript background and 5.85 and 5.81 points for other-RBP negatives. Thus a reference with smaller median U and GC imbalances still showed a measurable response to the projection. The residual probe remained above chance in every comparison. It may use unremoved composition, other sequence features or assay-related signals.

![](../figures/Fig20_composition_holdout.pdf){width=82%}

**Figure 4. Paired AUROC loss after subtracting a composition-predicted component.** Each point is the original-feature AUROC minus residual-feature AUROC on a common test set. The first six rows are the lower-coverage group, and the last six the higher-coverage group. Both groups were selected by site count; the estimates describe this panel.

\newpage

### Changing the reference changes what extra model capacity appears to buy

Training a shared scoring function with a protein-dependent low-rank component improved tail AUROC by 0.0153 and average precision by 0.0110 against transcript background in the fold-0, seed-0 screen. Against other RBP sites the same selected configuration lost 0.0879 AUROC and 0.0968 average precision relative to the prespecified best reference. Rank 16 and shrinkage 0.1 were selected on transcript-background validation. This screen failed the requirement for improvement on both tracks. Frequency-dependent within-class margins [@cao2019ldam] changed tier-level metrics by at most 0.004 in the corresponding screen. Confidence-weighted expert aggregation yielded tail average-precision differences of −0.0015 and +0.0018 relative to the metric-wise best single expert per task, an oracle comparison. Both three-seed intervals included zero.

The construction of the negative set helps interpret the discrepancy. With transcript-background windows, the median absolute difference in mean U content between positives and negatives across the 12 probe experiments was 5.77 percentage points. With sites assigned to other RBPs, it was 3.37. The corresponding GC differences were 7.31 and 2.72 points. For each measure the second reference was closer in ten of twelve experiments. Its sampling rule did not match on U, GC or 3-mers. Replacing the reference changes several properties of the examples at once.

### Assay and target shifts test different capabilities

An independently deposited HEK293T ecCLIP atlas profiled 67 tagged proteins [@karimzadeh2026atlas]. Sixteen symbols overlapped the 73-protein eCLIP panel, including one of its nine tail proteins, SSB. From 32,570 SSB crosslinks we obtained 24,678 pairs across 8,116 genes, matching an SSB positive to an observed site of another protein within the same gene and protocol. Without target fine-tuning, the head improved mean AP over retrieval from 0.5743 to 0.5863 (RNA-FM) and from 0.5702 to 0.5834 (RiNALMo) for HepG2-trained models. For K562-trained models these changes were 0.5881 to 0.5924 and 0.5893 to 0.5947. Dropping pairs containing a sequence seen in source training or validation removed at most four pairs per split and preserved the AP pattern. AUROC favored retrieval for the K562-trained RNA-FM models (0.5767 versus 0.5728 for the head). This is a matched, balanced test of one protein.

For an external assay using a different protocol, we trained RNA-FM heads on eCLIP and scored 520,896 PAR-CLIP positive windows from nine overlapping proteins [@mukherjee2019deciphering]. Macro AUROC was 0.6462 (seed SD 0.0026) with eCLIP transcript-background negatives, 0.6079 (0.0026) with eCLIP other-RBP negatives, and 0.6557 (0.0050) with gene-matched other-RBP PAR-CLIP negatives. The last two evaluations used the same trained head. The change from 0.6079 to 0.6557 therefore occurred at evaluation, without adapting the head to the new assay.

RNAcompete provides continuous in-vitro binding measurements [@ray2013compendium]. On held-out sequences for tail targets, mean Spearman correlation was 0.476 for the MLP, 0.430 for linear regression and 0.353 for retrieval. In the separately defined whole-protein holdout, correlations across all held-out targets were 0.112, 0.098 and 0.185 respectively. The target populations differ between these summaries. The ordering identifies a boundary to the ranking seen for familiar targets. In a separate eCLIP whole-protein detection task, deep-kNN's macro AUROC for distinguishing known from withheld proteins was about 0.508. Neither above-chance site discrimination nor a positive correlation between protein pairs establishes reliable detection of an unfamiliar protein.

\newpage

## Methods

**eCLIP units and splits.** The source collection comprised 223 experiments on 150 human RBPs. We analyzed the 73 assayed in both K562 and HepG2. Stranded, 101-nt GRCh38 windows were centered on processed crosslink sites using GENCODE transcript annotation. Frequency tiers were assigned from source site totals before restricting to the two-cell-line panel. Here, rare denotes relatively few observed sites in this collection. Protein abundance was not measured. The frozen split clustered positive sequences with CD-HIT-EST at 90% identity [@li2006cdhit]. For each of five test folds, the next fold cyclically served as validation and the remaining three assigned folds served as training. Unassigned rows were excluded. The transcript-background reference sampled annotated transcript windows outside the target's 300-nt exclusion zone. The other-RBP reference sampled other proteins' observed sites with replacement after excluding overlaps with the target. These labels describe experimental reference populations. Some sites in either reference may bind the target.

**Frozen-feature comparison.** We used mean-pooled frozen RNA-FM (640 features) and RiNALMo-Giga (1,280 features). Each task-specific classifier had a 256-unit hidden layer. With logit $z$, probability $p=1/(1+\exp(-z))$ and smoothed binary target $y'$, the loss per window was $-y'\log p-(1-y')\log(1-p)$. AdamW optimized the head with label smoothing 0.02. We restored the best accepted validation-AP checkpoint following 20 epochs without an improvement greater than 0.0001. For cosine kNN, validation tail average precision selected $k$ from 5, 10 and 20. The primary retrieval library retained one positive per identity cluster. A follow-up on the nine tail proteins used every training row eligible for the MLP. For this comparison we repeated validation separately per encoder, fold and reference before pairing test results. All 20 fold–reference–encoder choices selected $k=20$. We checked ordered test identifiers and labels against the accepted split and recomputed AUROC and AP for all 360 retrieval tasks from saved scores.

**Aggregation and uncertainty.** Average precision (AP, termed AUPRC in the output files) and AUROC were paired over the same evaluation rows. Primary estimates pooled out-of-fold scores within experiment, then averaged seed-level metrics and experiments. The protein sensitivity analysis instead computed each metric within its test fold before averaging paired differences across folds, seeds and cell lines. Two-sided 95% intervals resampled whole proteins within the tier, 10,000 times (seed 20261203). Both encoders and both metrics were retained. Training seeds share experimental data.

**Cross-cell transfer.** Each of the nine tail RBPs contributed both training directions. We used the same source training rows for retrieval and its paired head, read the three archived source checkpoints and evaluated the opposite cell line on the corresponding test fold. We selected $k$ by mean validation AP across the nine proteins in the source cell only, separately for each encoder, fold and reference. Every source grid selected 20. Source-cell test AUROC and AP reproduced the archived values within $2\times 10^{-7}$ before target analysis. We checked target window identities, ordering and labels against the frozen test rows, retaining repeated observations, and compared target sequences with the corresponding source training and validation sequences. Aggregation and intervals used the same equal-protein procedure as the within-cell comparison.

**Independent HEK293T ecCLIP.** We took the single tail protein shared with the public atlas, SSB, and the other 15 atlas proteins that also occurred in our E1 panel as reference donors. We expanded deposited hg38 single-base CIMS calls to strand-oriented 101-nt windows. Both members of each pair had to map by centre to the same unique GENCODE v42 BASIC gene on the same strand. We pooled distinct donor positions, excluded positions within 300 nt of any deposited same-strand SSB site and sampled without replacement within each gene (seed 20261204). Of 32,570 SSB centres, 25,096 mapped to an eligible unique gene and 24,678 could be paired. Both encoders used their original pooling pipeline; re-encoding 16 source controls checked compatibility with archived embeddings. The original other-RBP-reference source heads and full training libraries were transferred without target selection. We averaged the five source folds and three training seeds within each source cell line; these fits share one external target. A second analysis dropped both members of a pair if either exact sequence occurred in source training or validation.

**Cross-protein analysis.** The original frequency rule selected the six eligible tail proteins with the fewest observed sites and the six eligible head proteins with the most sites, all assayed in K562. Each legacy standardized L2-regularized logistic probe used positives versus transcript-background negatives for its source, capped at 20,000 training rows (seed 20261129). Each probe scored the full target set. Analysis excluded the diagonal, which contains training examples. We counted overlapping 3-mers in strand-oriented positive windows, normalized each protein's count vector to unit sum and compared profiles by cosine similarity. Spearman coefficients used midranks. Under the abundance-stratified null, all $6!\times6!$ common row-and-column permutations were enumerated. Two-sided probabilities used absolute distance from the conditional permutation mean, which can be nonzero. The exploratory adjusted comparison correlated residuals after separate least-squares fits of source and target categorical effects to each matrix's off-diagonal ranks. Leave-one-protein-out estimates refitted both models after each omission. The two raw probabilities describe unadjusted, encoder-specific tests of the original association.

**Composition projection.** Within each K562 experiment, we pooled positives and the two references and randomly assigned unique stranded genomic windows to 80% training and 20% test (seed 20261129). All rows at a given window shared its assignment. On training positives, an uncentered least-squares pseudoinverse mapped the 66 composition coordinates onto the frozen embedding. Subtracting that prediction defined each residual. For each reference we fitted a standardized binary logistic probe with a fixed L2 penalty ($C=1$, including the intercept) to at most 20,000 training rows, using the same row indices for both representations. All 96 fits used CUDA float64 optimization and reached a maximum absolute objective gradient below $10^{-5}$. Both encoders used exactly the same held-out window IDs and labels. Recomputing all 192 AUROC and AP values from the saved scores reproduced the reported results. This experiment replaced a withdrawn pipeline that reused negative rows and fitted the projection using held-out positives.

**Exact-sequence sensitivity.** For each edge let $q$ be the product of the retained fractions of positive and negative target rows. The full AUROC $A$ is a mixture of the clean AUROC, with weight $q$, and the other pair comparisons. Hence the clean AUROC lies between $\max(0,(A+q-1)/q)$ and $\min(1,A/q)$. Disjoint intervals order pairs even without their individual scores. For each edge we computed its lowest and highest possible rank, then bounded its contribution to the rank covariance using the sign of its centered spectrum rank. Dividing the positive lower bound by the maximum rank norm (attained without ties) yields a conservative lower bound on the new correlation. All target spectra remain fixed. This calculation yields no post-deletion permutation probability.

## Discussion

When the protein and cell line were familiar, fitting a shallow classifier improved site ranking over retrieval for each of the nine low-coverage RBPs, even with identical training libraries. Across the two eCLIP cell lines all four panel means remained positive, but SUPV3L1 lost that advantage in one comparison. The protein-level estimates distinguish a broadly shared gain from a guarantee for a given target. Comparisons here use frozen representations and the specified retrieval baseline; they do not establish superiority over specialized sequence models under a common training budget.

The composition projection and the reference change address different questions. The projection changes the representation at fixed labels and sites. Replacing transcript background with other-RBP sites changes the candidate population, including its sequence composition and transcript occupancy. Both references retained predictive information after projection, and both lost performance. Consequently the smaller U and GC differences under the other-RBP reference cannot by themselves explain which model or representation will rank its sites best.

Similar positive-site spectra identified pairs that tended to transfer well even after accounting for the average difficulty of a protein. These profiles aggregate all known positives for each target. Their present role is retrospective, and they would be unavailable for a target with no profiled sites. Co-binding, binding motif preferences, region-specific composition and assay biases could each generate this pattern. A separately specified 12-protein test relating the within-protein reference drop to whole-protein OOD degradation gave $\rho=0.378$ ($p=0.226$). It did not corroborate the proposed link to OOD failure.

The externally assayed PAR-CLIP and RNAcompete results constrain the interpretation of the eCLIP gain. A new experimental protocol can change the distribution of both positives and negatives, while withholding a protein also removes its training labels. The third-cell-line SSB result extends the AP ordering to same-gene negatives observed under one independent protocol. Its small gains, one AUROC reversal and limited target coverage matter. Fourteen of the sixteen overlapping proteins had high site coverage, and SSB was the only low-coverage match. This atlas cannot establish the distribution of third-cell-line gains across the nine original tail targets.

**Model capacity.** The RNA-FM adaptation comparison has a validation-selected LoRA rank of 16. All 292 fold-0 tests for the first seed passed verification. The remaining seed and fold runs and the matched full-tuning control are outstanding. Ranking frozen and fine-tuned encoders requires that comparison.

## Data and code

Public source assays are identified in the references. Benchmark and analysis code are available in the [project repository](https://github.com/Cunyu-Liu/proxy-function-gap/tree/main/code_rareseq). The frozen split identifier is `e0-v2-id90-strict3train-main`. The evidence index lists the source tables and analysis scripts. The release of derived predictions and the final author, funding, competing-interest and contribution statements remain to be confirmed before submission.

### Evidence index

E1 per-protein differences and intervals are in `e1_rbp_sensitivity_20261203` (cluster representatives) and `e1_tail_same_library_20261204` (identical libraries) under the E1 results directory. Cross-cell scores, direction-specific results and exact-sequence counts are summarized in `e1_tail_cross_cell_20261204`. The `p0_transfer_node_test` directory under `figures/data_20261128` contains both transfer analyses and the per-class overlap table. The `p0_residual_v2` directory contains the paired composition-probe outputs and verification record. The corresponding analysis scripts are in `code_rareseq`. Head and expert comparisons are in `m_a_selected`, `m_ldam_m05` and `m_b_f0_s0`. External HEK293T matching, score summaries and independent replay are in `E5_OOD/results/ecclip_ssb_matched_20261204`. Other external assay summaries are in `figures/data/parclip_p20` and `figures/data/rnacompete_ray2013_final`. The whole-protein diagnostic is in `p0_4_e5holdout/p0_4_linkage.json` under `figures/data_20261128`.

\newpage

## References

::: {#refs}
:::
