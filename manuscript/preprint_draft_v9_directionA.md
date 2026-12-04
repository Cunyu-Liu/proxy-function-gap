---
title: "Trained heads on frozen RNA representations outperform retrieval for sparsely profiled RNA-binding proteins under two eCLIP negative references"
subtitle: "Research manuscript · working version 9"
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

Crosslinking assays locate occupied RNA sites but rarely identify confirmed negatives. We asked how background choice and training supervision affect site ranking for nine sparsely profiled RNA-binding proteins in a 73-protein human eCLIP panel. With identical training libraries and frozen RNA-FM or RiNALMo representations, a trained classifier exceeded cosine retrieval for every low-coverage protein under both negative references. The mean within-cell gain ranged from 3.26 to 4.27 average-precision (AP) points. Half of the sampled other-protein negatives came from the opposite cell line. Restricting donor origin in training and cross-cell testing preserved mean gains of 2.92 and 1.67 points at 50% positive prevalence. The heads also exceeded a matched 101-nt sequence CNN by 3.23 and 3.84 points. Against a 400-nt CNN, most of the gain came from LARP7 and SSB. In the first held-out fold, a 73-output network using sequence and region annotations led the eCLIP panel, while both heads ranked higher in independent SSB and TROVE2 assays. On a third target, the RiNALMo head ranked the mitochondrial tRNA bound by FASTKD4 among the top three of eleven held-out HeLa candidates for both sources and all three seeds. Positive-site composition correlated with cross-protein transfer after accounting for repeated protein pairs. The results support training a head for familiar, sparsely profiled proteins and show where that advantage depends on the comparator and assay.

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

The mean masks a protein-level exception (Fig. 2). With RiNALMo and other-RBP negatives, SUPV3L1 had AP 0.457 for the head and 0.466 for retrieval, a loss of 0.81 points. The other eight proteins favored the head in that comparison. Checking the 275,637 target rows across tracks and folds found no sequence identical to a row of its corresponding source training or validation set. This check retains the possibility of close homologues and shared transcripts. The two cell lines belong to the same eCLIP collection and share a donor pool for the other-RBP reference. We reconstructed all 69,744 negative draws used in the five disjoint test folds of the 18 low-coverage experiments. Of these, 35,034 (50.23%) had been drawn from an assay in the other cell line.

![](../figures/Fig21_tail_cross_cell.pdf){width=76%}

**Figure 2. Paired changes in ranking performance within and across cell lines.** Each point denotes one of the nine tail proteins. Gains are the classifier AP minus full-library retrieval AP on matched target rows. The cross marks the equal-protein mean. The diagonal indicates identical gains for the two settings. SUPV3L1 is the sole negative cross-cell result.

\newpage

### Donor origin in the cross-cell comparison

Restricting test negatives to target-cell donors retained 34,710 of 69,744 draws. At 50% positive prevalence, the RNA-FM and RiNALMo heads gained 2.80 and 1.74 AP points over retrieval, compared with 2.63 and 1.59 in the mixed pool. Paired changes were +0.17 (95% protein bootstrap interval −0.02 to +0.36) and +0.15 (−0.03 to +0.37). The mixed test pool did not explain the head advantage.

When source training and validation also used only source-cell donors, mean standardized AP gains were +2.92 points for RNA-FM (95% interval +1.94 to +4.07) and +1.67 for RiNALMo (+0.71 to +2.59). All nine proteins improved with RNA-FM and eight with RiNALMo. SUPV3L1 lost 0.98 points with RiNALMo. At observed prevalence, AP gains averaged +2.16 and +1.20 points; AUROC gains were +2.00 and +1.38.

### A sequence-only convolutional comparator on the same windows

Against Pysster-101, the mean within-cell AP differences for the RNA-FM and RiNALMo heads were +0.67 and +1.19 percentage points with transcript-background negatives and +1.71 and +2.34 points with other-RBP negatives. Across cells, the two heads gained 0.78 and 1.25 points against transcript background and 2.29 and 2.67 against other-RBP sites (Fig. 3). LARP7 and SSB accounted for the largest cross-cell other-RBP differences (8.24–10.88 points across those proteins and encoders). TBRG4 favored the CNN under both encoders. For SSB, the only tail target in HEK293T, external AP averaged 0.5399 for Pysster-101, 0.5894 for RNA-FM and 0.5891 for RiNALMo. All contrasts used paired rows from 540 converged CNN fits and their corresponding frozen heads. Training objectives and checkpoint-selection criteria differ between these recipes.

![](../figures/Fig22_tail_sequence_baseline.pdf){width=96%}

**Figure 3. Head–CNN differences by protein and reference.** Symbols give the AP difference for each encoder, averaged within protein over five folds, three seeds and two cell directions. An open symbol shows the equal-protein mean. Values below zero favor the sequence-only CNN.

\newpage

### A reference-dependent contrast and a fixed score combination

After inspecting fold 0, seed 0, we specified two analyses for the four remaining test folds and all three seeds. The first estimated the head–CNN AP difference against other-RBP sites minus the corresponding difference against transcript background. In RNA-FM and RiNALMo order, within-cell interactions were +0.88 (−0.11 to +1.87) and +0.98 (−0.50 to +2.91) percentage points. Cross-cell interactions were +1.22 (+0.26 to +2.24) and +1.20 (−0.34 to +2.93) points. All four estimates had the predicted sign. Only the cross-cell RNA-FM interval excluded zero. Parentheses give 95% protein bootstrap intervals. These folds excluded the discovery test fold but reused the same proteins and overlapping training sets.

For the second analysis, we mapped each component score into its own source-validation percentile, giving ties half weight. We averaged the two percentiles and compared this fixed blend with the single model having greater source-validation AP. No target labels determined the transform, weights or choice of comparator. Table 1 gives all four settings in the nine-protein panel.

| Evaluation and reference | RNA-FM blend minus selected single | RiNALMo blend minus selected single |
|:---|---:|---:|
| Within cell, transcript background | +1.34 (+0.91 to +1.67) | +1.37 (+0.95 to +1.75) |
| Within cell, other RBP sites | +0.84 (+0.24 to +1.40) | +0.80 (−0.08 to +1.62) |
| Across cells, transcript background | +1.40 (+0.99 to +1.78) | +1.79 (+1.06 to +2.60) |
| Across cells, other RBP sites | −0.40 (−1.70 to +0.63) | −0.38 (−1.97 to +0.96) |

**Table 1. Change in AP from averaging source-validation percentiles.** Entries are percentage points with 95% protein bootstrap intervals. Exact source-validation ties selected the trained head. Proteins received equal weight.

On transcript background, combining scores improved the panel mean over both components within and across cell lines. Nine of nine proteins improved over validation selection in both cross-cell encoder comparisons. On other-RBP sites, the mean cross-cell AP of the blend fell below the selected single model and the frozen head. It still exceeded the CNN. The anticipated benefit across both references did not persist.

In the single external HEK293T target SSB, over the same four source folds the blend changed AP by −1.77 and −1.51 points relative to validation selection. All external comparisons reuse the same matched target sites.

\newpage

### Positive-site composition is associated with which protein pairs transfer well

We examined a separate K562 panel comprising six lowest-coverage and six highest-coverage eligible RBPs. For each ordered pair, we compared the target AUROC of a linear classifier fitted on the source with the cosine similarity of the two proteins' positive-site 3-mer profiles. The raw Spearman correlations were 0.440 for RNA-FM and 0.434 for RiNALMo. The 132 directed pairs share 12 protein identities. Simultaneously permuting row and column identities within the two abundance strata gave exact two-sided probabilities of 0.0478 and 0.0482. Both encoders used the same sites and permutations.

Some proteins may provide generally effective training data and some may be easy targets for almost any classifier. In an exploratory analysis, we removed average source and target effects from the ranks of each matrix. The residual correlations were 0.672 for RNA-FM and 0.649 for RiNALMo (12 and 7 extreme permutations, respectively, out of 518,400). Omitting each protein in turn gave ranges of 0.571–0.759 and 0.556–0.732. Thus particular protein pairings carry information beyond the mean performance of a source or target in this panel (Fig. 4). Shared motifs, transcript occupancy and cell-specific sampling remain plausible explanations.

![](../figures/Fig18_transfer_pairing.pdf){width=100%}

**Figure 4. Protein pairs with unusually similar spectra often show unusually good transfer.** Each matrix gives off-diagonal rank residuals after fitting separate source and target effects, standardized within matrix. Blue indicates values below the additive prediction and red values above it. Grey diagonal cells were excluded. Lines separate the six lowest-coverage from the six highest-coverage proteins. The spectrum is symmetric, while model transfer is directional.

The source and target assays can record identical windows. Reconstructing the original capped training indices identified 2,202 exact sequence matches among 2,919,334 target-row evaluations across the directed pairs. The largest pair-specific share was 2.10%, for TBRG4 to SUPV3L1. An evaluation counts once for each source applied to a target row. Even if every matching target sequence were deleted, the raw rank correlations would remain at least 0.418 for RNA-FM and 0.416 for RiNALMo, holding the source probes and composition profiles fixed (Methods). These bounds address the direction of the raw association. Near-homology and shared transcripts remain possible contributors.

\newpage

### A linear composition component contributes to ranking under both references

In the same 12 K562 experiments, we asked how a linear probe performs after subtracting the component of a frozen embedding predicted by U content, GC content and the 64 three-nucleotide frequencies. The projection was fitted only to training positives. The original and residual probes used identical training examples and were scored on the same held-out genomic windows.

AUROC and AP decreased in every protein for both encoders and references (Fig. 5). Under transcript background, mean RNA-FM AUROC fell from 0.8700 to 0.8318 and RiNALMo from 0.8948 to 0.8654. Under other-RBP negatives the changes were 0.7783 to 0.7335 and 0.7958 to 0.7554. Corresponding AP losses were 5.30 and 4.29 percentage points for transcript background and 5.85 and 5.81 points for other-RBP negatives. Thus a reference with smaller median U and GC imbalances still showed a measurable response to the projection. The residual probe remained above chance in every comparison. It may use unremoved composition, other sequence features or assay-related signals.

![](../figures/Fig20_composition_holdout.pdf){width=82%}

**Figure 5. Paired AUROC loss after subtracting a composition-predicted component.** Each point is the original-feature AUROC minus residual-feature AUROC on a common test set. The first six rows are the lower-coverage group, and the last six the higher-coverage group. Both groups were selected by site count; the estimates describe this panel.

\newpage

### Changing the reference changes what extra model capacity appears to buy

Training a shared scoring function with a protein-dependent low-rank component improved tail AUROC by 0.0153 and average precision by 0.0110 against transcript background in the fold-0, seed-0 screen. Against other RBP sites the same selected configuration lost 0.0879 AUROC and 0.0968 average precision relative to the prespecified best reference. Rank 16 and shrinkage 0.1 were selected on transcript-background validation. This screen failed the requirement for improvement on both tracks. Frequency-dependent within-class margins [@cao2019ldam] changed tier-level metrics by at most 0.004 in the corresponding screen. Confidence-weighted expert aggregation yielded tail average-precision differences of −0.0015 and +0.0018 relative to the metric-wise best single expert per task, an oracle comparison. Both three-seed intervals included zero.

The construction of the negative set helps interpret the discrepancy. With transcript-background windows, the median absolute difference in mean U content between positives and negatives across the 12 probe experiments was 5.77 percentage points. With sites assigned to other RBPs, it was 3.37. The corresponding GC differences were 7.31 and 2.72 points. For each measure the second reference was closer in ten of twelve experiments. Its sampling rule did not match on U, GC or 3-mers. Replacing the reference changes several properties of the examples at once.

### Assay and target shifts test different capabilities

An independently deposited HEK293T ecCLIP atlas profiled 67 tagged proteins [@karimzadeh2026atlas]. Sixteen symbols overlapped the 73-protein eCLIP panel, including one of its nine tail proteins, SSB. From 32,570 SSB crosslinks we obtained 24,678 pairs across 8,116 genes, matching an SSB positive to an observed site of another protein within the same gene and protocol. Without target fine-tuning, the head improved mean AP over retrieval from 0.5743 to 0.5863 (RNA-FM) and from 0.5702 to 0.5834 (RiNALMo) for HepG2-trained models. For K562-trained models these changes were 0.5881 to 0.5924 and 0.5893 to 0.5947. Dropping pairs containing a sequence seen in source training or validation removed at most four pairs per split and preserved the AP pattern. AUROC favored retrieval for the K562-trained RNA-FM models (0.5767 versus 0.5728 for the head). This is a matched, balanced test of one protein.

For an external assay using a different protocol, we trained RNA-FM heads on eCLIP and scored 520,896 PAR-CLIP positive windows from nine overlapping proteins [@mukherjee2019deciphering]. Macro AUROC was 0.6462 (seed SD 0.0026) with eCLIP transcript-background negatives, 0.6079 (0.0026) with eCLIP other-RBP negatives, and 0.6557 (0.0050) with gene-matched other-RBP PAR-CLIP negatives. The last two evaluations used the same trained head. The change from 0.6079 to 0.6557 therefore occurred at evaluation, without adapting the head to the new assay.

RNAcompete provides continuous in-vitro binding measurements [@ray2013compendium]. On held-out sequences for tail targets, mean Spearman correlation was 0.476 for the MLP, 0.430 for linear regression and 0.353 for retrieval. In the separately defined whole-protein holdout, correlations across all held-out targets were 0.112, 0.098 and 0.185 respectively. The target populations differ between these summaries. The ordering identifies a boundary to the ranking seen for familiar targets. In a separate eCLIP whole-protein detection task, deep-kNN's macro AUROC for distinguishing known from withheld proteins was about 0.508. Neither above-chance site discrimination nor a positive correlation between protein pairs establishes reliable detection of an unfamiliar protein.

\newpage

### The sequence baseline with cell-restricted donors

We trained 270 additional Pysster-101 models on the same source-cell training and validation windows used by the donor-restricted heads. Each model was evaluated on the paired target-cell rows. The head-minus-CNN differences in AP standardized to 50% positive prevalence were +3.23 points (95% protein interval +0.86 to +6.42; 9/9 proteins) for RNA-FM and +3.84 points (95% protein interval +0.82 to +7.61; 8/9 proteins) for RiNALMo. TBRG4 was the single exception for RiNALMo (−0.29 points). LARP7 and SSB had the largest gains with both encoders. These comparisons fix window size and donor origin. They still combine differences in pretraining, architecture and training objective. Across the five folds and three seeds, the heads exceeded both retrieval and Pysster-101 in 27 of 36 protein–source–encoder means. DHX30, LARP7, SSB, TROVE2 and WDR43 favored the head in all four source–encoder combinations. SUPV3L1 and TBRG4 each did so in one of four.

### An independent TROVE2 iCLIP assay with local background

Ro60 (TROVE2) iCLIP in GM12878 provides a second low-coverage protein in an external cell line [@hung2015ro60]. Filtering the deposited hg19 peaks at a minimum score of 5 and collapsing duplicate stranded intervals reproduced the published counts of 2,445 in GM12878 and 8,273 in K562. We used all qualifying GM12878 peaks. Neither the same-strand nor the unstranded interval overlap with K562 reproduced the published shared-site count, and we made no shared-site selection.

We mapped each peak and its midpoint separately to GRCh38 and retained 2,437 usable GM12878 centers. Each center was paired, where possible, with a local window in the same gene, on the same strand and with the same BASIC-exon status. Of the 2,437 centers, 978 lacked a unique annotated gene and 637 lacked an eligible local control. The 822 retained pairs spanned 710 genes, including 188 pairs with exonic centers. These windows center on reported peaks of median width 43 bp. The controls are unlabeled nearby sequence.

| Encoder | Source | Head AP | Retrieval AP | Δ AP (95% interval) | Δ AUROC |
|:---|:---|---:|---:|---:|---:|
| RNA-FM | HepG2 | 0.5594 | 0.5398 | +1.96 (+0.68, +3.31) | +0.89 |
| RNA-FM | K562 | 0.6149 | 0.6046 | +1.03 (−0.61, +2.67) | −1.61 |
| RiNALMo | HepG2 | 0.5978 | 0.5655 | +3.23 (+1.92, +4.69) | +4.08 |
| RiNALMo | K562 | 0.6595 | 0.6286 | +3.09 (+1.49, +4.70) | +1.95 |

**Table 2. Transfer to GM12878 TROVE2 iCLIP.** Differences are head minus retrieval in percentage points. Each row averages five source folds and three seeds on the same 822 target pairs. All four AP differences remained positive after removing entire pairs containing a sequence seen during source training or validation. The K562-trained RNA-FM head lost AUROC on both sets. AP intervals are from a post hoc paired bootstrap of 710 target genes (10,000 draws), conditional on the fitted models and eligible test panel. The K562-trained RNA-FM AP interval includes zero.

\newpage

### Longer sequence windows and shared protein supervision

Across all five folds and three seeds, extending Pysster from 101 to 400 nt on 102,769 eligible test rows across both directions raised mean AP50 by 0.57 points (95% protein interval −0.27 to 1.48). Five proteins improved. The small average conceals a 3.14-point gain for DHX30 and a 1.26-point loss for LARP7. On these same long-context-eligible windows, the frozen RNA-FM and RiNALMo heads exceeded Pysster-400 by 2.64 points (-0.36 to 6.50) and 3.31 points (-0.11 to 7.93), respectively. Each head exceeded Pysster-400 in five of nine proteins. LARP7 and SSB gained 11.42–15.22 points across the two encoders. For the other seven proteins, the descriptive means were −0.13 and +0.10 points, respectively. Both nine-protein intervals include zero (Fig. 6a). We refitted 234 of 540 heads after flank exclusions; the other 306 retained the original training and validation rows.

The multi-label residual network Multi-resBind [@zhao2021multiresbind; @horlacher2023systematic] ranked highest on average in fold 0, seed 0, when testing the same 18,840 eligible windows against all comparators. AP50 was 0.6620 for Multi-resBind, 0.6357 for the RiNALMo head, 0.6228 for the RNA-FM head and 0.5765 for Pysster-101. Multi-resBind exceeded the two heads in six and seven of nine proteins, respectively. On SSB both heads led. The multi-task comparison in Figure 6b covers a single fold and seed.

![](../figures/Fig23_tail_strong_baselines_context-full.pdf){width=84%}

**Figure 6. Frozen heads against two stronger sequence comparators.** Positive values favor the head. Each point averages both directions for one protein, across five folds and three seeds in panel A and one fold and seed in panel B. Horizontal intervals on the mean resample the nine proteins. Each panel uses its own matched subset. The Pysster comparison holds source training and validation rows fixed across methods. Multi-resBind additionally sees genomic annotation and labels for 73 proteins.

\newpage

### External sites in regions held out of source training

We applied the same fold-0 models to two independent experiments. Each external positive and its matched background site had to fall in the same held-out region fold. Both pair members had to be disjoint in position and sequence from the corresponding training and validation data for either source cell and model family. Across the five folds, this retained 24,574 of 24,678 SSB pairs and 817 of 822 TROVE2 pairs. Fold 0 contained 4,824 SSB pairs from 943 genes and 107 TROVE2 pairs from 91 genes. Results below use only those pairs and the first training seed.

| External target | eCLIP source | Multi-resBind | RNA-FM head | RiNALMo head |
|:---|:---|---:|---:|---:|
| HEK293T SSB | HepG2 | 0.537 | 0.570 | 0.585 |
| HEK293T SSB | K562 | 0.575 | 0.594 | 0.596 |
| GM12878 TROVE2 | HepG2 | 0.500 | 0.520 | 0.599 |
| GM12878 TROVE2 | K562 | 0.533 | 0.588 | 0.591 |

**Table 3. Average precision on external fold-0 pairs.** HEK293T SSB uses other proteins' observed sites in the same gene. GM12878 TROVE2 uses local unlabelled controls matched on gene, strand and exon status. Each source cell provides an independently fitted model. The two encoders share a Multi-resBind comparator within each row.

Both frozen heads exceeded Multi-resBind for each external protein and source. The head's gain ranged from 1.85 to 4.75 AP points on SSB and from 1.96 to 9.92 on TROVE2. Matching each external comparison to its eCLIP result by protein, training cell and encoder identified five changes in ordering. All four K562-trained comparisons favored Multi-resBind internally and the head externally. Among the four HepG2-trained comparisons, only RNA-FM on TROVE2 changed order, from an internal Multi-resBind advantage of 0.06 AP50 points. The other three already favored the head. Protocol, cell and negative reference change together. Each assay provides one external protein with a binary site-ranking endpoint. The complete five-fold, three-seed comparison is ongoing.

Two sensitivity analyses examined the interpretation of the eCLIP first fold. Counting each 50-nt tile once retained 15,467 tiles and preserved the mean ordering. Aligning region annotations to RNA orientation on the negative strand increased Multi-resBind AP50 by 0.46 points relative to the benchmark code's reference order (95% protein interval −0.30 to 1.35). A fixed score dividing each target probability by the sum of the other 72 outputs changed AP50 by −0.23 points (−1.01 to 0.62), despite positive correlations between predicted and observed numbers of other proteins in source validation.

To test whether the heads and Multi-resBind make complementary errors, we ranked each model's scores against the same eligible source-validation windows (20,236 in total), separately by protein and training cell. We averaged the two percentile ranks with equal weights. Relative to the single model with higher source-validation AP50, the mean cross-cell change was −0.34 points for RNA-FM (95% protein interval −1.64 to +1.03) and −0.04 for RiNALMo (−1.44 to +1.59). The blend exceeded Multi-resBind in all eight external comparisons and the frozen head in two. Both gains over the head were about 0.2 AP points and their paired gene-bootstrap intervals included zero. Folds 1–4 are reserved for confirming this rule.

\newpage

### Auxiliary protein labels influence ranking through the shared network

The multi-task network sees a much larger pool of occupied RNA sites than a single-protein head. We asked whether gradients from its 64 non-tail targets also contribute to the nine-protein advantage. We trained two versions of the 73-output model from the same initialization in each source cell. Both saw identical tiles, mini-batches, labels, class weights and validation endpoints. In the intervention, the 64 auxiliary outputs still learned their readout weights, but their losses could not update the shared features. Only the nine target losses could do so. A direct gradient check on each source confirmed that the intervention preserved every logit and readout gradient at the same weights and eliminated auxiliary contributions to the shared feature gradient.

The specified blocked-minus-original contrast was −2.53 AP50 percentage points (95% protein interval −4.56 to −0.71) in fold 0, seed 0. Figure 7 expresses the same paired effects as gains from permitting auxiliary gradients. Seven of nine proteins benefited. LARP7 gained 9.43 points, while DHX30 and TBRG4 lost 0.95 and 1.38 points. Counting each tile once gave a mean gain of 2.74 points (1.02 to 4.75). This intervention identifies a contribution from the auxiliary losses under the shared 73-output validation rule. The effect includes differences in which epoch validation selected.

On independent HEK293T SSB sites, allowing auxiliary gradients increased AP by 1.66 points (95% paired gene interval 0.78 to 2.52) with HepG2 training and by 3.13 (1.97 to 4.22) with K562 training. On GM12878 TROVE2, the same changes were −2.36 (−7.59 to 2.91) and −4.47 (−11.04 to 1.32) points. The first fold motivated the intervention and is exploratory. The specified confirmation uses folds 1–4 and all three seeds on both source cells.

![](../figures/Fig25_auxiliary_gradient_effect.pdf){width=82%}

**Figure 7. Effect of permitting the 64 auxiliary losses to update shared features.** Positive values favor full sharing. Each eCLIP protein averages both transfer directions. Intervals represent the nine-protein mean (a) or resampling target genes within each external assay (b). All values use fold 0 and seed 0.

\newpage

### Recovery of a published mitochondrial RNA target in HeLa

FASTKD4 (TBRG4) binds mitochondrial tRNA-Glu (MT-TE). Ohkubo and colleagues identified this target in HeLa by HITS-CLIP and confirmed enrichment by immunoprecipitation and qPCR in HAP1 cells [@ohkubo2021fastk]. We asked where each eCLIP-trained model would place the annotated locus in a list of candidates from source-unseen regions on the same mitochondrial strand. The existing grid placed one 50-nt tile across 25 of the 69 annotated bases. Among the eleven eligible minus-strand tiles in its held-out fold, this tile had the highest mean normalized anti-FASTKD4 coverage after subtraction of anti-HA coverage (Fig. 8a).

Neither source contributed mitochondrial minus-strand training or validation rows in this fold. Across both source strands, no training or validation input physically overlapped the scored locus input. Both sources supplied other mitochondrial regions on the plus strand during training: the frozen heads saw 48 and 43 TBRG4-positive windows from HepG2 and K562, and Multi-resBind saw 22 and 19 TBRG4-positive tiles. With either source cell, RiNALMo placed the target in the first three positions for every seed. Its ranks were 3, 1 and 1 with HepG2 training and 1, 3 and 1 with K562 training. RNA-FM placed it fourth or fifth with HepG2 and eighth or ninth with K562. Multi-resBind ranked it first, sixth and second with HepG2, and third, tenth and tenth with K562 (Fig. 8b).

![](../figures/Fig24_fastkd4_hela_mito.pdf){width=99%}

**Figure 8. Measured coverage and rank of one independently reported FASTKD4 locus.** (a) Each trace averages three HeLa libraries. The shaded interval marks MT-TE and the teal segment marks the scored 50-nt tile. Coordinates are 1-based on the mitochondrial reference. (b) Each symbol gives one training seed's rank among the same eleven candidates. Rank 1 is highest. All eighteen ranks refer to one biological locus.

Across the eleven minus-strand tiles, descriptive Spearman correlations between RiNALMo scores and measured enrichment ranged from 0.30 to 0.74 across the six fitted heads. Across 139 plus-strand tiles in the same fold, the range was −0.19 to 0.20. Recovering this tRNA does not establish a general mitochondrial ranking advantage. The continuous coverage analysis in other eligible folds is pending.

\newpage

## Methods

**eCLIP units and splits.** The source collection comprised 223 experiments on 150 human RBPs. We analyzed the 73 assayed in both K562 and HepG2. Stranded, 101-nt GRCh38 windows were centered on processed crosslink sites using GENCODE transcript annotation. Frequency tiers were assigned from source site totals before restricting to the two-cell-line panel. The 18 tail protein–cell experiments contained 582–7,632 deposited positive observations each. After assigning regions and holding out validation and test folds, individual fits had 316–4,620 positive training windows (median 2,031.5 across 90 experiment–fold combinations). Here, rare denotes relatively few observed sites in this collection. Protein abundance was not measured. The frozen split clustered positive sequences with CD-HIT-EST at 90% identity [@li2006cdhit]. For each of five test folds, the next fold cyclically served as validation and the remaining three assigned folds served as training. Unassigned rows were excluded. The transcript-background reference sampled annotated transcript windows outside the target's 300-nt exclusion zone. For the other-RBP reference, our benchmark reconstruction pooled donor experiments from both cell lines, excluded the target protein from both, removed donor intervals overlapping the target experiment's positives, and sampled the remaining donor centres with replacement. A K562 or HepG2 designation therefore identifies the positive assay; other-RBP negatives in the original analysis can come from either cell line. These labels describe experimental reference populations. Some sites in either reference may bind the target.

**Frozen-feature comparison.** We used mean-pooled frozen RNA-FM (640 features) and RiNALMo-Giga (1,280 features). Each task-specific classifier had a 256-unit hidden layer. With logit $z$, probability $p=1/(1+\exp(-z))$ and smoothed binary target $y'$, the loss per window was $-y'\log p-(1-y')\log(1-p)$. AdamW optimized the head with label smoothing 0.02. We restored the best accepted validation-AP checkpoint following 20 epochs without an improvement greater than 0.0001. For cosine kNN, validation tail average precision selected $k$ from 5, 10 and 20. The primary retrieval library retained one positive per identity cluster. A follow-up on the nine tail proteins used every training row eligible for the MLP. For this comparison we repeated validation separately per encoder, fold and reference before pairing test results. All 20 fold–reference–encoder choices selected $k=20$. We checked ordered test identifiers and labels against the accepted split and recomputed AUROC and AP for all 360 retrieval tasks from saved scores.

**Aggregation and uncertainty.** Average precision (AP, termed AUPRC in the output files) and AUROC were paired over the same evaluation rows. Primary estimates pooled out-of-fold scores within experiment, then averaged seed-level metrics and experiments. The protein sensitivity analysis instead computed each metric within its test fold before averaging paired differences across folds, seeds and cell lines. Two-sided 95% intervals resampled whole proteins within the tier, 10,000 times (seed 20261203). Both encoders and both metrics were retained. Training seeds share experimental data.

**Cross-cell transfer.** Each of the nine tail RBPs contributed both training directions. We used the same source training rows for retrieval and its paired head, read the three archived source checkpoints and evaluated the opposite cell line on the corresponding test fold. We selected $k$ by mean validation AP across the nine proteins in the source cell only, separately for each encoder, fold and reference. Every source grid selected 20. Source-cell test AUROC and AP reproduced the archived values within $2\times 10^{-7}$ before target analysis. We checked target window identities, ordering and labels against the frozen test rows, retaining repeated observations, and compared target sequences with the corresponding source training and validation sequences. Aggregation and intervals used the same equal-protein procedure as the within-cell comparison.

**Negative-donor provenance.** We replayed the original per-fold sampling from the ordered donor pool, preserving repeated draws and excluding both experiments for the target RBP. We reapplied the interval and reference-sequence filters and matched the recovered stranded sequence and identifier to each archived row. Donor origin refers to the experiment actually drawn; another experiment can observe the same site. Restrictions to one donor cell change the class ratio. For prevalence-standardized AP, we assigned equal total mass to positives and negatives and computed average precision with ties grouped. We retained natural-prevalence AP and AUROC alongside that measure.

**Donor-restricted cross-cell transfer.** We first kept the archived models and restricted test negatives according to the cell of the donor experiment. All target positives were retained. We then removed other-cell donor draws from source training, source validation and target testing. We refitted each frozen head on the remaining rows and supplied exactly the same positive and negative rows to retrieval. All model hyperparameters were inherited from the main analysis. For each encoder, source cell and fold, the nine proteins’ mean source-validation AP selected the neighbor count. We applied the selected library and trained model to the opposite cell. This restriction also reduces the number of source negatives, so comparisons with the original fits combine donor origin and sample size.

**Sequence-only comparator.** On the 18 low-coverage experiments, Pysster-101 used the same training, validation and test rows as the frozen heads. We implemented the published 101-nt variant of Pysster in PyTorch [@horlacher2023systematic]. Three valid convolutions with 150 filters of length 14 each fed twofold max pooling, a 100-unit hidden layer and two-class softmax. Input, convolutional and hidden dropout were 0.1, 0.3 and 0.6. Adam started at 0.0005. Source-training class frequencies supplied the weights. The learning rate halved after five epochs without a validation-loss improvement of 0.0001; training stopped after 15 epochs without a lower validation loss and restored the best checkpoint. We verified the input rows and independently replayed sampled checkpoint probabilities using channels-last kernels. The original benchmark also used longer sequence windows, structural inputs and multitask methods. This comparison fixes input length and evaluates the single-task sequence model.

**Multi-task model and longer-context comparison.** We used the eCLIP benchmark implementation's 50-nt grid within strand-specific BASIC transcript regions, added 50 nt at each end and marked all source proteins observed in each occupied tile. The original Multi-resBind paper used 100-nt bins in its own eCLIP analysis [@zhao2021multiresbind]. Our PyTorch implementation follows the benchmark's sequence and region inputs and the authors' residual architecture. The two cell lines supplied separate 73-output models. At a given fold, three region folds supplied training tiles and one supplied source validation. We used Adam and weighted binary cross-entropy for training, restored the checkpoint with the lowest unweighted validation loss after 15 epochs without improvement, and verified predictions by independent channels-last computation. The median numbers per protein and fold were 1,547 positive and 305,531 other occupied tiles. The corresponding single-protein heads used medians of 2,031.5 positive and 1,020 negative windows. Supervision and input features therefore differ between methods. The 400-nt Pysster analysis used paired source and target rows for both window sizes, removing ambiguous flanks and physically overlapping windows before fitting. For external comparisons, we evaluated each pair only in its assigned fold and checked source validation scores against archived head predictions.

**Independent HEK293T ecCLIP.** We took the single tail protein shared with the public atlas, SSB, and the other 15 atlas proteins that also occurred in our E1 panel as reference donors. We expanded deposited hg38 single-base CIMS calls to strand-oriented 101-nt windows. Both members of each pair had to map by centre to the same unique GENCODE v42 BASIC gene on the same strand. We pooled distinct donor positions, excluded positions within 300 nt of any deposited same-strand SSB site and sampled without replacement within each gene (seed 20261204). Of 32,570 SSB centres, 25,096 mapped to an eligible unique gene and 24,678 could be paired. Both encoders used their original pooling pipeline; re-encoding 16 source controls checked compatibility with archived embeddings. The original other-RBP-reference source heads and full training libraries were transferred without target selection. We averaged the five source folds and three training seeds within each source cell line; these fits share one external target. A second analysis dropped both members of a pair if either exact sequence occurred in source training or validation.

**GM12878 iCLIP.** We used the two stranded peak files in GSE72500. We projected hg19 intervals and their integer midpoints with CrossMap and the UCSC hg19-to-hg38 chain. For each usable external midpoint we drew one unused local control from offsets of ±500, ±750 or ±1,000 nt (seed 20261204). Its 101-nt window had to clear every deposited same-strand GM12878 peak by at least 300 nt. We used the frozen transcript-background heads and the source-validation choice of k, with the same source training library for both methods. Independent checks reconstructed both strands and annotations and recalculated all 480 reported score metrics. For the test-gene bootstrap we carried both members of each pair into each draw, recalculated each model’s metrics, and then averaged paired differences over the source fits.

**Independent mitochondrial target.** We took the previously reported MT-TE coordinates (NC_012920.1, 14674–14742, complement) and the six strand-resolved GSE156556 coverage libraries. We normalized each library by its summed mitochondrial coverage on both strands before subtracting the mean of the three HA libraries from the mean of the three FASTKD4 libraries. We used the original strand-specific 50-nt grid, discarded ambiguous sequence and excluded same-strand positional overlaps or exact sequences from either source model family’s training and validation inputs. Across folds, 295 of 300 mitochondrial tiles survived. Ranks used only the corresponding held-out fold and strand. We did not assign binary negatives or treat tiles as replicate loci. Source validation logits and twelve archived sequence embeddings per encoder served as replay checks.

**Cross-protein analysis.** The original frequency rule selected the six eligible tail proteins with the fewest observed sites and the six eligible head proteins with the most sites, all assayed in K562. Each legacy standardized L2-regularized logistic probe used positives versus transcript-background negatives for its source, capped at 20,000 training rows (seed 20261129). Each probe scored the full target set. Analysis excluded the diagonal, which contains training examples. We counted overlapping 3-mers in strand-oriented positive windows, normalized each protein's count vector to unit sum and compared profiles by cosine similarity. Spearman coefficients used midranks. Under the abundance-stratified null, all $6!\times6!$ common row-and-column permutations were enumerated. Two-sided probabilities used absolute distance from the conditional permutation mean, which can be nonzero. The exploratory adjusted comparison correlated residuals after separate least-squares fits of source and target categorical effects to each matrix's off-diagonal ranks. Leave-one-protein-out estimates refitted both models after each omission. The two raw probabilities describe unadjusted, encoder-specific tests of the original association.

**Composition projection.** Within each K562 experiment, we pooled positives and the two references and randomly assigned unique stranded genomic windows to 80% training and 20% test (seed 20261129). All rows at a given window shared its assignment. On training positives, an uncentered least-squares pseudoinverse mapped the 66 composition coordinates onto the frozen embedding. Subtracting that prediction defined each residual. For each reference we fitted a standardized binary logistic probe with a fixed L2 penalty ($C=1$, including the intercept) to at most 20,000 training rows, using the same row indices for both representations. All 96 fits used CUDA float64 optimization and reached a maximum absolute objective gradient below $10^{-5}$. Both encoders used exactly the same held-out window IDs and labels. Recomputing all 192 AUROC and AP values from the saved scores reproduced the reported results. This experiment replaced a withdrawn pipeline that reused negative rows and fitted the projection using held-out positives.

**Exact-sequence sensitivity.** For each edge let $q$ be the product of the retained fractions of positive and negative target rows. The full AUROC $A$ is a mixture of the clean AUROC, with weight $q$, and the other pair comparisons. Hence the clean AUROC lies between $\max(0,(A+q-1)/q)$ and $\min(1,A/q)$. Disjoint intervals order pairs even without their individual scores. For each edge we computed its lowest and highest possible rank, then bounded its contribution to the rank covariance using the sign of its centered spectrum rank. Dividing the positive lower bound by the maximum rank norm (attained without ties) yields a conservative lower bound on the new correlation. All target spectra remain fixed. This calculation yields no post-deletion permutation probability.

## Discussion

When the protein and cell line were familiar, fitting a shallow classifier improved site ranking over retrieval for each of the nine low-coverage RBPs, even with identical training libraries. Across the two eCLIP cell lines all four panel means remained positive, but SUPV3L1 lost that advantage in one comparison. Restricting donor provenance on both sides preserved the mean advantage and the RiNALMo reversal for SUPV3L1. The protein-level estimates delimit how well a panel mean describes an individual target. The convolutional comparator shows how the head’s advantage changes when the alternative learns from the same sequence labels. Against Pysster-400, LARP7 and SSB contributed most of the five-fold mean advantage. The 73-output network led the eCLIP panel in the first fold and seed. The comparison combines architecture, additional protein labels, a larger background and region annotations.

The composition projection and the reference change address different questions. The projection changes the representation at fixed labels and sites. Replacing transcript background with other-RBP sites changes the candidate population, including its sequence composition and transcript occupancy. Both references retained predictive information after projection, and both lost performance. Consequently the smaller U and GC differences under the other-RBP reference cannot by themselves explain which model or representation will rank its sites best.

Similar positive-site spectra identified pairs that tended to transfer well even after accounting for the average difficulty of a protein. These profiles aggregate all known positives for each target. Their present role is retrospective, and they would be unavailable for a target with no profiled sites. Co-binding, binding motif preferences, region-specific composition and assay biases could each generate this pattern. A separately specified 12-protein test relating the within-protein reference drop to whole-protein OOD degradation gave $\rho=0.378$ ($p=0.226$). It did not corroborate the proposed link to OOD failure.

The externally assayed PAR-CLIP and RNAcompete results constrain the interpretation of the eCLIP gain. A new experimental protocol can change the distribution of both positives and negatives, while withholding a protein also removes its training labels. The third-cell-line SSB result extends the AP ordering to same-gene negatives observed under one independent protocol. Its small gains, one AUROC reversal and limited target coverage matter. Fourteen of the sixteen overlapping proteins had high site coverage, and SSB was the only low-coverage match. GM12878 iCLIP supplied TROVE2 with local transcript controls. In both external proteins the head gained AP in every source/encoder comparison, and the K562-trained RNA-FM head lost AUROC. The external assays have different candidate populations, and these two protein-level AP comparisons cannot establish the distribution of gains on other targets. A third independent protein assay asked a different question: which of eleven mitochondrial tiles ranks highest at a published FASTKD4 target? RiNALMo placed that target near the top for both sources; the K562-trained Multi-resBind ranking varied markedly across seeds.

**Model capacity.** The RNA-FM adaptation comparison has a validation-selected LoRA rank of 16. All 292 fold-0 tests for the first seed passed verification. The second seed is in training. The remaining seed and fold results and the matched full-tuning control are outstanding. Ranking frozen and fine-tuned encoders requires that comparison.

## Data and code

Public source assays are identified in the references. Benchmark and analysis code are available in the [project repository](https://github.com/Cunyu-Liu/proxy-function-gap/tree/main/code_rareseq). The frozen split identifier is `e0-v2-id90-strict3train-main`. The evidence index lists the source tables and analysis scripts. The complete head and CNN comparison includes both negative references, both source directions and all training seeds. The sequence context comparison covers five folds. The multi-task mechanism comparisons use one exploratory fold and seed. The release of derived predictions and the final author, funding, competing-interest and contribution statements remain to be confirmed before submission.

### Evidence index for the working package

Tables cover [within-cell retrieval](../E1_强基线/results/e1_tail_same_library_20261204/summary.tsv), [cross-cell transfer](../E1_强基线/results/e1_tail_cross_cell_20261204/summary.tsv), [donor origin](../E1_强基线/results/e1_tail_cross_cell_donors_20261204/summary.tsv), [restricted-donor retrieval](../E1_强基线/results/e1_tail_cross_cell_strict_20261204/summary.tsv), [Pysster-101](../E1_强基线/results/e1_tail_pysster101_20261204/five_fold_three_seed/summary.tsv), [restricted-donor Pysster-101](../E1_强基线/results/e1_tail_pysster_strict_20261204/summary.tsv), [both baselines by training source](../E1_强基线/results/e1_tail_pysster_strict_20261204/full_source_encoder_baselines.tsv) and the [four-fold validation-ranked blend](../E1_强基线/results/e1_tail_pysster101_20261204/blend_prospective/summary.tsv). Transfer tables cover [composition probes](../figures/data_20261128/p0_residual_v2/paired_panel.tsv), [held-out proteins](../figures/data_20261128/p0_4_e5holdout/p0_4_linkage.json), [HEK293T SSB](../E5_OOD/results/ecclip_ssb_matched_20261204/source_summary.tsv) and [GM12878 TROVE2](../E5_OOD/results/ro60_iclip_2015/source_summary.tsv). First-fold results cover [longer windows](../E1_强基线/results/e1_tail_context_heads_20261204/first-fold_summary.tsv), [shared supervision](../E1_强基线/results/e1_multiresbind_cross_cell_20261204/pilot_summary.tsv), [external sites](../E5_OOD/results/external_multiresbind_20261204/pilot_summary.tsv), [source-calibrated rank averages](../E1_强基线/results/e1_multiresbind_cross_cell_20261204/blend/pilot_internal_summary.tsv) and [matched internal and external contrasts](../E5_OOD/results/external_multiresbind_20261204/pilot_internal_external_same_source.tsv).

Results for the [matched long-window heads](../E1_强基线/results/e1_tail_context_heads_20261204/full_summary.tsv), [five-fold CNN context comparison](../E1_强基线/results/e1_tail_pysster_context_20261204/full_summary.tsv), [auxiliary-gradient internal intervention](../E1_强基线/results/e1_multiresbind_cross_cell_20261204/auxiliary_gradient/pilot_internal_summary.tsv), [paired external intervention](../E1_强基线/results/e1_multiresbind_cross_cell_20261204/auxiliary_gradient/pilot_external_summary.tsv), [HeLa locus ranks](../E5_OOD/results/fastkd4_hela_20261204/locus_locus.tsv), [source mitochondrial supervision](../E5_OOD/results/fastkd4_hela_20261204/source_mitochondrial_exposure.tsv) and [fold-0 mitochondrial coverage associations](../E5_OOD/results/fastkd4_hela_20261204/locus_coverage.tsv) are included in the working package.

## References

\small

::: {#refs}
:::
