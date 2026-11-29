# Frozen sequence models read composition, not function: a proxy–function gap in long-tailed RNA-binding protein prediction

**Preprint draft v3 — method-paper structure (2026-11-29). Status: Introduction/Related Work drafted; Results slots marked 【PENDING】 await cluster acceptance gates. No unaccepted performance claim appears in this draft.**

## Abstract 【SKELETON — method verdict slots pending】

Frozen RNA language models are widely assumed to provide transferable representations for RNA-binding protein (RBP) specificity, with the largest gains expected on data-poor (tail) RBPs. We show that this assumption hides a mechanism: under strict, leakage-controlled evaluation, the binding discrimination of frozen representations is carried largely by a **composition proxy that does not transfer across RBPs or negative-reference protocols**. Linear probes recover nucleotide-composition statistics with R²≈0.995 from two independent encoders; removing the composition proxy (composition-matched negatives) collapses binding discrimination for 12/12 RBPs; and cross-RBP transfer is governed by k-mer spectrum similarity (Spearman ρ=0.440) rather than functional relatedness. We formalize this as a **proxy–function gap** and test whether principled long-tail interventions close it. 【PENDING: M-A selection verdict】【PENDING: LDAM verdict】【PENDING: capacity (LoRA/full) verdict】. Regardless of which interventions succeed, the mechanism predicts *where* frozen representations help (proxy-available closed sets) and *where* they fail (proxy-matched negatives, whole-RBP holdouts), and strict measurement contracts are required to see it at all. 【PENDING: final contribution sentence depending on verdicts】

**Keywords:** RNA-binding proteins; foundation models; long-tailed learning; proxy–function gap; out-of-distribution evaluation

## Introduction

A practitioner can reproduce the following paradox in an afternoon. Take a frozen RNA foundation model, train a small head per RNA-binding protein (RBP), and evaluate against carefully constructed negatives: the neural head beats a homology-deduplicated retrieval baseline on every frequency stratum, with the largest margins on the rarest RBPs. Now change only the negative reference — from composition-mismatched random windows to composition-matched binding sites of *other* RBPs — and the same representation loses much of its advantage. Hold out whole RBPs and the ordering reverses again; the score that best ranks out-of-distribution sequences is not the score that minimizes selective-prediction risk. None of these observations requires a new architecture to explain. They require asking what the representation actually encodes.

Two classes of explanation are usually offered for such instability. The first is **measurement**: homology leakage, negative construction, and protocol effects can manufacture or destroy apparent advantages [@horlacher2023systematic; @vannostrand2020large]. We confirmed this class concretely: an independent loader audit found unassigned-fold positives entering every historical training fold, and repairing the contract (strict three-fold training, cluster-deduplicated splits, validation-only selection) preserved a bounded neural-over-retrieval advantage across 12 prespecified slices. The second explanation is **mechanistic**, and it is the subject of this paper: the representation may solve the benchmark by reading a signal that is real, learnable, and abundant — but is not the function of interest.

We test this directly with a prespecified probe suite on two independent encoders (RNA-FM [@chen2022rnafm] and RiNALMo [@penic2025rinalmo]). Three registered predictions — composition dominance, proxy-removal collapse, and similarity-governed transfer — were confirmed on both encoders; a fourth (linking consensus strength to whole-RBP OOD degradation) is retained as an optional follow-up. (i) Nucleotide-composition statistics are almost linearly decodable from frozen embeddings (U-fraction probe R² = 0.9945 and 0.9979). (ii) RBP identity is decodable above chance but weakly (accuracy 0.431/0.448 versus permutation controls 0.144/0.139), so functional identity is present yet dwarfed by composition. (iii) Replacing composition-mismatched negatives with composition-matched negatives reduces binding-probe AUROC for **every** RBP (mean 0.867→0.781 and 0.893→0.801): most of what the probe "knows" about binding is composition. (iv) Cross-RBP transfer of binding heads is predicted by k-mer spectrum similarity between source and target (Spearman ρ = 0.440, p = 1.3×10⁻⁷), not by functional relatedness: what transfers is the proxy.

We call this the **proxy–function gap**: the fraction of a frozen representation's task performance that is carried by a non-transferable surrogate signal. The gap is not a defect of one encoder or one benchmark; it is a property of learning binding discrimination from limited, frequency-skewed data when a cheaper signal suffices. It also makes a directional prediction that ordinary accuracy reporting cannot test: interventions should help exactly where the proxy is available (closed-set, composition-mismatched negatives) and fail where it is removed (composition-matched negatives, whole-RBP holdouts).

The gap reframes long-tailed learning for biological sequences. The computer-vision long-tail literature offers three principled families: decoupling representation learning from classifier balancing [@kang2020decoupling], frequency-aware decision boundaries via logit adjustment [@menon2021logit] or label-distribution-aware margins [@cao2019ldam; @cui2019classbalanced], and test-time aggregation of diverse experts when the target distribution is unknown [@zhang2022sade]. Transferring these ideas to per-RBP binary heads requires care: a post-hoc logit bias cannot change a ranking metric, and a per-task scalar reweighting is close to a learning-rate rescaling. We therefore test interventions that genuinely move decision boundaries or share statistical strength — a shared proxy head with a low-rank functional residual, and frequency-aware within-class margins — under the same strict contracts, with prespecified falsification gates. 【PENDING: one-sentence verdict summary per candidate, written only after acceptance gates pass.】

Our contributions are:

- **A mechanism, not a metaphor.** A prespecified, cross-encoder probe suite that identifies a proxy–function gap in frozen RNA representations, with permutation and transfer controls that exclude trivial explanations (Section 【PENDING】).
- **A directional test of the mechanism.** Method candidates derived from the gap are evaluated where the mechanism predicts they should help and fail; negative results are reported as boundary evidence, not packaged as wins (Section 【PENDING】).
- **Strict measurement contracts as the substrate.** Leakage-controlled splits, two explicit negative tracks, validation-only selection, convergence-to-early-stop training, and multi-metric OOD reporting; the accepted benchmark matrix (eCLIP, RNAcompete, PAR-CLIP, GRIMM, CAFA3) is retained as secondary evaluation beds (Section 【PENDING】).

## Related Work

### RBP binding benchmarks and sequence representations

ENCODE eCLIP provides condition-resolved binding measurements across hundreds of RBP experiments [@vannostrand2020large]; systematic benchmarking showed that negative construction materially changes protein–RNA interaction prediction [@horlacher2023systematic]. PAR-CLIP supplies an independent experimental protocol rather than a replicate of eCLIP [@mukherjee2019deciphering], and RNAcompete provides in-vitro continuous binding intensities for short RNAs [@ray2013compendium]. RNA-FM [@chen2022rnafm] and RiNALMo [@penic2025rinalmo] learn general RNA representations from unannotated sequence; ESM Cambrian provides protein-side representations [@hayes2025simulating]. Parameter-efficient adaptation such as LoRA [@hu2022lora] offers an alternative to frozen probes. These works establish representation quality on aggregate benchmarks; they do not identify *which signal* carries a benchmark advantage on rare targets, which is the question we address.

### Long-tailed recognition: from reweighting to boundaries and experts

Classical remedies reweight or resample the loss by class frequency; class-balanced losses use the effective number of samples [@cui2019classbalanced]. Kang et al. showed that decoupling representation learning from classifier balancing is surprisingly strong [@kang2020decoupling], motivating our frozen-representation-plus-head design. Logit adjustment adds frequency-dependent offsets with Fisher-consistency guarantees for balanced error [@menon2021logit]; LDAM instead enforces larger margins for rare classes during training [@cao2019ldam]. A subtlety central to our setting: for *independent per-task binary heads* evaluated by ranking metrics (AUROC/AUPRC), post-hoc logit offsets are exact no-ops, and scalar per-task reweighting approximates learning-rate rescaling; only interventions that move the decision boundary (within-class margins) or share parameters across tasks (multi-task residuals) can change the outcome. When the target label distribution is unknown at test time, SADE aggregates diverse experts with self-supervised signals [@zhang2022sade] — the route we prespecify if single-head interventions fail.

### OOD detection and selective prediction

Maximum softmax probability [@hendrycks2017baseline], energy scores [@liu2020energy], and deep nearest-neighbor distance [@sun2022deepknn] rank distribution shift; selective prediction asks how risk changes as low-confidence examples are rejected [@geifman2017selective]. These objectives are not interchangeable: AUROC-OOD measures ranking, FPR95 a particular operating point, AURC the accumulated risk under coverage. Our whole-RBP holdouts show that the winner differs across these metrics in 23/24 groups, so we report all three rather than a single favorable summary.

### Protein function and time-staged evaluation

GRIMM introduces genetically stratified, paired closed-/open-set enzyme-function tests [@babjac2026grimm]; CAFA3 provides time-staged community evaluation of protein-function annotation [@zhou2019cafa]. We use both as cross-modal and temporal boundary tests for the RNA-side observations, with pseudo-OOD and descriptive evidence explicitly labeled.

## Methods 【to be ported from v2 with method-candidate additions】

【PENDING: port strict3train contracts, probe suite protocol (P0 preregistration), M-A/M-LDAM/M-B designs and gates, convergence contract, CUDA-only policy.】

## Results 【slots — fill only after acceptance gates】

【PENDING: R1 mechanism (P0, accepted — port from P0 report); R2 method-candidate verdicts; R3 capacity comparison; R4 secondary benchmark matrix (accepted, port from v2); R5 OOD metric conflicts (accepted).】

## Discussion 【to be written after verdicts】

【PENDING: mechanism interpretation, honest boundary of method fixes, limitations (probe correlational not interventional; computational not biological replicates; pretraining contamination not excludable), and what would falsify the gap account.】