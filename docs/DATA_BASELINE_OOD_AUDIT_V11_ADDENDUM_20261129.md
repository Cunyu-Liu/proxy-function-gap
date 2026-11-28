# Data / baseline / OOD audit addendum — V11 (2026-11-29)

Appends to `DATA_BASELINE_OOD_AUDIT_V10_20261128.md`. All entries are retrospective; no new wet-lab data.

## New OOD evidence (V11)

| Axis | Evidence | Isolation rule | Result |
| --- | --- | --- | --- |
| Cross-study (external) | Sample 2019-trained frozen 4-mer MLP → Cao 2021 endogenous TE | Exact + Hamming-1 exclusion against 16,794,927 training sequences (Sample train/dev/cal + Castillo full library); zero conflicts in all three pools | PC3 −0.252 [−0.749, +0.063] TE (p = 0.090); HEK −0.118 (p = 0.262); muscle −0.084 (p = 0.799); all fail the pre-registered 10% relative-reduction magnitude |
| Cross-cell-line | PC3 (prostate carcinoma) vs HEK293T (proxy training cell line) vs muscle | Same frozen proxy, same protocol, per-pool gene-cluster bootstrap | Cell-line overlap did not rescue value (0.38% vs 0.03% relative reduction); tail recall ordered the pools 0.166/0.131/0.067 |
| Cross-endpoint (external) | MRL-trained proxy → endogenous TE (Ribo-seq/RNA-seq ratio) | Endpoint semantics frozen; no cross-endpoint raw-effect pooling | Transfer failure; diagnostic (low tail-reliability cluster) anticipated it |
| New-task extension | Ogden 2019 AAV2 VP1 561–588 in vivo mouse liver tropism | New proxy (frozen AAV9 production CNN structurally incompatible: 7-aa inputs vs 28-aa region); Hamming≤1 component isolation split 3,713/796/796; no dev/test variant within Hamming 1 of train; one frozen test evaluation | cap16 −3.685 [−4.504, −3.095] log2 (p = 0.001); 39.5% relative regret reduction; tail recall 0.70 (evidence-map maximum) |
| Baseline completeness (new task) | Ogden proxy arms: CNN ensemble (3 seeds) vs dev-selected position-additive ridge vs RandomN vs oracle | Identical proposals within each seed; component bootstrap (2,000 replicates) | CNN −3.685 (39.5%); ridge −3.151 (33.8%), tail recall 0.50; intervals overlap heavily — simple baseline captures most decision value |

## Data qualification summary (V11)

- Cao 5UTR_Optimizer master (SHA-256 0cc85d7a…, 17,468,388 bytes): three TE tables (HEK 79,087; muscle 7,464; PC3 79,795 rows) + 96,015-header Gencode v17 FASTA (63,140 unique ids). Join key = versioned Ensembl transcript id (row index). Repo filters min_rna_rpkm 5 / min_riboseq_rpkm 0.1; FASTA rules (longest per id, ≥30 bp, ATG). Endpoint TE = rpkm_riboseq/rpkm_rnaseq (verified identity ≤5.9e-11). Eligible: PC3 14,269 / HEK 16,406 / muscle 1,339.
- Ogden GSE139657 LiverTropism (SHA-256 290d16ad…, 770,470 bytes): 11,897 rows; 1 non-finite endpoint excluded; 5,591 insertion/length-invalid rows excluded (lowercase residues mark insertions vs the 28-aa backbone); 1,072 duplicate rows aggregated into 599 variant groups (596 groups differed; median replicate SD 0.64 log2); 5,305 canonical variants; endpoint log2_mean_sel_m1m2 (in vivo mouse liver tropism; not production, not clinical).

## Notes carried forward from V10

- Design-Bench UTR task = Sample training data (leakage) — unchanged.
- COM exists only as an honestly labeled independent adaptation — unchanged.
- T-cell pure one-hot ridge and deployed CNN+MLP ensemble baselines remain not separately run (4-mer MLP cross-architecture baseline and the protein additive ridge cover the simple-baseline family); the Ogden additive ridge arm is the new-task addition.
