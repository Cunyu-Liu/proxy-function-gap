# NeurIPS Paper Checklist — Reliability-Gated Selection (RGS)

**Paper:** `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md` (V2.8 revision batch, version label 2.2; md SHA-256 `3e98b484c1679cd72bbdc318033431f432b4f6b83395e5ce332d5ba81482509c`; PDF SHA-256 `eb459b105a9e1f059194c66691850a2f0c840533c8ee4f68f4ab607e275148e5`, 10 pages, main text ≤ 9; 2026-12-03 V2.8 batch: prior-art novelty audit implementation — §1.1 uncited sentence rewritten with honest attribution, six related-work blocks + Related-Work Deltas Appendix (Appendix A, Section R), 64 references [30]–[93] added with under-review/concurrent annotations, RGS/CTC-Gate naming disambiguation, functional-regret terminology distinction, one agent systems-outlook sentence; zero scientific-number changes; headline dual-number counts unchanged; V2.7 figure unification and V2.6/V2.5 content retained).
**Supplementary:** `deliverables/paper/CTC_THEOREM_APPENDIX_20261130.md` (SHA-256 `299af134576f6711abaa6eaf4a5b88e2fe3578e3d44cab25d0cf20b5b4a7a6bf`; §§1–13 + §11b RCPS + §12b exchangeability).
**Date:** 2026-12-02. **Status:** `DRAFT_NOT_SUBMITTED`; author/affiliation/license/venue metadata are placeholders (see `SUBMISSION_METADATA.md`).

Answers follow the official NeurIPS checklist guidelines (16 questions). Every justification cites actual artifacts: frozen JSON summaries, frozen protocol SHA-256 prefixes, repository script names (`repo:` prefix = path inside the analysis repository `github.com/Cunyu-Liu/proxy-function-gap`, branch `paper23-gates-v1`), and independent verification rounds. Local paths below are workspace-relative and were existence-checked in three rounds (`deliverables/reports/docs/NEURIPS_CHECKLIST_VERIFICATION_20261201_ROUND{1,2,3}.json`). No answer relies on an artifact that does not exist.

---

## 1. Claims

**Question:** Do the main claims made in the abstract and introduction accurately reflect the paper's contributions and scope?

**Answer:** Yes

**Justification:** The abstract and introduction claim exactly what the frozen results support, with scope qualifiers carried in the same sentences: RGS v3.1 significant benefit on **13/17** surfaces and significant-and-correct selection on **10/17** (the 16-surface v3.1 program met its pre-registered target ≥7 with 9/16); the pre-registered abstention extension RGS v3.2 deploys 12 of 16 candidate surfaces and **every deployed surface delivers significant benefit (12/12) — all versus equal-budget RandomN, a weak baseline, and only 7/12 material (≥10%)**, with two correct abstentions on intrinsic nulls and two disclosed conservative costs (forgoing 8.65%, p = 0.0004, HEK; 4.20%, p = 0.0032, GCK full pool). Against strong baselines (§3.1c) the gate matches the test-knowledge oracle on 10/12 deployed surfaces, beats always-fallback significantly on 5/12 and always-proxy on 1/12 (eTIS, harmful proxy), is significantly worse than always-proxy on GB1 (+1.053 regret units, p = 0.0008; a 30.77-percentage-point wrong-arm cost), and beats both blind policies at once on 0/12 — structural for a two-arm selector; the gate's value is oracle matching, harmful-arm refusal and degeneracy protection, not blind-policy dominance. V2.6 adds an analysis-prospective first evaluation on a never-touched library (§3.5e, the 18th surface: gated ridge 16.88%, p = 0.0004, significant and material; CNN −5.18%, p = 0.119 ns, correctly refused; protocol frozen before label access; analysis-prospective, not publication-prospective, non-blind; no headline count changes, external frozen-proxy benefit count remains three) and a falsified GB1 repeated-calibration repair (§3.2f: trust votes 0/20; dev→test position-composition shift, not subsampling noise; not decision-preserving). All external benefit surfaces (GBA1 **29.78%**, RAD51D **24.67%**, GCK missense **9.79%**) are explicitly labeled non-blind; eTIS is labeled quasi-prospective first evaluation, not a blind test; the certificate claim is the selected arm's marginal top-t elite coverage at **0.9** (fractional ranks v2.1), not a BoN-16 regret guarantee. Falsified pre-registered predictions (CTC P5 immunity, RCPS P2, GCK scale monotonicity, learned-gate P1/P3, insertion P1) are disclosed in the abstract/introduction/results rather than tuned away. The two v3.2 sensitivity failures (S1: counting the legacy Cao row would give 13/14; S3: RBM20 v2 composition shift) are stated in the introduction and Section 3.1b.

**Evidence pointers:**
- Paper abstract, §1, §3.1, §3.1b, §5: `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md` (3080-item three-round verification, 0 failures: `deliverables/reports/docs/PAPER_V2_2_VERIFICATION_20261201_ROUND{1,2,3}.json` 1578 + `PAPER_V2_2_MBO_SUPPLEMENT_VERIFICATION_20261201_ROUND{1,2,3}.json` 131 + `PAPER_V2_3_SUPPLEMENT_VERIFICATION_20261201_ROUND{1,2,3}.json` 469 + `PAPER_V2_4_SUPPLEMENT_VERIFICATION_20261201_ROUND{1,2,3}.json` 902).
- v3.2 frozen summary (16 candidates / 12 deployed / 4 abstained, `goal_met=true`, protocol `258ce315…`): `.pool_staging/rgs_v3_2_abstain_staging/results/summary.json`; independent rechecks 376 + 271, 0 failures: `.pool_staging/rgs_v3_2_abstain_staging/results/round2_results.json`, `.pool_staging/rgs_v3_2_abstain_staging/results/round3_results.json`; script `repo:checks/v11_methods/run_rgs_v3_2_abstain.py`.
- v3.1 16-surface frozen summary (protocol `9cfe243c…`): `.pool_staging/rgs_v31_staging/results/summary.json`; eTIS row: `.pool_staging/etis_staging/round3/summary.json` (protocol `212fb242…`).

## 2. Limitations

**Question:** Does the paper discuss the limitations of the work performed by the authors?

**Answer:** Yes

**Justification:** Section 5 is a dedicated, unified limitations section. It states: 16 of 17 surfaces are retrospective (every test half previously evaluated under an earlier frozen protocol; ESM2 surfaces are new model families on seen splits); eTIS is quasi-prospective but not blind and lies in the same translation-initiation endpoint family, with ceiling censoring (62.3%), 1,806 short-upstream exclusions, and a point-estimate-only harm claim (−24.06%, p = 0.064); the v3.2 abstention gate is a retrospective gate-design ablation with zero new test evaluation, blocks intrinsic nulls but not weak-signal transfer failure (S1) or dev→test composition shift (S3: RBM20 v2 dev R² = 0.149, test −2.77%, p = 0.972); abstention is surface-level, not arm-level; the hypergeometric null's element-level exchangeability is a modeling approximation under cluster dependence; the two conservative costs are real forfeited benefit; the eTIS refusal converts into a 73.75% fallback benefit; the calibration-leakage negative control (3/7) and its train-only repair (5/7) are retained. Theory limitations: fractional ranks remove C0 but C1/C2 remain approximate (cluster certificates vacuous on 11/17 surfaces, weighted conformal unsupported on 8/17); the certificate is marginal, top-t prefix, not conditional and not a BoN-16 regret bound; the CTC fallback's regularization is selected on dev, violating the theorem's assumption (i) — an explicit, unfixed assumption deviation, so the 0.9 claim is conditional on this approximation until a train-only rerun under a new frozen protocol (future work). V2.5 adds: a descriptive Bonferroni sensitivity (0.05/17 = 0.00294) reduces the 13 significant surfaces to 7/17; significant is not material and material is not automatically worth deploying (5 of the 12 significant deployed surfaces are below 10%); the 17-surface oracle upper bound is contaminated by the RBM20 id-artifact arm (the §3.1c comparison contains no artifact arm and its oracle uses test knowledge — an upper bound, not deployable); 13/19 certificate rows have un-rescaled selected-arm prefixes covering >80% of the test pool (near-vacuous); the eTIS gated-arm CI (73.75 > 72.21) and GB1's contrast CI (Δ = −0.117 outside [−0.955, −0.191]) exclude their point estimates (small-sample percentile cluster-bootstrap skew, presented uncorrected; BCa or cluster-permutation re-checks require a new frozen protocol). V2.6 adds: the 18th surface is analysis-prospective, not publication-prospective (data public 2026-05-13, label file downloaded 2026-12-01 before freeze but never viewed; freeze preceded label access, not download — disclosed), same translation-initiation family, non-blind, excluded from the 17-surface main table and all headline counts, cluster-near-row-level dependence, CHO cross-cell-line check non-independent; the publication-prospective gap is not closed. The GB1 repeated-split calibration ablation (K = 20) falsifies the repair hypothesis (0/20 trust votes; 4/5 dev positions intrinsically favor the fallback; breaks T-cell r2 7/20 and Cao upgrade 0/20, false trust on HEK 20/20); repeated calibration is a different estimator, not free robustification — the repair requires new labeled dev positions or a prospective protocol. Further: dev representativeness (GB1 5 dev positions; Cao upgrade), HEK seed-noise precision, strict endpoint semantics (TE ≠ protein production; TIE ≠ MRL; tropism ≠ clinical efficacy), and the empirically verified incomparability of generative pool-external MBO (0/33, 0/40 measured coverage). The structural gap — no prospective blind test — is stated plainly.

**Evidence pointers:**
- Paper §5 and per-section qualifications (§3.1 five qualifications, §3.1b, §3.3, §3.5): `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`.
- Exchangeability audit (C0–C3, 11/17 cap, 8/17 support failure): `.pool_staging/exchangeability_staging/results/summary.json`, `.pool_staging/exchangeability_staging/results/audit.json`; 514 + 168 rechecks, 0 failures: `.pool_staging/exchangeability_staging/results/round2_results.json`, `.pool_staging/exchangeability_staging/results/round3_results.json`; appendix §12b: `deliverables/paper/CTC_THEOREM_APPENDIX_20261130.md` (554-item ×3 verification: `deliverables/reports/docs/CTC_APPENDIX_12B_VERIFICATION_20261201.json`).
- v3.2 disclosures/sensitivities: `.pool_staging/rgs_v3_2_abstain_staging/results/summary.json` (`disclosures`, `sensitivities` fields).
- MBO incomparability: `.pool_staging/mbo_incomparability_staging/results/summary.json` (protocol `29b3f5ef…`; 99 + 104 rechecks).

## 3. Theory assumptions and proofs

**Question:** For each theoretical result, does the paper provide the full set of assumptions and a complete (and correct) proof?

**Answer:** Yes

**Justification:** Theorem 1 (paper §2.5) states all assumptions explicitly: frozen selector, exchangeability (E) of dev elite fractional score-ranks with a deployment elite fractional score-rank, finite certificate q ≤ m, bounded labels; the three quantifier disciplines (non-empty intersection / marginal not conditional / top-t prefix not BoN-B regret) accompany every use. Complete self-contained proofs are in the supplementary CTC Theorem Appendix: Lemma 4.1 proved by two independent routes (rank uniformity under exchangeability with ties; probability integral transform + Beta expectation), Theorems 5.1–5.2 (coverage → elite access), 6.1–6.2 (indicator vs prefix-best loss semantics, including the unavoidable elite-spread term), 7.1 (Bonferroni gate certificate for any dev-measurable selection), with exact counterexamples Proposition 5.3 (oracle coverage can be 0) and Proposition 7.2 (per-arm α gives selected-arm coverage 0.8992 < 0.9; 500,000-trial MC 0.89836). Assumption delimitation is explicit: §8.4 and §12b give exact conditions C0–C3 for cluster splits, proof sketches (Propositions 12b.1–12b.4), a frozen 17-surface audit and sizes-only null-model MC; §11b carries the RCPS-style risk-control theory paragraph (Bentkus UCB, per-arm δ/2, sample-complexity thresholds k ≥ 45 vs m ≥ 19). All proofs were verified in three independent passes (72-cell i.i.d. MC, 16-cell two-pool MC, exact small-n enumeration), protocol frozen before computation.

**Evidence pointers:**
- Appendix (all proofs, counterexamples, quantifier checklist): `deliverables/paper/CTC_THEOREM_APPENDIX_20261130.md`.
- Three-pass verification record (SHA-256 `ef92d3c4…`): `.pool_staging/ctc_theorem_appendix/verification_results.json`; counterexample supplement: `.pool_staging/ctc_theorem_appendix/supplement_gate_counterexample.json`; check protocol `a721b3f3…`: `.pool_staging/ctc_theorem_appendix/ctc_theorem_check_protocol.json`; script `.pool_staging/ctc_theorem_appendix/verify_ctc_theorem.py`.
- §11b number verification (111 items ×3, 0 failures): `deliverables/reports/docs/CTC_APPENDIX_11B_VERIFICATION_20261201.json`; §12b (554 items ×3, 0 failures): `deliverables/reports/docs/CTC_APPENDIX_12B_VERIFICATION_20261201.json`.
- v2.1 frozen rerun (19/19 decisions unchanged, protocol `80e9900a…`): `.pool_staging/ctc_gate_v2_1_staging/results/summary.json`; 725 + 475 rechecks: `.pool_staging/ctc_gate_v2_1_staging/results/round2_results.json`, `.pool_staging/ctc_gate_v2_1_staging/results/round3_results.json`; script `repo:checks/v11_methods/run_ctc_gate_v2_1.py`.
- RCPS variant frozen summary (protocol `ca89a2d3…`): `.pool_staging/rcps_staging/results/summary.json`; 356 + 69 rechecks: `.pool_staging/rcps_staging/round2_results.json`, `.pool_staging/rcps_staging/round3_results.json`; script `repo:checks/v11_methods/run_rcps_gate_variant.py`.

## 4. Experimental reproducibility

**Question:** Does the paper fully disclose all the information needed to reproduce the main experimental results of the paper to the extent that it affects the main claims and/or conclusions of the paper (regardless of whether the code and data are provided or not)?

**Answer:** Yes

**Justification:** Every analysis freezes a SHA-256-hashed protocol (estimand, split, gate, success/failure rule) before computation; gate audits precede any test computation; input-hash manifests are verified unchanged before and after each run; one-shot guards refuse re-evaluation once a summary exists. Paper §6 lists the exact scripts, protocol SHA prefixes and independent verification rounds for every result family (v3.1 243 + 245; eTIS 66 + 59 with GPU re-inference maxdiff = 0; scale ablation 106 + 148; RCPS 356 + 69; insertion 43 + 43; MBO 99 + 104; CTC v2.1 725 + 475; learned gate 109 + 40; exchangeability 514 + 168; v3.2 376 + 271; HEK v4 51 + 100; RBM20 v2 46 + 48 and 35M 170 + 167). The exact compute environment is pinned (conda export + pip freeze + GPU/CUDA records), six external surfaces ship stdlib-only download/audit scripts with frozen SHA-256 and byte-size assertions, and `DATA_AVAILABILITY.md` gives accessions, licenses, artifact hashes and reconstruction steps. Deterministic execution requirements are stated (`CUBLAS_WORKSPACE_CONFIG=:4096:8`, `torch.use_deterministic_algorithms(True)`, `cudnn.deterministic=True`, real CUDA, pandas `float_precision="round_trip"`). The full test suite passes (332 passed + 106 subtests, remote `python -m pytest -q`).

**Evidence pointers:**
- Paper §2.7, §6: `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`.
- Environment pins: `deliverables/reports/docs/reproducibility/conda_env_lucaone_cu128.yml`, `deliverables/reports/docs/reproducibility/requirements_freeze.txt`, `deliverables/reports/docs/reproducibility/nvidia_smi.txt`, `deliverables/reports/docs/reproducibility/gpu_info.csv`, `deliverables/reports/docs/reproducibility/torch_cuda_info.txt`.
- Data scripts (8 files + README; dry-run 6/6 surfaces, 92 checks, 0 failures): `scripts/data_download/README.md`, `scripts/data_download/run_all.py`, `scripts/data_download/common.py`; first-run evidence `scripts/data_download/results/dry_run_20261201/`.
- Data availability statement (8 frozen protocol SHAs): `DATA_AVAILABILITY.md`.
- Reproducibility package three-round verification (174 + 77 + 61 = 312, 0 failures): `deliverables/reports/docs/reproducibility/verification/round1_results.json`, `deliverables/reports/docs/reproducibility/verification/round2_results.json`, `deliverables/reports/docs/reproducibility/verification/round3_results.json`; report `deliverables/reports/docs/REPRODUCIBILITY_APLUS_20261201.md`.
- Representative frozen protocols/summaries: `.pool_staging/rgs_v3_2_abstain_staging/results/summary.json` (protocol `258ce315…`, 45 input hashes re-verified), `.pool_staging/etis_staging/round3/summary.json` (`212fb242…`), `.pool_staging/esm_scale_staging/results/summary.json` (`36c6859b…`), `.pool_staging/ogden_insertion_v2_staging/results/summary.json` (`b5bfa751…`), `deliverables/reports/docs/HEK_N50_V4_20261201_evidence/summary.json` (`0a0c34db…`).

## 5. Open access to data and code

**Question:** Does the paper provide open access to the data and code, with sufficient instructions to faithfully reproduce the main experimental results, as described in supplemental material?

**Answer:** Yes

**Justification:** All external datasets are public (GEO/MaveDB/UniProt accessions listed per surface in `DATA_AVAILABILITY.md`); no raw data, large processed tables or model weights are redistributed — every surface is reconstructed from its public source by frozen, hash-asserted code, with executable stdlib-only download/audit scripts (`scripts/data_download/`, three modes: no-download dry-run / hash-asserted download / zero-network audit-local). The analysis code, frozen protocols, summaries and figures are in the repository `github.com/Cunyu-Liu/proxy-function-gap` (branch `paper23-gates-v1`; HEAD `8d9653a` as recorded in `HANDOVER_20261201.md`); release index v12.9 catalogs 1021 artifacts with per-file SHA-256 (three-path hash verification, 1021 × 3 = 3063 checks, 0 failures; lineage v12.3: 751 artifacts, 751 × 3 = 2253 checks). Frozen proxy checkpoints and result archives are retained and available from the authors on reasonable request (stated in `DATA_AVAILABILITY.md`). **Manual item before submission:** an anonymized repository link for double-blind review must be prepared by the authors (see `SUBMISSION_METADATA.md`); the non-anonymized URL must not appear in the submitted PDF.

**Evidence pointers:**
- `DATA_AVAILABILITY.md` (accessions, licenses, 8 protocol SHAs, artifact hashes, reconstruction script paths, weights-on-request statement).
- `scripts/data_download/README.md` and the six surface scripts (`download_gba1.py`, `download_rad51d.py`, `download_rbm20.py`, `download_etis.py`, `download_gse349290.py`, `download_gse304851.py` under `scripts/data_download/`).
- Release index v12.11: `deliverables/paper/release_index_v12_11.json`, verification `deliverables/paper/release_index_v12_11_verification.json` (`all_pass=true`, 1212 artifacts); v12.3 lineage report `deliverables/reports/docs/RELEASE_V12_3_20261201.md`.
- Repository/HEAD record: `HANDOVER_20261201.md` (Git/GitHub section).

## 6. Experimental setting/details

**Question:** Does the paper specify all the training and test details (e.g., data splits, hyperparameters, how they were chosen, type of optimizer) necessary to understand the results?

**Answer:** Yes

**Justification:** Paper §2.1 fixes the estimand and protocol: budget B = 16 throughout, BoN-B vs RandomN paired contrast, 200 algorithm seeds (HEK v4: 1000 paired common-random-number seeds, the only amendment change), 5,000 cluster bootstrap replicates at the surface's biological cluster unit, percentile 95% CIs, two-sided sign p-values; significance = CI upper bound < 0 ∧ p < 0.05, material ≥ 10%. Splits: cluster-hashed train/dev/test = 50/25/25 (eTIS pre-registered 60/20/20 suffix50-cluster split; Ogden insertion v2 exact balanced component allocation 7,243/1,552/1,552). Fallback ridge regularization is selected on a train-internal sub-split; the disclosed exception is the CTC pipeline's dev-based fallback regularization (stated in §5 as an explicit, unfixed assumption-(i) deviation; train-only rerun is future work). The 10% material threshold is a project-internal a-priori anchor (pre-registered in the Cao protocol below the weakest historical positive scenario, 17.7%), not an external or domain standard; it is a materiality screen, not a significance criterion. Gate thresholds (degeneracy 0.5, fit floor R²/ρ² ≥ 0.05, k = max(3, ⌈0.1n⌉), α = 0.1, per-arm α/2) are frozen a priori with sensitivity checks (0.25/0.75 decisions identical). Per-surface hyperparameters (e.g., ridge α values, ESM2 checkpoint names `facebook/esm2_t6_8M_UR50D` / `esm2_t12_35M_UR50D`) are in the frozen protocols and `DATA_AVAILABILITY.md`.

**Evidence pointers:**
- Paper §2.1–2.6, §3.5c, §3.5d: `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`.
- Frozen splits/hyperparameters: `.pool_staging/etis_staging/round3/summary.json`, `.pool_staging/ogden_insertion_v2_staging/results/summary.json`, `.pool_staging/esm_scale_staging/results/summary.json` (per-row `alpha_8m`/`alpha_35m`), `deliverables/reports/docs/HEK_N50_V4_20261201_evidence/summary.json` (`K`, `algorithm_seeds`, `evolution_v3_to_v4`).
- Degeneracy threshold sensitivity: `.pool_staging/rgs_v31_staging/results/summary.json` and paper §2.3.
- ESM2 checkpoint names and internal data accessions: `DATA_AVAILABILITY.md`.

## 7. Experiment statistical significance

**Question:** Does the paper report error bars suitably and correctly defined or other appropriate information about the statistical significance of the experiments?

**Answer:** Yes

**Justification:** Every headline effect carries a 95% percentile cluster-bootstrap CI (5,000 replicates at the biological cluster unit: pool/gene/position/tile/component/upstream-sequence) and a two-sided sign p-value from the paired BoN−RandomN contrast; the significance rule (CI upper < 0 ∧ p < 0.05) and the material threshold (≥10%) are stated in §2.1. Tables 1–2 report CI and p per surface. The tie-robust protocol (§2.6) adds three artifacts to every significance claim: round-1e-9 main caliber with deterministic selection keys, per-arm degeneracy reports, and sha256(id)-keyed 1e-10/1e-12 perturbation guards — genuine signals are bit-identical across calibers while id artifacts collapse (GBA1 18.45% → −1.62%; RBM20 12.94% → −2.41%). Certificate validity is checked by independent-stream Monte Carlo (B = 2,000 × 19 configurations; fractional-rank coverage 0.9495–0.9700, all within three MC errors; RCPS maximum violation 0.0075 ≤ 0.025). Known small-sample caveats are disclosed, not hidden: GB1/eTIS percentile CIs exclude their point estimates (small-cluster bootstrap skew, presented uncorrected); HEK seed-noise SE 0.308 → 0.143 under the v4 precision amendment. V2.5 adds a descriptive cross-surface FWER sensitivity (0.05/17 = 0.00294 → 7/17 significant) and the strong-baseline increment audit (§3.1c; protocol 0393ae21…, 695 + 224 independent rechecks): four surfaces significant versus RandomN are not significantly better than always-fallback, and the GB1 wrong-arm cost (+1.053, p = 0.0008) is perturbation-stable (real).

**Evidence pointers:**
- Paper §2.1, §2.6, Tables 1–2, §3.3: `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`.
- Per-surface CI/p frozen values: `.pool_staging/rgs_v31_staging/results/summary.json` (`rgs_v31_ci95`, `rgs_v31_p`), `.pool_staging/etis_staging/round3/summary.json` (`contrasts`).
- Tie-robust audit: `.pool_staging/tie_audit_staging/round3_data/`; report `deliverables/reports/docs/TIE_ROBUST_AUDIT_20261130.md`; script `repo:checks/v11_methods/audit_tie_robustness.py`.
- MC coverage: `.pool_staging/ctc_gate_v2_1_staging/results/round3_results.json` (`mc_cross`); RCPS MC: `.pool_staging/rcps_staging/results/summary.json`.
- HEK variance reduction: `deliverables/reports/docs/HEK_N50_V4_20261201_evidence/summary.json` (`evolution_v3_to_v4`); 51 + 100 rechecks in the same evidence directory.

## 8. Experiments compute resources

**Question:** For each experiment, does the paper provide sufficient information on the computer resources (type of compute workers, memory, time of execution) needed to reproduce the experiments?

**Answer:** Yes

**Justification:** The exact compute environment is pinned and released: a single shared NVIDIA GeForce RTX 5090 (32,607 MiB ≈ 32 GB, compute capability 12.0 / sm_120), driver 595.84 / CUDA 13.2, cuDNN 90701, Python 3.10.22, torch 2.7.1+cu128, transformers 4.49.0, numpy 2.2.6, scipy 1.15.3, pandas 2.3.3 (conda `--no-builds` export, 156 lines + pip freeze, 120 exact versions, plus `nvidia-smi` full text, GPU CSV, torch/CUDA probe, OS/kernel records). Training/inference required real CUDA with deterministic algorithms (CPU silent fallback aborts); CPU-only statistical rechecks are labeled as such (local macOS Python 3.9.6, numpy 2.0.2, scipy 1.13.1). The gate/ablation layer (v3.2, CTC v2.1, RCPS, learned gate, exchangeability audit) is CPU-only read-only recomputation over frozen scores. **Honest disclosure:** per-experiment wall-clock execution times are not systematically recorded in the frozen summaries (e.g., the v3.2 summary's `elapsed_seconds` is null; the HEK v4 statistical run records 29.5 s); we therefore report hardware, memory and environment pins rather than fabricated timings. Shared-GPU OOM waits were handled by retry without changing scientific configuration.

**Evidence pointers:**
- `deliverables/reports/docs/reproducibility/nvidia_smi.txt`, `deliverables/reports/docs/reproducibility/gpu_info.csv`, `deliverables/reports/docs/reproducibility/torch_cuda_info.txt`, `deliverables/reports/docs/reproducibility/os_release.txt`, `deliverables/reports/docs/reproducibility/uname.txt`, `deliverables/reports/docs/reproducibility/conda_env_lucaone_cu128.yml`, `deliverables/reports/docs/reproducibility/requirements_freeze.txt`.
- Environment section of `DATA_AVAILABILITY.md`; report `deliverables/reports/docs/REPRODUCIBILITY_APLUS_20261201.md` (312-item verification).
- CPU-only declarations: `.pool_staging/rgs_v3_2_abstain_staging/results/summary.json` (`compute` field), `.pool_staging/ctc_theorem_appendix/verification_results.json`; recorded runtime example: `deliverables/reports/docs/HEK_N50_V4_20261201_evidence/summary.json` (`elapsed_seconds`).

## 9. Code of ethics

**Question:** Does the research conducted in the paper conform, in every respect, with the NeurIPS Code of Ethics https://neurips.cc/public/EthicsGuidelines?

**Answer:** Yes

**Justification:** The research is a retrospective analysis of previously published, publicly available molecular/cellular assay datasets (GEO/MaveDB); the authors conducted no new human-subjects research, no animal experiments, and no new wet-lab experiments. Data licenses are recorded as-is and respected (GBA1 CC0; RBM20 CC BY 4.0; RAD51D article CC BY-NC-ND 4.0 — non-commercial research use; three GEO surfaces carry no explicit data license and are not claimed to be CC0; ESM2 checkpoints MIT, not redistributed). Scientific-integrity practices required by the code are implemented mechanically: pre-registered hashed protocols, bidirectional success rules, retained negative controls, disclosed falsified predictions, explicit non-blind/retrospective labeling of every surface, and no post-hoc threshold tuning. Potential dual-use considerations (AAV capsid tropism design) are discussed in `BROADER_IMPACT_STATEMENT.md`; the work releases reliability-gating code and evaluation discipline, not new generative design capabilities. Full statement: `ETHICS_STATEMENT.md` (this directory).

**Evidence pointers:**
- `deliverables/paper/neurips_submission_20261201/ETHICS_STATEMENT.md`, `deliverables/paper/neurips_submission_20261201/BROADER_IMPACT_STATEMENT.md`.
- License record: `DATA_AVAILABILITY.md` (per-surface license column); `scripts/data_download/README.md`.
- Non-blind/retrospective disclosures: paper draft-status note and §5 (`deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`); `.pool_staging/rgs_v3_2_abstain_staging/results/summary.json` (`nature` field).
- Pre-registration discipline: paper §2.7; frozen protocol SHAs in `DATA_AVAILABILITY.md` and the frozen summaries cited in item 4.

## 10. Broader impacts

**Question:** Does the paper discuss both potential positive societal impacts and negative societal impacts of the work performed?

**Answer:** Yes

**Justification:** A dedicated statement (`BROADER_IMPACT_STATEMENT.md`, this directory) discusses positive impacts (reliability-gated deployment of sequence proxies for mRNA therapeutics, gene-therapy vectors and protein engineering; refusing negatively transferring proxies before deployment; abstention as a positive, auditable decision; tie-robust evaluation discipline reducing fabricated-significance artifacts in the literature) and negative impacts / risks (false assurance from marginal certificates and dev-only gates that cannot foresee composition shift; conservative abstention forfeiting real benefit; dual-use adjacency of capsid-tropism design; compute cost). It is grounded in the paper's own disclosed boundaries (S1/S3 sensitivity failures, near-vacuous certificates, non-blind evaluation).

**Evidence pointers:**
- `deliverables/paper/neurips_submission_20261201/BROADER_IMPACT_STATEMENT.md`.
- Boundary evidence cited therein: paper §3.1b, §5 (`deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`); `.pool_staging/rgs_v3_2_abstain_staging/results/summary.json`; `.pool_staging/mbo_incomparability_staging/results/summary.json`.

## 11. Safeguards

**Question:** Does the paper describe safeguards that have been put in place for responsible release of data or models that have a high risk for misuse (e.g., pretrained language models, image generators, or scraped datasets)?

**Answer:** NA

**Justification:** No high-risk-for-misuse asset is released. The released artifacts are gating/evaluation code, frozen protocols, summary statistics, figures, and small linear ridge heads over public ESM2 embeddings; no generative sequence model, no pathogen-related design capability, and no scraped personal data are involved. ESM2 checkpoints themselves are not redistributed (public Hugging Face assets, MIT). Raw data are not redistributed; all external data remain at their public sources under their original licenses. The dual-use adjacency of AAV tropism endpoints is discussed in `BROADER_IMPACT_STATEMENT.md`; the fixed-pool selection setting does not generate novel sequences (the MBO audit shows proxy-guided hill-climbing leaves the measured support immediately, 0/33 and 0/40 measured coverage).

**Evidence pointers:**
- `DATA_AVAILABILITY.md` (no-redistribution statement; ESM2 source checkpoints).
- `deliverables/paper/neurips_submission_20261201/BROADER_IMPACT_STATEMENT.md` (dual-use paragraph).
- MBO support-leaving evidence: `.pool_staging/mbo_incomparability_staging/results/summary.json`; paper §5.

## 12. Licenses

**Question:** Are the creators or original owners of assets (e.g., code, data, models) used in the paper properly credited and are the license and terms of use explicitly mentioned and properly respected?

**Answer:** Yes

**Justification:** All external assets are credited by accession/DOI and citation in the paper (References [1]–[4], [12]–[17], [29]) and in `DATA_AVAILABILITY.md`, which records licenses as-is: GBA1 MaveDB score set **CC0**; RBM20 both score sets **CC BY 4.0**; RAD51D article **CC BY-NC-ND 4.0** (non-commercial research use; GEO supplementary under NCBI policy); GSE304851 / GSE324577 / GSE349290 **GEO public supplementary, no explicit data license stated** (recorded as such, never claimed CC0); ESM2 checkpoints **MIT** (cited [17], not redistributed). Internal training surfaces use previously published datasets with frozen input manifests. **License alignment (done 2026-12-01):** paper §6 and Reference [15] now write CC BY-NC-ND 4.0 for the RAD51D article, aligned to the authoritative license record `DATA_AVAILABILITY.md` (reproducibility A+ package); the earlier "CC-BY" wording was corrected in place (license fact only; frozen numbers untouched). Usage in this work is non-commercial research, consistent with the stricter record.

**Evidence pointers:**
- `DATA_AVAILABILITY.md` (license column; RAD51D DOI `10.1038/s41467-026-77941-y`).
- `scripts/data_download/README.md` and per-script license constants (e.g. `scripts/data_download/download_rad51d.py`).
- Paper References and §6: `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md` (Reference [15] and the §6 license line — aligned 2026-12-01 to CC BY-NC-ND 4.0).
- License audit trail: `deliverables/reports/docs/REPRODUCIBILITY_APLUS_20261201.md` (§5 honest limitations).

## 13. New assets

**Question:** Are new assets introduced in the paper well documented and is the documentation provided alongside the assets?

**Answer:** Yes

**Justification:** New assets are (i) the RGS/CTC gating and tie-robust evaluation code with frozen protocols, (ii) six stdlib-only data download/audit scripts, (iii) frozen result summaries and verification JSONs, (iv) figures v14 house style (Figure1 five panels a–e incl. deployment-flow alluvial, Figure3 panel f analysis-prospective, Figure4a 20 surfaces, Figure5 gate-increment forest with GB1 repeated-split evidence; v13.3 retained as history), and (v) the CTC theorem appendix (supplementary). Documentation ships alongside: `DATA_AVAILABILITY.md` (8 frozen protocol SHAs, per-artifact SHA-256 and byte sizes, reconstruction steps), `scripts/data_download/README.md` (three modes, audit assertions, known data pitfalls), and release index v12.11 (1212 artifacts, each with sha256 + bytes + source category; three independent hash paths, 3636 checks, 0 failures; lineage v12.3: 751 artifacts, 2253 checks). Figures are documented in `deliverables/reports/docs/FIGURES_V14_20261203.md` (837-item point-wise round + deterministic rebuild + 488-text-object render audit); v13 history: `deliverables/reports/docs/FIGURES_V13_2_20261201.md` (540-item three-round verification) and the v13.3 report deliverables/reports/docs/FIGURES_V13_3_20261202.md (722-item three-round verification).

**Evidence pointers:**
- `DATA_AVAILABILITY.md`; `scripts/data_download/README.md`.
- `deliverables/paper/release_index_v12_11.json`, `deliverables/paper/release_index_v12_11_verification.json`; v12.3 lineage: `deliverables/reports/docs/RELEASE_V12_3_20261201.md`.
- Figures: `deliverables/figures/v14/Figure{1..5}_*.{pdf,png,svg}`; manifest `deliverables/figures/v14/figure_manifest_v14.json`; report `deliverables/reports/docs/FIGURES_V14_20261203.md`.
- Supplementary appendix: `deliverables/paper/CTC_THEOREM_APPENDIX_20261130.md`.

## 14. Crowdsourcing and research with human subjects

**Question:** For crowdsourcing experiments and research with human subjects, does the paper include the full text of instructions given to participants and screenshots, if applicable, as well as details about compensation (if any)?

**Answer:** NA

**Justification:** The study involves no crowdsourcing and no research with human subjects. All data are previously published, public molecular/cellular assay datasets (deep mutational scanning, massively parallel reporter assays, FACS-seq on cell lines); the authors recruited no participants and collected no new human data.

**Evidence pointers:**
- `DATA_AVAILABILITY.md` (all accessions are public molecular-assay repositories).
- `deliverables/paper/neurips_submission_20261201/ETHICS_STATEMENT.md` (no-human-subjects statement).

## 15. Institutional review board (IRB) approvals

**Question:** Does the paper describe potential risks incurred by study participants, whether such risks were disclosed to the subjects, and whether Institutional Review Board (IRB) approvals (or an equivalent approval/review based on the requirements of your country or institution) were obtained?

**Answer:** NA

**Justification:** No human participants are involved, so there are no participant risks to disclose and no IRB approval is required. The work is a retrospective computational analysis of public cell-line assay data; no new human-subjects or animal experiments were performed by the authors. Any ethics review of the original source experiments was the responsibility of the primary studies, which are cited.

**Evidence pointers:**
- `deliverables/paper/neurips_submission_20261201/ETHICS_STATEMENT.md`.
- Paper draft-status note and §5 (retrospective public-data scope): `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`.

## 16. LLM usage

**Question:** If the LLM is an important, original, or non-standard component of the core methods in this research, does the paper describe its usage? (Note: if the LLM is used only for writing, editing, or formatting purposes and does not impact the core methodology, scientific rigor, or originality of the research, declaration is not required.)

**Answer:** NA

**Justification:** No large language model is an important, original, or non-standard component of the core methods. The core contributions are the degeneracy-aware gating rule, the abstention gate, the corrected conformal certificate, and the tie-robust evaluation protocol — all symbolic/statistical. The pretrained protein language model ESM2 (t6_8M / t12_35M) is used as a standard, published, frozen embedding asset (cited as Reference [17], checkpoints named in `DATA_AVAILABILITY.md`), not as an original or non-standard LLM component; its usage (frozen embeddings + ridge head, train-internal regularization) is fully described in §3.5/§3.5b regardless.

**Evidence pointers:**
- Paper §3.5, §3.5b, Reference [17]: `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`.
- `DATA_AVAILABILITY.md` (ESM2 checkpoint names, frozen-embedding protocol SHAs `5a4de487…`, `1481d8a0…`).
- Scale-ablation frozen summary: `.pool_staging/esm_scale_staging/results/summary.json`.

---

## Verification of this checklist

Three independent rounds (script `.pool_staging/neurips_checklist_staging/verify_neurips_checklist.py`):
- **R1** — evidence-pointer existence (every local path cited above) + curated number strings checked verbatim against the V2.8 paper md and authoritative reports.
- **R2** — independent recomputation from frozen JSONs (v3.2 12/12 + 4 abstentions + costs; v3.1+eTIS 13/17, 11/17, 10/17, 7 material; CTC v2.1 19/19 + MC range; RCPS/learned/scale counts; verification-check totals 3080 / 312 / 2253).
- **R3** — cross-artifact guards (paper md/pdf SHA-256, appendix SHA, release index v12.11 per-file hashes for cited deliverables (v12.3-indexed population), all numeric tokens in this directory traced to the paper or authoritative artifacts).

Results: `deliverables/reports/docs/NEURIPS_CHECKLIST_VERIFICATION_20261201_ROUND{1,2,3}.json`. Chinese execution report: `deliverables/reports/docs/NEURIPS_CHECKLIST_20261201.md`.