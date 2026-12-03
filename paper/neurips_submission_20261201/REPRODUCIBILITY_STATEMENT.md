# Reproducibility Statement

**Paper:** Reliability-Gated Selection (V2.8 revision batch, `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`, md SHA-256 `3e98b484c1679cd72bbdc318033431f432b4f6b83395e5ce332d5ba81482509c`; 2026-12-03 V2.8 batch: prior-art novelty audit implementation — §1.1 uncited sentence rewritten with honest attribution, six related-work blocks + Related-Work Deltas Appendix (Appendix A, Section R), 64 references [30]–[93] added with under-review/concurrent annotations, RGS/CTC-Gate naming disambiguation, functional-regret terminology distinction, one agent systems-outlook sentence; zero scientific-number changes; headline dual-number counts unchanged; V2.7 figure unification and V2.6/V2.5 content retained).

We support reproducibility at four levels: frozen protocols, environment pins, executable data-access scripts, and a hash-verified release index. Every number in the paper is checked against frozen JSON artifacts by independent multi-round verification scripts.

## 1. Frozen-protocol discipline

Every analysis freezes a SHA-256-hashed protocol (estimand, split, gate, success/failure rule) **before** computation; gate audits precede any test computation; input-hash manifests are verified unchanged before and after each run; one-shot guards refuse re-evaluation once a summary exists; flawed runs are retained as negative controls; post-hoc diagnoses lead to new frozen protocols, never silent edits. Representative protocol SHA-256 prefixes (full hashes in `DATA_AVAILABILITY.md` and the frozen summaries):

| Analysis | Protocol SHA-256 (prefix) | Frozen summary (local copy) |
|---|---|---|
| RGS v3.1 (16 surfaces) | `9cfe243c…` | `.pool_staging/rgs_v31_staging/results/summary.json` |
| eTIS quasi-prospective | `212fb242…` | `.pool_staging/etis_staging/round3/summary.json` |
| RGS v3.2 abstention gate | `258ce315…` | `.pool_staging/rgs_v3_2_abstain_staging/results/summary.json` |
| CTC-Gate v2.1 fractional ranks | `80e9900a…` | `.pool_staging/ctc_gate_v2_1_staging/results/summary.json` |
| RCPS-style variant | `ca89a2d3…` | `.pool_staging/rcps_staging/results/summary.json` |
| Learned-gate LOO ablation | `49847a7f…` | `.pool_staging/learned_gate_staging/results/summary.json` |
| Exchangeability audit | `ff3ad5a0…` (+ addendum `41408bbc…`) | `.pool_staging/exchangeability_staging/results/summary.json` |
| ESM2 scale ablation | `36c6859b…` | `.pool_staging/esm_scale_staging/results/summary.json` |
| Ogden insertion v2 | `b5bfa751…` | `.pool_staging/ogden_insertion_v2_staging/results/summary.json` |
| MBO incomparability | `29b3f5ef…` | `.pool_staging/mbo_incomparability_staging/results/summary.json` |
| HEK N50 v4 precision amendment | `0a0c34db…` | `deliverables/reports/docs/HEK_N50_V4_20261201_evidence/summary.json` |
| Strong-baseline increment (V2.5 §3.1c) | `0393ae21…` | .pool_staging/gate_increment_staging/results/summary.json (695 + 224 rechecks, 0 failures) |
| Analysis-prospective first evaluation (V2.6 §3.5e) | `cec621f9…` | .pool_staging/prospective_firsteval_staging/results/summary.json (132 + 109 rechecks, 0 failures) |
| GB1 repeated-split calibration (V2.6 §3.2f) | `87aad291…` | .pool_staging/gb1_repeated_split_staging/results/summary.json (2740 + 129 rechecks, 0 failures) |

Analysis scripts live in `checks/v11_methods/` of the analysis repository (`github.com/Cunyu-Liu/proxy-function-gap`, branch `paper23-gates-v1`): `run_rgs_v3_1.py`, `run_rgs_v3_2_abstain.py`, `run_ctc_gate_v2.py`, `run_ctc_v2_extended.py`, `run_ctc_gate_v2_1.py`, `run_rcps_gate_variant.py`, `run_learned_gate.py`, `run_etis_quasiprospective.py`, `run_esm_scale_ablation.py`, `run_ogden_insertion_v2.py`, `run_mbo_incomparability.py`, `audit_tie_robustness.py`, each with round-2/3 verifiers.

## 2. Environment pins

The exact compute environment is pinned in `deliverables/reports/docs/reproducibility/`:

- `conda_env_lucaone_cu128.yml` — conda export `--no-builds`, 156 lines;
- `requirements_freeze.txt` — pip freeze, 120 exact versions (the primary reproducibility layer, including the torch cu128 wheel);
- `nvidia_smi.txt`, `gpu_info.csv`, `torch_cuda_info.txt`, `os_release.txt`, `uname.txt` — hardware/OS records.

Key values: Python 3.10.22, torch 2.7.1+cu128, transformers 4.49.0, numpy 2.2.6, scipy 1.15.3, pandas 2.3.3; NVIDIA GeForce RTX 5090 (32 GB, compute capability 12.0), driver 595.84 / CUDA 13.2, cuDNN 90701. Deterministic execution requires `CUBLAS_WORKSPACE_CONFIG=:4096:8`, `PYTHONPATH=checks`, `torch.use_deterministic_algorithms(True)`, `cudnn.deterministic=True`, and real CUDA (CPU silent fallback aborts). pandas frame read-back uses `float_precision="round_trip"`. CPU-only statistical rechecks (gate/certificate layer) run on local macOS Python 3.9.6 (numpy 2.0.2, scipy 1.13.1) and are labeled as such.

## 3. Data access and reconstruction

`DATA_AVAILABILITY.md` (workspace root, paste-ready English) lists every external surface's accession, endpoint, license (recorded as-is), frozen protocol SHA-256, per-artifact SHA-256 and byte size, download URL, and reconstruction script. Six surfaces ship executable stdlib-only scripts (Python ≥ 3.9) in `scripts/data_download/` with three modes:

- `--mode dry-run` (default): URL/metadata reachability audit, **no file-body download** — executed, 6/6 surfaces, 92 checks, 0 failures (`scripts/data_download/results/dry_run_20261201/`);
- `--mode download`: per-artifact download with frozen SHA-256/byte-size assertions (abort on mismatch) + structural audit — implemented, not executed in the packaging task (no RAW downloads by discipline);
- `--mode audit-local`: zero-network hash + structure audit of frozen local copies — executed on three surfaces, 83 structural assertions, 0 failures.

No raw data, large processed tables or model weights are redistributed; frozen proxy checkpoints and result archives are available from the authors on reasonable request. ESM2 embeddings use the public `facebook/esm2_t6_8M_UR50D` and `facebook/esm2_t12_35M_UR50D` checkpoints (not redistributed).

## 4. Release index v12.11 and verification

Release index v12.11 (`deliverables/paper/release_index_v12_11.json`) catalogs **1212 artifacts**, each with SHA-256 + byte size + source category. Three independent hash paths (hashlib / shasum / openssl) re-verified every artifact: 1212 × 3 = 3636 checks, 0 failures, 0 diverge (`deliverables/paper/release_index_v12_11_verification.json`, `all_pass=true`). Lineage v12.3: 751 artifacts (63,499,086 bytes, 61 categories), 751 × 3 = 2253 checks, 0 failures (report `deliverables/reports/docs/RELEASE_V12_3_20261201.md`).

Independent result verification (all 0 failures): paper V2.8 batch **5033** checks (**4578** retained = 4325 (3080 + 821 V2.5 + 424 V2.6) + 253 V2.7 figure-unification supplement, re-run on the V2.8 manuscript via the v28_legacy byte-exact revert, `deliverables/reports/docs/PAPER_V2_7_SUPPLEMENT_VERIFICATION_20261203_ROUND{1,2,3}.json` + **455** V2.8 prior-art supplement = 322 + 61 + 72, deliverables/reports/docs/PAPER_V2_8_SUPPLEMENT_VERIFICATION_20261203_ROUND{1,2,3}.json; analysis-prospective 132 + 109; GB1 repeated-split 2740 + 129; strong-baseline increment 695 + 224; figures v14 837 point-wise + 488 text-object render audit + byte-identical deterministic rebuild) — original V2.4 batch **3080** checks (1578 retained + 131 MBO + 469 V2.3 + 902 V2.4 supplement; `deliverables/reports/docs/PAPER_V2_2_VERIFICATION_20261201_ROUND{1,2,3}.json`, `PAPER_V2_2_MBO_SUPPLEMENT_VERIFICATION_20261201_ROUND{1,2,3}.json`, `PAPER_V2_3_SUPPLEMENT_VERIFICATION_20261201_ROUND{1,2,3}.json`, `PAPER_V2_4_SUPPLEMENT_VERIFICATION_20261201_ROUND{1,2,3}.json`); v3.1 243 + 245; eTIS 66 + 59 (GPU re-inference maxdiff = 0); scale ablation 106 + 148; RCPS 356 + 69; insertion 43 + 43; MBO 99 + 104; CTC v2.1 725 + 475; learned gate 109 + 40; exchangeability 514 + 168; v3.2 abstention 376 + 271 (three independent exact-hypergeometric implementations); HEK v4 51 + 100; RBM20 v2 46 + 48, 35M 170 + 167; GSE349290 v2 57+15; appendix §11b 111 × 3 and §12b 554 × 3 (`deliverables/reports/docs/CTC_APPENDIX_11B_VERIFICATION_20261201.json`, `CTC_APPENDIX_12B_VERIFICATION_20261201.json`); reproducibility package 174 + 77 + 61 = 312 (`deliverables/reports/docs/reproducibility/verification/round{1,2,3}_results.json`); figures v13.2 251 + 198 + 91 = 540 (`deliverables/figures/v13/verification/v13_2_round{1,2,3}_results.json`); figures v13.3 396 + 154 + 172 = 722 (deliverables/figures/v13/verification/v13_3_round{1,2,3}_results.json). The full test suite passes (332 passed + 106 subtests, remote `python -m pytest -q`).

## 5. Honest limitations of the reproducibility package

- `--mode download` is implemented but was not executed (task discipline: no RAW/large-file downloads); reachability evidence is dry-run metadata level plus frozen-copy/remote hash level (12 remote raw files verified by read-only `sha256sum`).
- conda export uses `--no-builds`: conda packages are not build-pinned; the pip freeze (120 exact versions) is the primary reproducibility layer.
- FASTA file-level hashes are advisory (newline-sensitive); the authoritative invariant is the sequence-level SHA-256 asserted by the scripts.
- GSE349290 sequence reconstruction requires 1,203 GRCh38 efetch calls (reference genome, not study RAW); the script provides the URL template and a 1-nt probe.
- Per-experiment wall-clock times are not systematically recorded in frozen summaries; hardware/memory/environment are fully pinned (checklist item 8).
- The current paper PDF is a compressed preprint layout (matplotlib renderer, body 5.7 pt), **not** a venue template; the official NeurIPS typesetting package (main text 9 pages, neurips_2025.sty) ships in deliverables/paper/neurips_submission_20261201/ (main.pdf / supplementary.pdf); final venue-year style and author metadata remain pre-submission manual items.