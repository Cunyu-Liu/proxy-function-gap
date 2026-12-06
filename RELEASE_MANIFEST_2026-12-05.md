# ProxyFunctionGap Release Manifest — 2026-12-05

## Release state

- Readiness score：94/100
- Code HEAD：`baa9e6c`
- Full preprint：`manuscript/preprint_draft_v15_directionA.pdf`（35 pages；2026-12-06 增补 Limitations/AI 披露/待回填清单、TROVE2 替代背景敏感性与 SUPV3L1 GSE301408 第三 assay）
- ICML 2027 DEB prototype：`manuscript/icml2027_prototype.pdf`（4 pages）
- Anonymous code bundle：`manuscript/icml2027_anonymous_code.zip`（271 个条目/253 个文件；SHA256 `135e84d903ee048b02ec8cb19d1de3204ca5363b7ad65494d774fe33abb4d930`）
- Compact SPIDR predictions：`manuscript/spidr_compact_predictions.zip`（SHA256 `0372b790272becbafac732100136771c1718bee96ad58594d83cc4509531ab31`）
- Audit report：`ICML_2027_READINESS_REPORT.md`

## Key evidence commits

| Commit | Content |
|---|---|
| `5490bc5` | v14 evidence freeze and ICML readiness audit |
| `c938d02` | HepG2 deterministic equal-epoch auxiliary-gradient result |
| `dfe3c7d` | K562 deterministic pair confirmation |
| `084681f` | SPIDR Multi-resBind external validation tooling |
| `1f3c71b` | RNA-FM SPIDR evidence and readiness 74 |
| `e8cc89c` | PARNET external validation and readiness 78 |
| `4c4307e` | Full negative-overlap audit and readiness 80 |
| `f9929f2` | Compiled 4-page ICML 2027 prototype |
| `2518a1b` | Readiness 83 |
| `6cc8b5e` | SPIDR region-bootstrap uncertainty revision |
| `d8ed8d9` | Full v15 preprint PDF |
| `82de499` | README status update |
| `8e60cd8` | v15 contribution boundaries and figure-numbering correction |
| `fd06abd` | RiNALMo SPIDR validation, region bootstrap and readiness 90 |
| `241938c` | Tail protocol-matched control and revised capacity claims |
| `cb61673` | Supplementary Figure S2 and anonymous bundle refresh |
| `7eeee99` | Complete matched baseline for full-capacity probe |
| `dbca7f8` | Verified compact fine-tuning release pipeline |
| `09dd729` | ICML prototype refresh with RiNALMo and matched-control evidence |
| `945e457` | LoRA interim diagnostic refresh at 92 tasks |
| `3551fd5` | SPIDR peak-coordinate author-request draft |
| `1dd8277` | Qualified manuscript title to avoid overclaiming |
| `9bf5071` | Correct PARNET bibliographic metadata |
| `4ae76e0` | v15 citation and bibliography audit |
| `b5da1d0` | Project status documentation refresh |
| `dd202f9` | Anonymous bundle sanitization and identity audit |
| `46c60ff` | v15 PDF layout and caption audit |
| `bb5b304` | v15 numeric consistency audit |
| `725c665` | Frozen split integrity recheck |
| `e1d50d1` | W10 weekly research progress report |
| `8fb9188` | Shell driver syntax audit |
| `cbcadb6` | Python script syntax audit |
| `310e95a` | Centralized validation receipts in release manifest |
| `1fb38f8` | Critical script synchronization audit |
| `15165a9` | Documentation link integrity audit |
| `7c001a5` | Final submission gates in release manifest |
| `3aed9e3` | LoRA progress status update to 101 tasks |
| `b07cd27` | Git main synchronization audit |
| `15890fe` | Readiness score consistency audit |
| `dae1b25` | ICML 2027 author compliance checklist |
| `4722958` | LoRA interim diagnostic refresh at 106 tasks |
| `bb5bc1e` | Optional TROVE2 alternative-background parameters |
| `e1b1de4` | Experiment log latest-status audit view |

## Validation receipts

| Receipt | Purpose | SHA256 |
|---|---|---|
| `manuscript/icml2027_prototype_validation.json` | Official-style prototype build and text checks | `30a20ec31ec40854739efacfa0dd8ce2ac093a6a3b665faeb4991378e0477b6c` |
| `manuscript/preprint_draft_v15_layout_validation.json` | v15 page, caption and layout checks | `7b4f63b5f9586885a0ec69b378e857926820f220d840ac8bc7954ab6fb159df0` |
| `manuscript/v15_numeric_consistency_validation.json` | v15 headline-number recomputation | `c566785145b817057f79204ed82ae1cdf65bf7303f8cc33238728f657ee506cc` |
| `E1_强基线/results/split_integrity_recheck_2026-12-05.json` | Frozen split counts, hashes and LoRA data contract | `a2933e8ecd406fa05856ebe2faf2c042723ba7e9698ea4913531235797b313ad` |
| `E1_强基线/results/e1_finetune_compact_release_test.json` | Seed0 compact prediction release test | `2ca2ee3119fb5d4c3d1a845e188ed9b782be8edff098b33d953c162381907c4e` |
| `E1_强基线/results/e1_frozen_matched_tail36/effect_summary.tsv` | Tail matched-control effect summary | `5864eb4a1c5a1e406c9016b56380246fdbaae922fffe950a0310f083d4115cbd` |
| `E5_OOD/results/spidr_multiresbind_signal/region_bootstrap_rinalmo.tsv` | RiNALMo SPIDR region bootstrap | `a15d86a7d4c95db24f1dac267e424095c4e1d11887ad7a9f6ea1fe4c5f4b84f4` |
| `E5_OOD/results/ro60_altbg_sensitivity_20261205/altbg_vs_primary.tsv` | TROVE2 alternative-background sensitivity vs primary (12/12 AP sign preserved) | `e2762291ec455bf897dd9a8ea7575df0010cd5d80a33848df6a15f483983dac1` |
| `E5_OOD/results/suv3_gse301408/endpoint_tables.json` | SUPV3L1 GSE301408 primary/secondary endpoint tables (third coordinate-level assay) | `d001be3318d956bd7a1c9ded2dbff7256d8566f8cc1176ff64b89d1ba11eb5cb` |
| `E5_OOD/results/suv3_gse301408/verification.json` | SUPV3L1 GSE301408 8-combo independent verification receipt | `446425c282750a9f5a98c8aa7abf6f5a89f4bfe5803dace42b8d2d3556bce281` |
| `E5_OOD/results/suv3_gse301408/multiresbind/full_summary_supv3l1.tsv` | SUV3 Multi-resBind descriptive arm: 4-combo summary (447 pairs/293 genes, mean delta AP -0.0010) | `f2f156ba36f52193dd656a0fdacfb6596d5048e7186b472cdbbbe71f51270176` |
| `E5_OOD/results/suv3_gse301408/multiresbind/full_supv3l1.json` | SUV3 Multi-resBind descriptive arm: 60-comparison full receipt (1000 gene-bootstrap draws, neg2 head checkpoints) | `dcc9cf1628216a145a59c794ee4a3f3946db309ca9a36b1630e62a532282b6bb` |
| `E5_OOD/results/suv3_gse301408/multiresbind/gene_bootstrap_10k_supv3l1.json` | SUV3 M-arm independent 10k gene-bootstrap reproduction receipt (mean CI crosses zero) | `46c288355733f0725f51a8371ba089fb4ab7fcf1ca98d51743ca8c3223068f55` |
| `E5_OOD/results/suv3_gse301408/multiresbind/gene_bootstrap_10k_supv3l1.tsv` | SUV3 M-arm independent 10k gene-bootstrap per-combo and mean table | `ac63a893cdadfc9802a55204161a77a8e2195dab673ca355469e27e36fc08fd2` |

Release-gate audit receipt: `manuscript/release_gate_audit_2026-12-06.json`, generated by `python3 code_rareseq/icml2027_release_gate_audit.py --out manuscript/release_gate_audit_2026-12-06.json`. It is intentionally not self-hashed in the table above.

## Weight backups

Location：`artifacts/backups/20261204/`

| File | SHA256 |
|---|---|
| `lora_f0_r16_s0_weights.tar.gz` | `f48bbfb28e9a282864b4da62217992e1a77ba994476a4eed8ac4a1a447fa59cc` |
| `lora_f0_r16_s0_receipts.tar.gz` | `778082f1bd5f776da1ff031fc179eaef2237481ff3ba09634c4906e4449c4dcd` |
| `multiresbind_weights.tar.gz` | `2d1b94636d1326d7ccb5892e26d97a3c5d8d9bc6bd06c2503af76ef904ebe67c` |

## Environment

- Python 3.10.22
- PyTorch 2.11.0+cu128 / CUDA 12.8
- Full package freeze：`实验日志/environment_llr_env_freeze.txt`
- Environment notes：`环境锁定_2026-12-05.md`

## Final submission gates

| Gate | Pass criterion | Command / evidence |
|---|---|---|
| LoRA matrix | fold0 seeds 0–2 and folds1–4×seed0 all pass train/eval/retention; continuation verification passed | `e1_finetune_verify.py --runs <comma-separated runs> --require-eval --out continuation_verification.json`；`e1_finetune_summary.py --root <run_root> --log <experiments.jsonl> --continuation` |
| Full-capacity probe | Three full-probe seeds pass; R3 uses the 24-task matched baseline | `r3_capacity_verdict.py --baseline <original frozen results> --matched-baseline E1_强基线/results/e1_frozen_matched_probe24/modern_results.tsv --out <r3_out>` |
| Final predictions | Compact release contains all verified runs, passes internal SHA256/identity checks, and is published as a GitHub Release asset | `e1_continuation_finalizer.py --interval 1800 --max-wait-hours 0`（等待 ALL_DONE + 十 run 验收，脱敏打包/核验/镜像）；`e1_publish_final_release.py --publish --target main`（校验远端 main=本地 HEAD 后发布 zip/verification/receipt/SHA256SUMS） |
| Manuscript numbers | v15 numeric receipt matches current result tables | `manuscript/v15_numeric_consistency_validation.json` |
| Manuscript layout | 8-page ICML body, no undefined references, no replacement glyphs, all figures embedded | `tectonic -X compile manuscript/icml2027_prototype.tex`；`pdftotext` / `pdfinfo` checks |
| Anonymity | Author names, institution, local paths, emails and cluster host absent from anonymous bundle | Identity scan over `manuscript/icml2027_anonymous_code.zip` |
| AI / impact / reciprocity | AI Disclosure and Impact Statement present; every author profile and reciprocal-reviewer eligibility checked | ICML 2027 Author Instructions and OpenReview profiles |
| Claim boundary | If third external peak/AP remains unavailable, title/abstract/limitations explicitly retain n=2; no universal ranking claim | `ICML_2027_READINESS_REPORT.md`; v15 Limitations |

## Pending before final submission

- LoRA fold0/seed1, seed2, full capacity probe and folds1–4×seed0.
- Third novel protein / SPIDR peak coordinates (optional extension): public-source search exhausted (2026-12-06 deep check); the +4 equivalent-independent-assay branch is closed by the SUPV3L1 GSE301408 neuronal assay (claim limited to the neg1c source track; not a third novel protein). Contact authors for coordinates or accept the n=2 boundary for the central ordering-reversal claim.
- Public release of derived predictions and final anonymous artifact; `e1_continuation_finalizer.py` is waiting for the ten-run contract, then `e1_submission_finalizer.py` refreshes the anonymous bundle and `e1_publish_final_release.py --publish --target main` publishes the verified compact release assets.
- Final OpenReview reciprocal-reviewer and author-profile checks.
