# ProxyFunctionGap Release Manifest — 2026-12-05

## Release state

- Readiness score：90/100
- Code HEAD：`cbcadb6`
- Full preprint：`manuscript/preprint_draft_v15_directionA.pdf`（32 pages）
- ICML 2027 DEB prototype：`manuscript/icml2027_prototype.pdf`（4 pages）
- Anonymous code bundle：`manuscript/icml2027_anonymous_code.zip`（SHA256 `858f4bbd835083e111c0df042a6f5a2914f8224c9e88bd422ba203d6bcfd05cd`）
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

## Pending before final submission

- LoRA fold0/seed1, seed2, full capacity probe and folds1–4×seed0.
- Formal external peak/AP validation: public-source search exhausted; contact authors for coordinates or accept the n=2 boundary.
- Public release of derived predictions and final anonymous artifact.
- Final OpenReview reciprocal-reviewer and author-profile checks.
