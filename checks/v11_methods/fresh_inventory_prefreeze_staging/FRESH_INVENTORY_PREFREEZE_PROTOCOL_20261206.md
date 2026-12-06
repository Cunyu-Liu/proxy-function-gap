# Fresh-inventory prefreeze protocol · FGFR2 / MET (DAS-v1 Tier-2b)

**Date**: 2026-12-06 (Asia/Shanghai)
**Status**: PREFREEZE complete — identity / split / hash manifests frozen **before any label access**. Confirmatory run **BLOCKED** until GPU scoring is explicitly authorized (shared RTX 5090 32 GB; ~16.7/32.6 GB used by another project at assignment; no GPU job launched in this swarm).
**Scope**: prepare FGFR2 and MET as fresh candidate inventories from official MaveDB / ProteinGym sources; identity-only downloads/parses; license + overlap audit; pre-registration-ready protocol builders; freeze manifests; rank for the first confirmatory run; state exact later GPU/CPU commands.
**Discipline**: no label column parsed; no label statistic computed; MaveDB `scoreDistribution` / `scoreCalibrations` not read; no tracked file modified; all new artifacts under `.pool_staging/fresh_inventory_prefreeze_staging/`.

---

## 1. Sources (official, identity-only)

| Candidate | Official source | Endpoint | License (authoritative) | Public date |
|---|---|---|---|---|
| **FGFR2** | MaveDB `urn:mavedb:00001329-a` (10 FGFR2 drug sets, n=2,738 each) + `urn:mavedb:00001256-a` (3 FGFR2 sets: activation/futibatinib/pemigatinib, n=2,122 each) | NCI-H1581 overexpression positive-selection drug-resistance / activation fitness | MaveDB deposit **CC BY-SA 4.0**; Nat Genet paper `10.1038/s41588-025-02431-8` **CC BY 4.0** (Crossref vor/tdm) | 2026-11-20 / 2025-11-13 (MaveDB); paper 2025-12-08 |
| **MET** | ProteinGym v1.3 `MET_HUMAN_Estevam_2023.csv` (DMS_sub_94, n=5,393) | human cell line growth linked to kinase activity (IL-3 withdrawal) | eLife 2024 `10.7554/eLife.91619` **CC BY 4.0** (Crossref vor/am/tdm); author GitHub `fraser-lab/MET_KinaseDomain_DMS` **MIT**; ProteinGym data follows original paper | 2023-08-03 bioRxiv `10.1101/2023.08.03.551866` / 2024-09-13 eLife |

- FGFR2 `urn:mavedb:00001329-a-1` **excluded**: metadata inconsistency (title/targetGene = FGFR3, n=2,784 ≠ 2,738; experiment-level FGFR2). The 10 title-consistent FGFR2 sets are used.
- MET is **not** in MaveDB (search + eLife v1 data availability: SRA `PRJNA993160` + GitHub only). ProteinGym is the official curated channel; raw SRA reads **not** downloaded.
- ProteinGym zip downloaded whole (43,021,128 B; sha256 `3a83766254ac9ac9984ec25cb73c6e010ea4418f5e35f143933e6b6e6473b921`); only the MET member extracted (1,692,707 B; sha256 `75d3a221eddf9fbb8cbb2236fe8f18fbfd05dc7e15e15fc1d2ebf67f29572578`).

## 2. Identity manifests (no labels)

Identity columns parsed: MaveDB `accession, hgvs_nt, hgvs_splice, hgvs_pro`; ProteinGym `mutant, mutated_sequence`. Score / SDV / replicate / `DMS_score` / `DMS_score_bin` columns never read.

- **FGFR2**: all 13 sets cover **320 positions 461–780** (= UniProt **P21802** 461–780, offset 0; deposited reference = P21802 + C-terminal `GSG` tag, 824 aa; kinase window identical to P21802). **0 reference-allele mismatches**; all rows missense. `00001329` library = 2,738 nt rows → **2,175 unique protein missense**; `00001256` = 2,122 nt rows → **1,876 unique**, a **strict subset** of `00001329` (intersection 1,876; only-329 = 299). All 10 drug sets share the identical library.
- **MET**: **5,393 unique single-aa missense** over all **287 positions** (construct 1–287 = **P08581** 1059–1345, offset0 1058). **0 reference-allele mismatches**; `mutated_sequence` length 287 consistent.
- Per-set identity TSVs + `identity_manifest.json` + `hash_manifest.json` (25+ raw artifacts, sha256 + bytes) under `manifests/`.

## 3. Pre-registered position-cluster splits (identity-only, frozen seed)

Rule: `u01 = int(sha256(f"{seed}|{surface_id}|{uniprot_pos}"),16)/2**256`; train < 0.6 ≤ dev < 0.8 ≤ test. Seed **20261206**. Cluster unit = UniProt position (mirrors DAS-v1 frozen position-cluster bootstrap). FGFR2 uses one library-level split shared by all 13 sets (cross-drug surfaces NOT independent).

| Surface | positions | train | dev | test | test ≥ 30 |
|---|---:|---|---|---|---|
| FGFR2 `fgfr2_P21802_461_780` | 320 | 177 p / 1,516 r | 73 p / 628 r | **70 p / 594 r** | ✓ |
| MET `met_P08581_1059_1345` | 287 | 176 p / 3,310 r | 44 p / 835 r | **67 p / 1,248 r** | ✓ |

Both satisfy the DAS-v1 Tier-2b ≥30-test-cluster power gate. FGFR2 dev = 73 positions (vs GB1's 5 → lower composition-drift risk); MET per-position protein coverage ≈18.8 vs FGFR2 ≈6.8 (denser within-cluster label distribution).

## 4. Ranking for the FIRST confirmatory run

**#1 MET · #2 FGFR2.** Criteria (identity-level + published priors; no inventory label statistics):

| Criterion | MET | FGFR2 | Edge |
|---|---|---|---|
| ≥30 test clusters | 67 ✓ | 70 ✓ | tie |
| Dev positions (boundary-cut stability) | 44 | 73 | FGFR2 |
| Direct published per-assay two-model prior | **ESM2-8M/35M Spearman 0.452/0.515, top-recall 0.143/0.148** (official ProteinGym benchmark, re-read) | absent from ProteinGym; class-level kinase prior only | **MET** |
| License cleanliness | CC BY 4.0 + MIT (permissive) | CC BY-SA 4.0 (ShareAlike on redistribution) | **MET** |
| Pool-unit simplicity | protein-level, 5,393 unique = rows | nt-level 2,738 rows → 2,175 unique (duplicate-codon ambiguity) | **MET** |
| Per-position coverage density | ≈18.8 | ≈6.8 | **MET** |
| Source metadata integrity | single clean assay | `-a-1` inconsistency (excluded); GSG tag | **MET** |
| Recency / freshness | 2023/2024 | **2026-11-20** | FGFR2 |
| Cross-context narrative | single assay | multi-drug × paralogs (but non-independent) | FGFR2 |

**Rationale**: the dominant risk to C-METHOD is dev-gate failure / single-arm dominance / composition drift (Parkin, GB1 lessons). MET carries the only **direct per-assay published two-model non-degeneracy evidence** of the two, the cleanest license for anonymous redistribution, a simple protein-level pool, and dense per-position coverage → highest prior probability of a clean, testable, two-arm-non-degenerate confirmatory surface. FGFR2 is fresher and richer for a **second** surface / cross-drug composition-drift extension, but its prior is class-level only, its SA license complicates derived-manifest redistribution, its nt-level pool needs a pre-registered pool-unit decision, and its cross-drug surfaces are non-independent (cannot naively inflate aggregate denominators). Boot seeds follow rank: MET i=0 → 20261206; FGFR2 i=1 → 20261207.

## 5. Confirmatory protocol (pre-registration-ready; inherits DAS-v1)

`manifests/fresh_inventory_confirmatory_protocol.json` inherits the DAS-v1 frozen estimand verbatim: k=16, round-9, `U_tie_neutral / U_id_lex / U_das_uni / U_das_sec`, regret = pool_max_label − U; main contrast **Δ = U(DAS) − U(B1)**, B1 = frozen id-lex `(−score9, Sequence ID, row)`; caliber-matched cluster bootstrap B=5000 (percentile CI primary, sign-p floor 2/(B+1), BCa/BC sensitivity-only); thresholds degeneracy 0.5 / gate α 0.05 / min-gap 2e-10; dev boundary-cut (rank16==rank17) + secondary gate G1∧G2 before test; branches A/B/C.
- **Arms**: primary9 = round9(ESM2-t12_35M ridge proxy), secondary9 = round9(ESM2-t6_8M ridge proxy); pinned HF revisions + weight sha256 reused read-only from the ADRB2 frozen protocol; ridge readout train-only α, CPU numpy float64.
- **Success M2**: ≥1 power-adequate surface (≥30 test clusters, dev gate pass) with DAS−B1 Holm-adjusted CI upper < 0 AND P6 zero-perturbation → C-METHOD confirmed. **Failure F2**: all passing surfaces CI contains 0 / reversed → C-METHOD falsified (C-EVAL unaffected). Stop rules inherited + GPU-forbidden-until-authorized + manifest-mismatch abort + first-label-access-only-via-guarded-postfreeze-build.

## 5b. Implemented runner + postfreeze builder (synthetic-dry-tested; NOT executed on real data)

- `das_estimand.py` — **verbatim** reuse of the DAS-v1 estimand from `run_das_v1.py` (`best_rank_weights`/`u_tie_neutral`/`u_key_order`/`make_id_key_rank`/`make_sec_key_rank`/`dev_audit`/`boot_contrast` + secondary-key G1/G2 gate). No scientific change.
- `build_fresh_inventory_derived_postfreeze.py` — **first label access**, guarded one-shot: asserts prefreeze `input_manifest_sha256` + protocol SHA + identity-only audit; re-applies eligibility; attaches MET `DMS_score` / FGFR2 `score` (never `DMS_score_bin`/`SDV`/replicates); identity frame == frozen TSV; split taken from the **frozen** split manifest (never recomputed from labels); drops non-finite scores (count disclosed); existing manifest aborts.
- `run_das_v1_tier2b_fresh.py` — stages `prepare/extract/fit/dev_audit/deploy/summarize/combine`. `extract` asserts real CUDA (`require_cuda`; OOM exit 75); `fit` train-only ridge α (`esm_common.select_alpha`); `dev_audit` runs DAS boundary-tie + secondary-key G1/G2 audit on **both** arms + non-dominance/competitive regime gate (`tau_sd=0.02`, inherited ADRB2) **before** any test, degeneracy rejection stops; `deploy` is the **one-shot** test computing exact `U_tn`/`U_id`/`U_DAS` + caliber-matched cluster bootstrap (B=5000), writing **C-EVAL** (caliber gap) and **C-METHOD** (DAS−B1 id-lex) separately; `summarize` gates C-METHOD success M2 on competitive regime + ≥30 test clusters + dev gate + Holm-ready CI upper<0 + P6; `combine` applies cross-surface Holm to C-METHOD (C-EVAL never merged).
- `test_fresh_runner_dry.py` — **13 synthetic dry-test groups pass** (estimand invariance/constant=mean/id-lex & sec dual-path; dev boundary-cut; secondary gate; regime 6 cases; branch A/C + bootstrap determinism; Holm; postfreeze eligibility MET/FGFR2; dev-before-test + one-shot guards; C-EVAL/C-METHOD separation; dominant-regime power ceiling; combine Holm; real-CUDA assert). No real labels/embeddings/GPU/test touched.
- Framework reuse: `esm_common.py` (read-only), ADRB2/Parkin stage guards + one-shot + dev-before-test + regime gate. `reference/esm_common.py` is a local-only dry-test copy (NOT mirrored/committed; remote uses the existing `checks/v11_methods/esm_common.py`).

## 6. Exact later GPU/CPU commands (NOT executed now)

Launcher template: `launch_fresh_inventory_confirmatory.sh` (mirrors `launch_prospective_double_arm_adrb2.sh`). Env: `cd /home/proxy-function-gap; export CUBLAS_WORKSPACE_CONFIG=:4096:8 PYTHONPATH=checks HF_HUB_OFFLINE=1; PY=/root/miniconda3/envs/lucaone_cu128/bin/python`. Results: `/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_das_v1_tier2b_fresh_inventory_v1/results`.

```bash
# 0) assert prefreeze freeze hash BEFORE any label access (input_manifest_sha256)
# 1) FIRST label access (guarded one-shot) — future runner, mirrors build_adrb2_derived_postfreeze.py
$PY checks/v11_methods/build_fresh_inventory_derived_postfreeze.py <surface>
# 2) prepare
$PY checks/v11_methods/run_das_v1_tier2b_fresh.py prepare <surface>
# 3) GPU extract — real CUDA, OOM rc=75 wait-and-retry (initial + <=5), occupancy logged per attempt
$PY checks/v11_methods/run_das_v1_tier2b_fresh.py extract <surface>
# 4) CPU stages (dev_audit rejection stops before any test evaluation; deploy is one-shot)
$PY checks/v11_methods/run_das_v1_tier2b_fresh.py fit <surface>
$PY checks/v11_methods/run_das_v1_tier2b_fresh.py dev_audit <surface>
$PY checks/v11_methods/run_das_v1_tier2b_fresh.py deploy <surface>
$PY checks/v11_methods/run_das_v1_tier2b_fresh.py summarize <surface>
# 5) after BOTH surfaces: cross-surface Holm for C-METHOD (C-EVAL separate)
$PY checks/v11_methods/run_das_v1_tier2b_fresh.py combine
# <surface> = met_estevam2023 (rank1) | fgfr2_erdafitinib (rank2)
```

Local CPU prefreeze builders (already run):
```bash
python3 .pool_staging/fresh_inventory_prefreeze_staging/build_identity_manifests.py
python3 .pool_staging/fresh_inventory_prefreeze_staging/build_split_manifests.py
python3 .pool_staging/fresh_inventory_prefreeze_staging/audit_prefreeze.py
python3 .pool_staging/fresh_inventory_prefreeze_staging/build_fresh_inventory_protocol.py
python3 .pool_staging/fresh_inventory_prefreeze_staging/freeze_prefreeze.py
```
Future work at GPU authorization: implement `build_fresh_inventory_derived_postfreeze.py` + `run_das_v1_tier2b_fresh.py` (read-only reuse of `checks/v11_methods/esm_common.py`, `scripts/gate_cross_task/policy.py`, the prospective_double_arm framework); do not modify existing tracked files.

## 7. License + overlap audit (`manifests/prefreeze_audit.json`)

- **License**: FGFR2 CC BY-SA 4.0 (SA applies to redistributed adaptations; derived manifests carry SA notice if redistributed); MET CC BY 4.0 + MIT (permissive, attribution).
- **Overlap**: FGFR2 (P21802) / MET (P08581) ∉ touched protein set {GBA1 P04062, RAD51D O75771, GCK P35557, RBM20 Q5T481, Parkin O60260, avGFP P42212, TEM1 P62593, GB1 P06654, AAV2 P03135}; RNA surfaces zero protein overlap. FGFR2↔MET exact variant overlap = 0, position overlap = 0 (both human RTK kinase domains — family-level homology disclosed, distinct genes/labs). FGFR2 cross-drug shared library → non-independent; `00001256` ⊂ `00001329`.
- **Never evaluated**: local grep for `00001329|00001256|MET_HUMAN_Estevam|Estevam_2023|fraser-lab/MET` matches only the 2026-12-04 search report, the ADRB2 builder (FGFR listed as a fallback candidate requiring its own frozen protocol), anonymous-release copies, and coincidental Cao RBP-motif substrings. No FGFR2/MET scores/protocol/derived/summary exists.

## 8. Disclosures

- analysis-prospective only (data public); **not** publication-prospective blind test. Protocol frozen before label access satisfies the executable prospective discipline, not blind wet-lab prospective.
- **Incidental exposure**: the MaveDB `/scores` format probe (`head -2`) on `-a-3` displayed one data row including its score incidentally. No label column programmatically parsed, no statistic computed, no decision used it; subsequent downloads read header only. Recorded in `prefreeze_audit.json`.
- Published ProteinGym zero-shot aggregates (MET 0.452/0.515) are external published priors, **not** computed from these inventories' labels; the dev non-degeneracy audit is the actual first gate.
- FGFR2 deposited reference = P21802 + GSG tag; MET construct = P08581[1059:1345].

## 9. Freeze + verification

`freeze_prefreeze.py` → `manifests/fresh_inventory_prefreeze_frozen.json` (+ `prefreeze_frozen_sha256.txt`): sha256 + bytes of all builders, manifests, per-set identity/split TSVs, protocol md; `input_manifest_sha256` over the sorted entry table; `frozen_before_any_label_access=True`.
Verification plan: R1 builder syntax + identity-only self-check; R2 independent identity re-parse + reference-allele re-assertion + split-hash recompute; R3 hash three-path (hashlib/shasum/openssl) + deterministic rebuild byte-identity.