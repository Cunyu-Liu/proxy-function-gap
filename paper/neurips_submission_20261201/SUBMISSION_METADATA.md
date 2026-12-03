# Submission Metadata — Placeholder Sheet (authors must fill)

**Paper:** Reliability-Gated Selection: Degeneracy-Aware Calibration and Conformal Certificates for Deploying Sequence Proxies
**Draft file:** `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md` (V2.8 revision batch; version label 2.2; md SHA-256 `3e98b484c1679cd72bbdc318033431f432b4f6b83395e5ce332d5ba81482509c`; PDF SHA-256 `eb459b105a9e1f059194c66691850a2f0c840533c8ee4f68f4ab607e275148e5`; 10 pages, main text ≤ 9; status `DRAFT_NOT_SUBMITTED`; 2026-12-03 V2.8 batch: prior-art novelty audit implementation — §1.1 uncited sentence rewritten with honest attribution, six related-work blocks + Related-Work Deltas Appendix (Appendix A, Section R), 64 references [30]–[93] added with under-review/concurrent annotations, RGS/CTC-Gate naming disambiguation, functional-regret terminology distinction, one agent systems-outlook sentence; zero scientific-number changes; headline dual-number counts unchanged; V2.7 figure unification and V2.6/V2.5 content retained).

**Nothing below marked `[TO FILL]` has been invented.** All placeholder fields require the authors' explicit input before submission (per project discipline: author/affiliation placeholders must not be fabricated).

## 1. Bibliographic metadata

| Field | Value | Status |
|---|---|---|
| Title | Reliability-Gated Selection: Degeneracy-Aware Calibration and Conformal Certificates for Deploying Sequence Proxies | Fixed (paper front matter, verbatim) |
| Authors | Anonymous authors (current draft); real names/order | **[TO FILL]** |
| Affiliations | — | **[TO FILL]** |
| Corresponding author + email | — | **[TO FILL]** |
| Author contributions (CRediT) | — | **[TO FILL]** |
| Funding / grant numbers | — | **[TO FILL]** |
| Acknowledgments | — | **[TO FILL]** |
| Target venue | NeurIPS main track (user-locked target; NeurIPS/ICML main track, TMLR/D&B fallback) | **[TO FILL: confirm venue, year, deadline]** |
| Track / subject areas | Methods track; subject areas (e.g., applications—computational biology; probabilistic methods—conformal prediction; evaluation methodology) | **[TO FILL]** |
| Conflict-of-interest declarations (COI) | All authors' COI list per venue policy | **[TO FILL]** |
| Paper license (for the venue proceedings) | — | **[TO FILL]** |
| Preprint / DOI policy | No preprint posted yet (`DRAFT_NOT_SUBMITTED`); arXiv/DOI decision | **[TO FILL]** |
| Dual submission / prior publication statement | Not submitted elsewhere; historical internal versions (V1/V2/V2.1/V2.3) are drafts of the same work, not prior publications | Confirm at submission |

## 2. Double-blind compliance (NeurIPS)

| Item | Value | Status |
|---|---|---|
| Anonymized author block | "Anonymous authors" in draft front matter | Done (draft) |
| Anonymized code/repository link for review | Repository is `github.com/Cunyu-Liu/proxy-function-gap` (branch `paper23-gates-v1`, HEAD `8d9653a` per `HANDOVER_20261201.md`) — **identifying**; an anonymized mirror/ZIP must be prepared for submission | **[TO FILL]** |
| Remove identifying URLs/acknowledgments from submitted PDF | Non-anonymized repo URL appears only in internal handover/reproducibility docs, not in the paper body; verify at typesetting | **[TO CHECK at submission]** |
| Data accessions | Public GEO/MaveDB accessions are not identifying and may stay | Done |

## 3. Submission package inventory

| Component | Path | Status |
|---|---|---|
| Main paper (md, authoritative numbers) | `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md` | Frozen (V2.8 batch, 5033 checks = 4578 retained (4325 = 3080 + 821 V2.5 + 424 V2.6, + 253 V2.7) + 455 V2.8 prior-art supplement (322 + 61 + 72), 0 failures) |
| Main paper PDF (preprint layout) | `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.pdf` | **Not a venue template** (compressed preprint, body 5.7 pt); official NeurIPS typesetting ready in this package: main.pdf (main text 9 pages + References + Appendix A, 34 pp.) and supplementary.pdf (23 pp.), neurips_2025.sty submission mode |
| Supplementary: theorem appendix (§§1–13 + §11b RCPS + §12b exchangeability) | `deliverables/paper/CTC_THEOREM_APPENDIX_20261130.md` (SHA-256 `299af134576f6711abaa6eaf4a5b88e2fe3578e3d44cab25d0cf20b5b4a7a6bf`) | Ready; submit as supplementary |
| Data availability statement | `DATA_AVAILABILITY.md` (root) | Ready; integrate per venue template |
| NeurIPS paper checklist (16 items) | `deliverables/paper/neurips_submission_20261201/NEURIPS_PAPER_CHECKLIST.md` | Ready (this package) |
| Broader impact statement | `deliverables/paper/neurips_submission_20261201/BROADER_IMPACT_STATEMENT.md` | Ready |
| Reproducibility statement | `deliverables/paper/neurips_submission_20261201/REPRODUCIBILITY_STATEMENT.md` | Ready |
| Ethics statement | `deliverables/paper/neurips_submission_20261201/ETHICS_STATEMENT.md` | Ready |
| Figures (v14 house style: Figure1 five panels a–e, Figure3 panel f analysis-prospective, Figure4a 20 surfaces, Figure5 gate-increment forest) | `deliverables/figures/v14/Figure{1..5}_*.{pdf,png,svg}` | Frozen (v14 837 point-wise checks + deterministic rebuild + 488 text-object render audit); v13 history retained read-only: `deliverables/figures/v13/Figure{1..4}_*.{pdf,png,svg}` (v13.2 540 checks, v13.3 722 checks); do not run legacy build scripts in the v13 directory |
| Code + frozen protocols + summaries | Repository `paper23-gates-v1`; release index v12.11 (`deliverables/paper/release_index_v12_11.json`, 1212 artifacts, 3636 hash checks; lineage v12.3: 751 artifacts, 2253 checks) | Anonymized link **[TO FILL]** |
| Data download/audit scripts | `scripts/data_download/` (8 py + README; dry-run executed 6/6, 92 checks) | Ready |

## 4. Pre-submission manual items (from HANDOVER_20261201.md §5, unchanged)

1. Fill author/affiliation/COI/license/venue/DOI fields above.
2. Official NeurIPS typesetting is ready in this package (main.pdf / supplementary.pdf, neurips_2025.sty submission mode, main text 9 pages); swap to the venue-year style when released and fill author metadata for camera-ready.
3. Submit CTC theorem appendix (with §11b/§12b) as supplementary; integrate `DATA_AVAILABILITY.md`.
4. **License wording alignment (done 2026-12-01):** paper §6 and Reference [15] now write CC BY-NC-ND 4.0 for the RAD51D article, matching the authoritative record `DATA_AVAILABILITY.md` (frozen numbers untouched; license-metadata edit only).
5. Editorial calibers already frozen in both variants (do not cherry-pick): Cao deployment carried by the EDL upgrade surface (legacy full-pool row counted ⇒ 13/14, disclosed as S1); HEK abstention at five-arm Bonferroni (α_arm = 0.025 sensitivity S4 deploys, FWER ≤ 0.125 disclosed).
6. Prepare anonymized repository mirror/ZIP for double-blind review.
7. Optional visual spot-check of Figure 1d alluvial / Figure 3f analysis-prospective panel / Figure 5 GB1 callout (programmatic audits passed).

## 5. Known structural gap (not fixable by metadata)

No prospective blind test exists: 16/17 surfaces retrospective, eTIS quasi-prospective but non-blind. If reviewers require stronger external validity, the only remedy is a new data channel with protocol frozen first and one-shot test evaluation (HANDOVER §7). This is disclosed in the paper and in `ETHICS_STATEMENT.md`.