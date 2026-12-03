# Ethics Statement

**Paper:** Reliability-Gated Selection: Degeneracy-Aware Calibration and Conformal Certificates for Deploying Sequence Proxies (V2.8 revision batch, `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`).

## 1. Data provenance: retrospective, public, no new experiments

This work is a **retrospective computational analysis of previously published, publicly available datasets**. All external evaluation surfaces are reconstructed from public repositories (GEO, MaveDB, UniProt, RefSeq, journal supplementary material) by frozen, hash-asserted code; accessions, artifact hashes and reconstruction steps are listed in `DATA_AVAILABILITY.md`. The authors conducted **no new human-subjects research, no animal experiments, and no new wet-lab experiments**. The source data are molecular/cellular assay measurements (deep mutational scanning, massively parallel reporter assays, FACS-seq, polysome profiling) on cell lines or in vitro/in vivo library selections performed and published by the original studies, which are cited (References [1]–[4], [12]–[17], [29]). No personally identifiable information is involved; no crowdsourcing was used; no IRB approval is applicable (checklist items 14–15: NA).

## 2. Licenses, recorded as-is and respected

Licenses are recorded exactly as stated by the sources — never upgraded or assumed (`DATA_AVAILABILITY.md`, license column; `scripts/data_download/` script constants):

| Asset | License (as recorded) |
|---|---|
| GBA1 score set (MaveDB `urn:mavedb:00001327-a-1`; GSE346421) | CC0 |
| RBM20 score sets (MaveDB `urn:mavedb:00001332-a-2` / `-a-1`; GSE348647) | CC BY 4.0 (both) |
| RAD51D (GSE312720; Nat Commun 2026, DOI `10.1038/s41467-026-77941-y`) | Article CC BY-NC-ND 4.0 (non-commercial restriction); GEO supplementary under NCBI policy; used for non-commercial research |
| GCK GSE304851 | GEO public supplementary; **no explicit data license stated** |
| eTIS GSE324577 | GEO public supplementary; **no explicit data license stated** |
| 5′UTR polysome GSE349290 | GEO public supplementary; **no explicit data license stated** |
| ESM2 checkpoints (`facebook/esm2_t6_8M_UR50D`, `esm2_t12_35M_UR50D`) | MIT; public Hugging Face assets, not redistributed |

The three GEO surfaces without an explicit data license are **not** claimed to be CC0. No raw data, large processed tables or model weights are redistributed in the code repository. **License alignment (done 2026-12-01):** paper §6 and Reference [15] now write CC BY-NC-ND 4.0 for the RAD51D article, matching the authoritative license record (`DATA_AVAILABILITY.md`); the earlier "CC-BY" wording was corrected in place (license fact only; frozen numbers untouched), and the usage here (non-commercial research) is consistent with the stricter record.

## 3. Non-blind evaluation, disclosed per surface

We disclose the evaluation status of every surface rather than presenting retrospective analyses as prospective blind tests:

- **16 of 17 surfaces are retrospective**: every test half was previously evaluated under an earlier frozen protocol; the external ESM2 surfaces are new model families on previously seen splits (disclosed per surface); the ESM2 scale ablation (35M vs 8M) is non-blind on seen splits; the Ogden insertion v2 evaluation is non-blind on a 2019-public library.
- **eTIS (GSE324577) is a quasi-prospective first evaluation** — protocol frozen before any arm scoring, test evaluated exactly once — **but not a blind test**: the data were public before freeze, and the surface lies within the same translation-initiation endpoint family as the proxy's training data.
- **RGS v3.2, CTC v2.1, RCPS, learned-gate and exchangeability analyses are retrospective gate-design ablations with zero new test evaluation.**
- **The 18th surface (§3.5e) is analysis-prospective, not publication-prospective**: the protocol was frozen before any label access and test was evaluated exactly once, but the data were public on 2026-05-13 and the label file was downloaded on 2026-12-01 before freeze (never viewed; freeze preceded access, not download — disclosed in the protocol). It is non-blind, within the same translation-initiation endpoint family, and excluded from all headline counts.
- **No surface is a publication-prospective blind test.** This structural gap is stated in the paper's draft-status note and §5; closing it requires a new data channel with protocol frozen first and one-shot test evaluation.

## 4. Scientific integrity practices

The NeurIPS Code of Ethics requirements on honesty and rigor are implemented mechanically, not aspirationally:

- **Pre-registration**: SHA-256-hashed protocols frozen before computation; gate audits precede any test computation; success/failure rules honored in both directions; no threshold was changed after seeing any test result.
- **Falsified predictions disclosed**: CTC P5 strong immunity (MC P = 0.20 / 0.2655 / 0.49 on weak-signal primaries), RCPS P2 (Ogden conservative flip), GCK strict scale monotonicity (9.79% → 5.82%), learned-gate P1/P3, insertion conservation-predictability P1 (honest null), the strong-baseline increment P1 (≥6/10 strong-proxy surfaces beat fallback; met only 5/10), and the GB1 repeated-split calibration repair P1 (trust votes 0/20; the composition-shift diagnosis falsifies the subsampling-noise hypothesis) — all recorded as failed, none tuned away.
- **Negative controls retained**: the calibration-leakage run (3/7), the RBM20 id-artifact arm, the raw-rank C0-violation negative control, and the underpowered insertion v1 (test n = 27) are kept and labeled.
- **Conservative costs disclosed**: the abstention gate's forgone significant benefits (HEK 8.65%, p = 0.0004; GCK full pool 4.20%, p = 0.0032) and both sensitivity failures (S1 legacy Cao: counting it would give 13/14; S3 RBM20 v2 composition shift) are reported, with both calibers frozen — never cherry-picked.
- **Endpoint semantics strict**: TE is not protein production or MRL; TIE is not MRL, polysome load or protein yield; tropism is not production or clinical efficacy; no clinical claim is made anywhere.
- **Independent verification**: every result family passed multi-round independent re-derivation (separate implementations, independent random streams, byte-identical deterministic rebuilds); the paper itself passed 3080 retained checks plus 821 V2.5, 424 V2.6, 253 V2.7 figure-unification and 455 V2.8 prior-art supplement checks (5033 total) with 0 failures.

## 5. Dual-use and misuse considerations

The work concerns *reliability gating* of proxies on fixed, public, previously measured libraries; it releases no generative sequence model and no new biological design capability. AAV capsid tropism endpoints are adjacent to dual-use considerations in principle, but the released artifacts (gating code, frozen protocols, summary statistics, small linear heads over public ESM2 embeddings) do not enable novel vector design beyond what the public source data already support; the MBO audit empirically shows proxy-guided hill-climbing immediately leaves the measured support (0/33, 0/40 measured coverage). No pathogen-related data, no scraped personal data, and no high-risk-for-misuse assets are involved (checklist item 11: NA). Potential negative societal impacts — false assurance from marginal certificates, conservative forfeited benefit, and the non-blind evidence base — are discussed in `BROADER_IMPACT_STATEMENT.md`.

## 6. Author metadata and conflicts of interest

Author names, affiliations, corresponding-author details, conflict-of-interest declarations, and the final venue/license choices are **placeholders pending the authors' input** (`SUBMISSION_METADATA.md`); nothing has been fabricated. The current draft is anonymized ("Anonymous authors") and marked `DRAFT_NOT_SUBMITTED`.