# Data Availability

All datasets analyzed in this study are publicly available from the repositories
listed below. **No raw data, large processed tables, or model weights are
redistributed in the code repository.** Every external surface is reconstructed
from its public source by frozen, hash-asserted code; the frozen protocol
(SHA-256 recorded before any evaluation) and the reconstruction script path are
given for each surface. Executable download + audit scripts (standard library
only, Python ≥ 3.9, with a no-download `--mode dry-run` URL/metadata audit) are
provided in `scripts/data_download/`.

## External evaluation surfaces

| Surface | Accession(s) | Endpoint | License | Frozen protocol SHA-256 |
|---|---|---|---|---|
| GBA1 (benefit) | MaveDB `urn:mavedb:00001327-a-1`; GEO `GSE346421` | lysosomal GCase activity (log2 vs WT) | CC0 | `1eee9ab94bea4e05a91a5f41fed6c54883dab1178031425de01f95200c0c0615` |
| RAD51D (benefit) | GEO `GSE312720`; Nat Commun 17, 11324 (2026), DOI `10.1038/s41467-026-77941-y` | olaparib fitness (Rosace aascore, Sup. Data 3) | CC BY-NC-ND 4.0 (article); GEO supplementary under NCBI policy; non-commercial research use | `a65180ed64c270fb65b44fdeffff4409d50e7760d46156d8e3708ceb300a1f35` |
| GCK missense (benefit) | GEO `GSE304851` | GCK Y2H DMS fitness (select t1 enrichment) | GEO public supplementary; no explicit data license stated | `4025e31ac7d0bf1fee9e47cacbe9d44c5495564c034e15a7d69e12dbb582a15f` |
| RBM20 (boundary) | MaveDB `urn:mavedb:00001332-a-2` (splicing) / `urn:mavedb:00001332-a-1` (localization); GEO `GSE348647` | minigene splicing / subcellular localization (HeLa Kyoto) | CC BY 4.0 (both score sets) | `52dac222d84811265c531735dbe8d95ee3743ea19985582029c1c73d2229df94` |
| eTIS (boundary; negative transfer) | GEO `GSE324577`; bioRxiv `10.64898/2026.05.12.723742` | translation initiation efficiency (TIE; RiboScan FACS-seq mean GFP) — **not** MRL | GEO public supplementary; no explicit data license stated | `212fb242cf10b377a6f1409d51693e2b3fa54098fa3f974192d65aab13fc5973` |
| 5'UTR polysome (boundary; correct rejection) | GEO `GSE349290` | polysome-derived mean ribosome load (MRL-like) — **not** protein production | GEO public supplementary; no explicit data license stated | `58b463a7880ad33401eeef12cb1d8eba40f2b3a61f3e49909bc6816866d29383` |

ESM2-scale ablation protocols (same GBA1/RAD51D/GCK sources, read-only reuse of
the derived artifacts): `gba1_esm_frozen_protocol.json`
`5a4de487b93dad7a8eb4bc1ed6398f46a4e5f3951c7a00868276ecacf2c14c71`,
`rad51d_esm_frozen_protocol.json`
`1481d8a0d258d83967d7d4789da96c789fb65fd4b704efa656ff9d3df3c32175`.

## Source artifacts and reconstruction code

Reconstruction scripts live in `checks/v11_methods/` of the analysis repository
(branch `paper23-gates-v1`, HEAD `54420bb`). Download/audit scripts in
`scripts/data_download/` assert the frozen SHA-256 and byte size of every
artifact before any structural audit (reference-allele assertions, cluster
structure, eligibility counts).

- **GBA1** — `gba1_mavedb_scores.csv` (730,073 B; SHA-256
  `88a666d7887ce33bd120150aeaf26ae5e553d30677a1646dc091ed5f84fe80e0`) from the
  MaveDB REST v1 scores endpoint
  (`https://api.mavedb.org/api/v1/score-sets/urn:mavedb:00001327-a-1/scores`);
  reference `P04062.fasta` (UniProt REST, 536 aa; sequence SHA-256
  `38e97d50880fc5ed6f0b961be3eff31062d9e7c8ddaa271c5384bb59ca0ce846`).
  Reconstruction: `run_gba1_external.py :: reconstruct()` →
  `gba1_derived.tsv.gz` (`e9fc9e8e757fb5cf09775323e76197e7072e4e4f7035e21b19a9d12b10adbb4b`);
  9,886 missense / 536 positions, 524 Ter rows skipped, 0 reference mismatches.
- **RAD51D** — `GSE312720_aa_counts.tsv.gz` (183,200 B;
  `2b23ffd8da4e0b845826db9a3b0845823eeaa53de683f31e768ec7f4776aeac8`) from GEO
  supplementary; `rad51d_suppl_data.xlsx` (1,844,961 B;
  `4418313f30ec5bb7209f72c6d12e5322b3775a70a7d5a2b613cd65aaffd38a31`) = Nature
  MOESM3 (`https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-77941-y/MediaObjects/41467_2026_77941_MOESM3_ESM.xlsx`);
  `rad51d_paper_scores.tsv` (1,563,253 B;
  `be29f4fb95aac0ff46a2a4f0a9372e1c9d21718da0f9a558791e481330b3ca9d`) extracted
  from the xlsx sheet "Supplementary Data 3 MAVE Scores - All" (header at
  0-based row 13); reference `O75771.fasta` (328 aa; sequence SHA-256
  `f2939789a24de9a38805f84db91e7d8e992ea7f3bc620c68d361ac25eaa3c537`).
  Reconstruction: `run_rad51d_external.py :: reconstruct()` →
  `rad51d_derived.tsv.gz` (`b6baeb8e0d6587df5b1e2e9d3f747d83ea9fe80cff055653b61e893905e49c3a`);
  6,205 missense / 328 positions; 154 low-abundance variants independently
  reproduced from aa_counts (mean P0 cpm ≤ 100).
- **GCK (GSE304851)** — `GSE304851_select_t1_simple_aa.csv.gz` (174,426 B;
  `9d6de0cc451e101c5fe1ea62cd660bb3cc8751a54418b1c357776a0ac1029720`) and
  `GSE304851_sequence.txt.gz` (555 B;
  `67118fe626f002fd80db45bdf057fabb86801826b6386b448ababb7af556e4ac`) from GEO
  supplementary. WT = the unique sequence among the 391 synonymous rows
  (465 aa, X-masked at 19 positions; sequence SHA-256
  `996c6c9cb4e2531bc17209f35879cb9b7cd30490a3714397605e7871d3ee2410`); the
  reference DNA Kozak ATG starts at 1-based nt 109. Reconstruction:
  `run_gse304851_external.py` (v1 full pool) / `run_gse304851_missense.py`
  (missense-only formal surface, read-only reuse) →
  `gse304851_derived.tsv.gz` (`f492065a84a905b90516ad1ee55dab76ba1b1a05a4633ab0befdf109eeeb1add`);
  7,642 rows = 391 synonymous + 7,251 missense over 445 positions. The
  full-pool signal is reference/synonymous detection; the missense-only
  surface carries the benefit claim.
- **RBM20** — `scores_splicing.csv` (154,054 B;
  `b1451385f1eb3ff138c5401b859cd02e9c0a04e3f8f5347d61dba8e0544458ba`) and
  `scores_localization.csv` (153,268 B;
  `d90b3c604418abd644452c1c13cd68b41d498b17241b7a27f8cf983ae95310d7`) from the
  MaveDB REST v1 scores endpoints; score-set metadata JSONs
  (`detail_splicing.json` `195f432cf9c8cf280478edf3e45ff462dbf5f51dffa77a1a496e3c6b1f478e87`,
  `detail_localization.json` `1c5bd5e65799e758be589a5411358c3a1393834ee4f4b0415fa828096ba2b9cc`);
  references `Q5T481.fasta` (UniProt, 1,227 aa; sequence SHA-256
  `a805e76fbddb9ac7ddc9f0a5f81b0f398d8fc5e4569fb60201416eea78d5d6e9`) and
  `NP_001127835.fasta` (RefSeq, identical isoform). Reconstruction:
  `build_rbm20_derived.py` (E-rich domain offset 838, three-way coordinate
  cross-check) → `rbm20_splice_derived.tsv.gz`
  (`99c9120635f4c84a80818dafbd371f7436e132198d59ad9f44267a57962e0db5`),
  `rbm20_loc_derived.tsv.gz` (`9b4924486d983b915c168fa072716a715109286c090c1533d06b032ee595c6d5`),
  `rbm20_union_sequences.tsv.gz` (`b982e615085f719d9d4accf64ff6ac9ec991f297cdca09e46fe1070b3a4d51eb`);
  1,867 splicing / 1,865 localization missense, 1,850 shared. The 84 MB GEO
  `processed_data.xlsx` was deliberately not downloaded.
- **eTIS (GSE324577)** — 13 processed tables from GEO supplementary; primary
  `GSE324577_RiboScan_HEK_library1_processed_data.txt.gz` (239,860 B;
  `bdf1808cabe722e7945560ee88359d321f9c8217ee43288df9031e1814e05a3b`);
  cross-cell-line descriptive files HEK/CHO/COS7 library4-sublibrary6
  (`11b5b5df934a5e41c5076c57568d68320dc864eccb3d714c4b16d4cd817538b9`,
  `8e4303c4b6fcc348251d3aa72f51555fb0ca31335c915314cd7d56f79d83eec0`,
  `1d8433295725d9cc45d70ec4df6e82905af7e6f6a02349006fcba8b0d2bc9c05`).
  Reconstruction/evaluation: `run_etis_quasiprospective.py`; 9,685 raw rows →
  7,319 eligible (541 NaN-mean, 21 CTG near-cognate, 1,806 short-class
  exclusions), 3,774 suffix50 clusters, label-free 60/20/20 cluster split.
  No RAW download. Endpoint is TIE/GFP-output within the same
  translation-initiation family as the proxy's MRL training endpoint
  (disclosed); quasi-prospective first evaluation, not a blind test.
- **5'UTR polysome (GSE349290)** — `GSE349290_RAW.tar` (2,211,840 B;
  `78532c265ac46d2b3121f9853ab74343e3864a7ea4429100335ae7e6db7c01fd`) from GEO
  supplementary: 12 per-sample counts tables (LIB-3 and LIB-5, batches 1–3 ×
  runs 1–2; 6,237 data rows per LIB-5 file). Counts carry no sequences;
  `reconstruct_gse349290.py` fetches 1,203 GRCh38 genomic tiles (155 nt) via
  NCBI efetch (`https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={NC_0000xx.xx}&seq_start=...&seq_stop=...&rettype=fasta`),
  applies SNVs with reference-allele assertion, excludes indel/complex
  variants → `gse349290_5utr_derived.tsv.gz`
  (`3eea5200403cc424b637b7b64df37be7eea97a0c87c4dce11d1db876a9068392`).

## Internal training/evaluation data and model weights

Internal surfaces use previously published datasets, including Castillo-Hair
GEO `GSE232927` (HEK293T N50), Leppek GEO `GSE173083`, Ogden GEO `GSE139657`,
and Sample GEO `GSE114002`; their frozen input manifests and hashes are in the
repository (`checks/`, release index). ESM2 embeddings use the public
`facebook/esm2_t6_8M_UR50D` and `facebook/esm2_t12_35M_UR50D` checkpoints
(Hugging Face; not redistributed). Frozen proxy checkpoints (seed 11/23/37
`best.pt`, SHA-256 recorded in the eTIS input manifest) and all result archives
are retained in the project results archive and are available from the authors
on reasonable request; they are not committed to the code repository.

## Environment and verification

The exact compute environment is pinned in
`deliverables/reports/docs/reproducibility/conda_env_lucaone_cu128.yml`
(conda `--no-builds`) and `requirements_freeze.txt` (pip freeze): Python
3.10.22, torch 2.7.1+cu128, transformers 4.49.0, numpy 2.2.6, scipy 1.15.3,
pandas 2.3.3; NVIDIA RTX 5090 (32 GB, compute capability 12.0), driver
595.84 / CUDA 13.2, cuDNN 90701. Deterministic execution requires
`CUBLAS_WORKSPACE_CONFIG=:4096:8`, `PYTHONPATH=checks`,
`torch.use_deterministic_algorithms(True)`, `cudnn.deterministic=True`, and
real CUDA (CPU silent fallback aborts). pandas frame read-back uses
`float_precision="round_trip"`.

Three-round verification of this package (script syntax; URL/metadata
reachability in no-download dry-run; hash manifest against frozen local copies
and read-only server-side `sha256sum`) is reported in
`deliverables/reports/docs/REPRODUCIBILITY_APLUS_20261201.md`, with per-round
JSON in `deliverables/reports/docs/reproducibility/verification/`.
