# Data availability scripts — six external surfaces

Reproducibility package for the proxy–function gap paper (branch
`paper23-gates-v1`, HEAD `54420bb`). Every URL, expected byte size, SHA-256 and
audit assertion in this directory is a **read-only extraction** of the frozen
protocols (`checks/v11_methods/*_frozen_protocol.json`) and the original
`run_*_external.py` / `reconstruct_*.py` / `build_rbm20_derived.py` scripts.
Nothing here re-implements or modifies the frozen evaluation code.

Standard library only, Python ≥ 3.9 — no pandas/numpy/torch required.

## Surfaces

| script | surface | accessions | license |
|---|---|---|---|
| `download_gba1.py` | GBA1 GCase activity (benefit) | MaveDB `urn:mavedb:00001327-a-1`, GEO `GSE346421` | CC0 |
| `download_rad51d.py` | RAD51D olaparib fitness (benefit) | GEO `GSE312720`, DOI `10.1038/s41467-026-77941-y` | CC BY-NC-ND 4.0 (article); non-commercial research use |
| `download_rbm20.py` | RBM20 E-rich splicing / localization (boundary) | MaveDB `urn:mavedb:00001332-a-2` / `-a-1`, GEO `GSE348647` | CC BY 4.0 |
| `download_etis.py` | eTIS TIE GSE324577 (boundary, negative transfer) | GEO `GSE324577`, bioRxiv `10.64898/2026.05.12.723742` | GEO public; no explicit data license stated |
| `download_gse349290.py` | 5'UTR polysome MRL (boundary, correct rejection) | GEO `GSE349290` | GEO public; no explicit data license stated |
| `download_gse304851.py` | GCK Y2H missense (benefit) | GEO `GSE304851` | GEO public; no explicit data license stated |

## Modes

```bash
# 1) dry-run (default): URL reachability + metadata only.
#    HEAD / 1-byte Range GET probes, small GEO filelist.txt and MaveDB API
#    metadata. No file bodies, no RAW downloads.
python3 download_gba1.py --mode dry-run --out gba1_dry_run.json

# 2) download: fetch every artifact, assert frozen SHA-256 + byte size,
#    then run the structural audit (reference alleles, cluster structure, ...).
python3 download_etis.py --mode download --dest ./data/etis

# 3) audit-local: hash + structural assertions against an existing directory
#    (e.g. a frozen staging copy). No network access.
python3 download_gse304851.py --mode audit-local --local /path/to/frozen_copy

# all six at once
python3 run_all.py --mode dry-run --out-dir results/dry_run
python3 run_all.py --mode audit-local --out-dir results/audit_local
```

Exit code 0 = all checks pass; 1 = at least one failed check; 2 = CLI misuse.

## Discipline carried over from the frozen runs

- **No RAW downloads** in dry-run; the GSE349290 RAW tar is HEAD-probed only.
  The eTIS surface uses the 13 processed tables (the 84M RBM20 GEO
  `processed_data.xlsx` was deliberately never downloaded).
- **Hash-first**: every downloaded artifact is asserted against the frozen
  SHA-256 before any audit step; a mismatch aborts the run.
- **FASTA caveat**: file-level FASTA hashes are wrapping-sensitive and marked
  *advisory*; the canonical invariant is the sequence-level SHA-256
  (`sequence_sha256` in the frozen protocols), which is always asserted.
- **RAD51D extraction**: `rad51d_paper_scores.tsv` is extracted from the Nature
  MOESM3 xlsx (sheet "Supplementary Data 3 MAVE Scores - All", header at
  0-based row 13); the extracted TSV is hash-asserted, so any extraction tool
  reproducing the frozen bytes is acceptable.
- **GSE349290 reconstruction**: counts files carry no sequences;
  `reconstruct_gse349290.py` fetches 1,203 GRCh38 tiles (155 nt) via NCBI
  efetch (URL template in the script), applies SNVs with reference-allele
  assertion, and excludes indel/complex variants.
- **GSE304851 reconstruction**: WT is the unique sequence among the 391
  synonymous rows (X-masked reference, 19 positions); the reference DNA Kozak
  ATG starts at 1-based nt 109; translation matches WT at every non-X position.
- Endpoint semantics are preserved verbatim (eTIS = TIE/GFP-output, **not**
  MRL; GSE349290 = polysome MRL-like, **not** protein production; GCK full-pool
  signal is reference/synonymous detection, the missense-only surface carries
  the benefit claim).

See `../../DATA_AVAILABILITY.md` for the paper-pasteable statement and
`../../deliverables/reports/docs/REPRODUCIBILITY_APLUS_20261201.md` for the
verification report (three rounds: syntax, URL/metadata reachability, hash
manifest).
