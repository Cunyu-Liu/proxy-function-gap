#!/usr/bin/env python3
"""RAD51D external surface: download + audit (GEO GSE312720 / Nat Commun 2026).

Endpoint: aascore from Supplementary Data 3 (Rosace-combined olaparib fitness
across 3 reps, per-tile normalized; higher = more HR function).
License: CC BY-NC-ND 4.0 (article); GEO supplementary under NCBI policy;
non-commercial research use. Paper: Nat Commun 17, 11324 (2026),
DOI 10.1038/s41467-026-77941-y (published 2026-10-03).
Frozen protocol: checks/v11_methods/rad51d_external_frozen_protocol.json
  SHA-256 a65180ed64c270fb65b44fdeffff4409d50e7760d46156d8e3708ceb300a1f35
Reconstruction (READ-ONLY reference):
  checks/v11_methods/run_rad51d_external.py :: reconstruct()
  -> derived/rad51d_derived.tsv.gz (frozen SHA-256
     b6baeb8e0d6587df5b1e2e9d3f747d83ea9fe80cff055653b61e893905e49c3a)
  rad51d_paper_scores.tsv is EXTRACTED from rad51d_suppl_data.xlsx, sheet
  "Supplementary Data 3 MAVE Scores - All": header at 0-based row 13, data
  rows 14+; numeric coercion of aa_num/aascore/lfsr.neg/sd (frozen protocol
  source.tsv_extraction). The extracted TSV is hash-asserted, so any extraction
  tool that reproduces the frozen bytes is acceptable.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (AA, Audit, build_argparser, check_geo_filelist, dispatch,  # noqa: E402
                    fetch_file, geo_landing_url, geo_suppl_url, http_probe,
                    probe_all, read_fasta, read_table, sha256_bytes, sha256_file,
                    uniprot_fasta_url)

SURFACE = "rad51d"
GSE = "GSE312720"
DOI = "10.1038/s41467-026-77941-y"
LICENSE = "CC BY-NC-ND 4.0 (article); GEO supplementary NCBI policy; non-commercial research use"
PROTOCOL_SHA = "a65180ed64c270fb65b44fdeffff4409d50e7760d46156d8e3708ceb300a1f35"
DERIVED_SHA = "b6baeb8e0d6587df5b1e2e9d3f747d83ea9fe80cff055653b61e893905e49c3a"
REF_SEQ_SHA = "f2939789a24de9a38805f84db91e7d8e992ea7f3bc620c68d361ac25eaa3c537"
XLSX_URL = ("https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-77941-y/"
            "MediaObjects/41467_2026_77941_MOESM3_ESM.xlsx")

FILES = [
    {"name": "GSE312720_aa_counts.tsv.gz", "url": geo_suppl_url(GSE, "GSE312720_aa_counts.tsv.gz"),
     "sha256": "2b23ffd8da4e0b845826db9a3b0845823eeaa53de683f31e768ec7f4776aeac8",
     "size_bytes": 183200, "role": "GEO supplementary aa-level counts (20,631 rows = 6,877 x 3 reps)"},
    {"name": "rad51d_suppl_data.xlsx", "url": XLSX_URL,
     "sha256": "4418313f30ec5bb7209f72c6d12e5322b3775a70a7d5a2b613cd65aaffd38a31",
     "size_bytes": 1844961, "role": "Nature Supplementary Data (MOESM3); source of paper scores"},
    {"name": "rad51d_paper_scores.tsv", "url": None,
     "sha256": "be29f4fb95aac0ff46a2a4f0a9372e1c9d21718da0f9a558791e481330b3ca9d",
     "size_bytes": 1563253, "role": "EXTRACTED from xlsx (Sup Data 3, header 0-based row 13); "
      "not a direct download; hash-asserted after extraction", "derived_from": "rad51d_suppl_data.xlsx"},
    {"name": "O75771.fasta", "url": uniprot_fasta_url("O75771"),
     "sha256": "2645720bd30f10f4871d702a5f5de2a4214c753f1bc4dfb754338b5d94cdd80e",
     "size_bytes": 436, "role": "UniProt reference (328 aa); file hash advisory, sequence SHA canonical",
     "sequence_sha256": REF_SEQ_SHA},
]
METADATA_URLS = [geo_landing_url(GSE), f"https://doi.org/{DOI}",
                 "https://rest.uniprot.org/uniprotkb/O75771"]


def audit_counts(audit, directory):
    counts = read_table(directory / "GSE312720_aa_counts.tsv.gz")
    audit.eq("counts_rows", len(counts), 20631)
    seen, tile_rep_totals, per_variant = set(), {}, {}
    for r in counts:
        key = (r["aa_num"], r["aa_ref"], r["aa_mut"], r["tile"])
        seen.add(key)
        tr = (r["tile"], r["repnum"])
        tile_rep_totals[tr] = tile_rep_totals.get(tr, 0.0) + float(r["counts_p0"])
    audit.eq("counts_unique_variants", len(seen), 6877)
    for r in counts:
        vkey = (r["aa_num"], r["aa_ref"], r["aa_mut"])
        cpm = float(r["counts_p0"]) / tile_rep_totals[(r["tile"], r["repnum"])] * 1e6
        per_variant.setdefault(vkey, []).append(cpm)
    low = sum(1 for v in per_variant.values() if sum(v) / len(v) <= 100)
    audit.eq("low_abundance_variants_cpm_le_100", low, 154)


def audit_paper(audit, directory):
    ref = read_fasta(directory / "O75771.fasta")
    audit.eq("reference_length", len(ref), 328)
    audit.eq("reference_sequence_sha256", sha256_bytes(ref.encode()), REF_SEQ_SHA)
    paper = read_table(directory / "rad51d_paper_scores.tsv")
    audit.eq("paper_rows", len(paper), 6888)

    def is_true(v):
        return str(v).strip().lower() == "true"

    def has_score(v):
        return str(v).strip().lower() not in ("", "nan", "na", "none")

    audit.eq("paper_pass_cpm_false", sum(1 for r in paper if not is_true(r["pass_cpm_filter"])), 154)
    kept, positions, scores, mismatches = 0, set(), [], 0
    for r in paper:
        if r["varclass"] != "MIS" or not has_score(r["aascore"]) or not is_true(r["pass_cpm_filter"]):
            continue
        pos = int(r["aa_num"])
        if ref[pos - 1] != r["aa_ref"]:
            mismatches += 1
            continue
        if r["aa_mut"] not in AA or r["aa_mut"] == r["aa_ref"]:
            continue
        kept += 1
        positions.add(pos)
        scores.append(float(r["aascore"]))
    audit.eq("mis_with_score_kept", kept, 6205)
    audit.eq("positions", len(positions), 328)
    audit.eq("ref_mismatches", mismatches, 0)
    audit.close("score_min", min(scores), -2.28639210404219, 1e-9)
    audit.close("score_max", max(scores), 0.602271142300351, 1e-9)


def dry_run(args):
    audit = Audit()
    urls = probe_all(audit, [f for f in FILES if f["url"]], timeout=args.timeout)
    check_geo_filelist(audit, GSE, {"GSE312720_aa_counts.tsv.gz": 183200})
    meta = [http_probe(u, timeout=args.timeout) for u in METADATA_URLS]
    for m in meta:
        audit.check(f"metadata_reachable:{m['url']}", m["reachable"], m.get("error") or "")
    return audit.result(accessions=[GSE, DOI], license=LICENSE,
                        protocol_sha256=PROTOCOL_SHA, urls=urls, metadata=meta,
                        notes=["dry-run: URL reachability + metadata only; no RAW download",
                               "rad51d_paper_scores.tsv is extracted from the xlsx, not downloaded"])


def download(args):
    audit = Audit()
    dest = Path(args.dest)
    fetched = []
    for f in FILES:
        if f["url"] is None:
            continue
        strict = f["sha256"] if "sequence_sha256" not in f else None
        r = fetch_file(f["url"], dest / f["name"], expected_sha256=strict,
                       expected_size=f.get("size_bytes"))
        fetched.append(r)
        audit.check(f"download_ok:{f['name']}", r["ok"], r.get("error", ""))
        if r["ok"] and "sequence_sha256" not in f:
            audit.eq(f"sha256:{f['name']}", r["sha256"], f["sha256"])
    if (dest / "GSE312720_aa_counts.tsv.gz").exists():
        audit_counts(audit, dest)
    if (dest / "rad51d_paper_scores.tsv").exists() and (dest / "O75771.fasta").exists():
        audit_paper(audit, dest)
    else:
        audit.check("paper_scores_extracted", False,
                    "extract Sup Data 3 (header 0-based row 13) to rad51d_paper_scores.tsv, "
                    "then re-run --mode audit-local; frozen sha256 "
                    "be29f4fb95aac0ff46a2a4f0a9372e1c9d21718da0f9a558791e481330b3ca9d")
    return audit.result(accessions=[GSE, DOI], license=LICENSE,
                        protocol_sha256=PROTOCOL_SHA, downloaded=fetched)


def audit_local(args):
    audit = Audit()
    directory = Path(args.local)
    for f in FILES:
        p = directory / f["name"]
        if not p.exists():
            audit.check(f"present:{f['name']}", False, str(p))
            continue
        digest = sha256_file(p)
        if "sequence_sha256" in f:
            audit.eq(f"sequence_sha256:{f['name']}",
                     sha256_bytes(read_fasta(p).encode()), f["sequence_sha256"])
            audit.advisory(f"file_sha256_advisory:{f['name']}", digest == f["sha256"],
                           f"got={digest} frozen={f['sha256']} (wrapping-sensitive)")
        else:
            audit.eq(f"sha256:{f['name']}", digest, f["sha256"])
    if (directory / "GSE312720_aa_counts.tsv.gz").exists():
        audit_counts(audit, directory)
    if (directory / "rad51d_paper_scores.tsv").exists() and (directory / "O75771.fasta").exists():
        audit_paper(audit, directory)
    return audit.result(accessions=[GSE, DOI], license=LICENSE,
                        protocol_sha256=PROTOCOL_SHA, local=str(directory))


if __name__ == "__main__":
    sys.exit(dispatch(SURFACE, build_argparser(__doc__).parse_args(),
                      dry_run, download, audit_local))
