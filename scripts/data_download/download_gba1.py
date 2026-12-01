#!/usr/bin/env python3
"""GBA1 external surface: download + audit (MaveDB urn:mavedb:00001327-a-1 / GEO GSE346421).

Endpoint: lysosomal GCase activity, score = log2 activity relative to WT.
License: CC0 (MaveDB score set; published 2026-11-11, GEO 2026-11-12).
Frozen protocol: checks/v11_methods/gba1_external_frozen_protocol.json
  SHA-256 1eee9ab94bea4e05a91a5f41fed6c54883dab1178031425de01f95200c0c0615
Reconstruction (READ-ONLY reference, not re-implemented here):
  checks/v11_methods/run_gba1_external.py :: reconstruct()
  -> derived/gba1_derived.tsv.gz (frozen SHA-256
     e9fc9e8e757fb5cf09775323e76197e7072e4e4f7035e21b19a9d12b10adbb4b)

Audit assertions below are extracted verbatim from the frozen protocol
(eligibility / audit_expectations) and re-checked against the raw tables.
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (AA, THREE_TO_ONE, Audit, build_argparser, dispatch,  # noqa: E402
                    geo_landing_url, http_probe, mavedb_metadata_url,
                    mavedb_scores_url, probe_all, read_fasta, read_table,
                    sha256_bytes, sha256_file, uniprot_fasta_url, fetch_file)

SURFACE = "gba1"
URN = "urn:mavedb:00001327-a-1"
GSE = "GSE346421"
LICENSE = "CC0"
PROTOCOL_SHA = "1eee9ab94bea4e05a91a5f41fed6c54883dab1178031425de01f95200c0c0615"
DERIVED_SHA = "e9fc9e8e757fb5cf09775323e76197e7072e4e4f7035e21b19a9d12b10adbb4b"
REF_SEQ_SHA = "38e97d50880fc5ed6f0b961be3eff31062d9e7c8ddaa271c5384bb59ca0ce846"
HGVS_RE = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter|=)$")

FILES = [
    {"name": "gba1_mavedb_scores.csv", "url": mavedb_scores_url(URN),
     "sha256": "88a666d7887ce33bd120150aeaf26ae5e553d30677a1646dc091ed5f84fe80e0",
     "size_bytes": 730073, "role": "MaveDB processed score table (10,410 rows)"},
    {"name": "P04062.fasta", "url": uniprot_fasta_url("P04062"),
     "sha256": "4444c38afde48bf20ecae65008b0e793f2491a2f492b79c8e266fe123f402219",
     "size_bytes": 643, "role": "UniProt reference (536 aa); file hash is advisory "
      "(FASTA line wrapping may differ); sequence SHA-256 is the canonical invariant",
     "sequence_sha256": REF_SEQ_SHA},
]
METADATA_URLS = [mavedb_metadata_url(URN), geo_landing_url(GSE),
                 "https://rest.uniprot.org/uniprotkb/P04062"]


def audit_raw(audit, directory):
    directory = Path(directory)
    ref = read_fasta(directory / "P04062.fasta")
    audit.eq("reference_length", len(ref), 536)
    audit.eq("reference_sequence_sha256", sha256_bytes(ref.encode()), REF_SEQ_SHA)
    raw = read_table(directory / "gba1_mavedb_scores.csv")
    audit.eq("raw_rows", len(raw), 10410)
    skipped = {"Ter": 0, "ambiguous": 0, "ref_mismatch": 0, "synonymous": 0}
    kept, positions, scores, bc3, p005 = 0, set(), [], 0, 0
    for r in raw:
        m = HGVS_RE.match(str(r["hgvs_pro"]))
        if m is None:
            audit.check("hgvs_parseable", False, r["hgvs_pro"])
            continue
        r3, pos, a3 = m.groups()
        pos = int(pos)
        if a3 == "Ter":
            skipped["Ter"] += 1
            continue
        if a3 not in THREE_TO_ONE or r3 not in THREE_TO_ONE:
            skipped["ambiguous"] += 1
            continue
        ro, ao = THREE_TO_ONE[r3], THREE_TO_ONE[a3]
        if ref[pos - 1] != ro:
            skipped["ref_mismatch"] += 1
            continue
        if ro == ao:
            skipped["synonymous"] += 1
            continue
        kept += 1
        positions.add(pos)
        scores.append(float(r["score"]))
        bc3 += int(r["barcode_count"]) >= 3
        p005 += float(r["pvalue"]) < 0.05
    audit.eq("kept_missense", kept, 9886)
    audit.eq("positions", len(positions), 536)
    audit.eq("ter_skipped", skipped["Ter"], 524)
    audit.eq("ref_mismatches", skipped["ref_mismatch"], 0)
    audit.close("score_min", min(scores), -1.46511, 1e-5)
    audit.close("score_max", max(scores), 0.509661, 1e-5)
    audit.eq("barcode_count_ge3", bc3, 8607)
    audit.eq("pvalue_lt_0.05", p005, 4427)


def dry_run(args):
    audit = Audit()
    urls = probe_all(audit, FILES, timeout=args.timeout)
    meta = [http_probe(u, timeout=args.timeout) for u in METADATA_URLS]
    for m in meta:
        audit.check(f"metadata_reachable:{m['url']}", m["reachable"], m.get("error") or "")
    return audit.result(accessions=[URN, GSE], license=LICENSE,
                        protocol_sha256=PROTOCOL_SHA, urls=urls, metadata=meta,
                        notes=["dry-run: URL reachability + metadata only; no RAW download",
                               "raw SHA-256 assertions run in --mode download / audit-local"])


def download(args):
    audit = Audit()
    dest = Path(args.dest)
    fetched = []
    for f in FILES:
        strict = f["sha256"] if "sequence_sha256" not in f else None
        r = fetch_file(f["url"], dest / f["name"], expected_sha256=strict,
                       expected_size=f.get("size_bytes"))
        fetched.append(r)
        audit.check(f"download_ok:{f['name']}", r["ok"], r.get("error", ""))
        if r["ok"] and "sequence_sha256" not in f:
            audit.eq(f"sha256:{f['name']}", r["sha256"], f["sha256"])
    if all(r["ok"] for r in fetched):
        audit_raw(audit, dest)
    return audit.result(accessions=[URN, GSE], license=LICENSE,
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
                           f"got={digest} frozen={f['sha256']} (wrapping-sensitive)")  # advisory never fails the audit
        else:
            audit.eq(f"sha256:{f['name']}", digest, f["sha256"])
    if all((directory / f["name"]).exists() for f in FILES):
        audit_raw(audit, directory)
    return audit.result(accessions=[URN, GSE], license=LICENSE,
                        protocol_sha256=PROTOCOL_SHA, local=str(directory))


if __name__ == "__main__":
    sys.exit(dispatch(SURFACE, build_argparser(__doc__).parse_args(),
                      dry_run, download, audit_local))
