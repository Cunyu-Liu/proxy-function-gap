#!/usr/bin/env python3
"""GSE349290 5'UTR polysome-MRL boundary surface: download + audit.

Endpoint: polysome-derived mean ribosome load = sum(i*Pol_i)/(Free+40S+sum(Pol_i)),
i=1..8, averaged across runs per construct. MRL-like (same endpoint family as
the frozen proxy); NOT protein production, NOT clinical.
Source: GEO GSE349290 (public 2026-11-13), 5'UTR libraries LIB-5 batches 1-3
runs 1-2 (LIB-3 files ship in the same RAW tar but are outside the primary pool).
License: GEO public supplementary; no explicit data license stated (not CC0).
Frozen protocol: checks/v11_methods/gse349290_frozen_protocol.json
  SHA-256 58b463a7880ad33401eeef12cb1d8eba40f2b3a61f3e49909bc6816866d29383
Reconstruction (READ-ONLY reference):
  checks/v11_methods/reconstruct_gse349290.py — counts files carry NO sequences;
  genomic GRCh38 tiles (155 nt, 1,203 tiles) are fetched per tile via NCBI
  efetch (URL template below), WT/Mut constructs built per strand, SNV applied
  at the genomic offset with reference-allele assertion; indel/complex variants
  excluded and recorded. Row-ID parsing is regex-based (batch-2 naming differs).
  -> gse349290_5utr_derived.tsv.gz (audit-snapshot SHA-256
     3eea5200403cc424b637b7b64df37be7eea97a0c87c4dce11d1db876a9068392)
"""
import gzip
import json
import sys
import tarfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (Audit, build_argparser, check_geo_filelist, dispatch,  # noqa: E402
                    fetch_file, geo_landing_url, geo_suppl_url, http_probe,
                    probe_all, sha256_file)

SURFACE = "gse349290"
GSE = "GSE349290"
LICENSE = "GEO public supplementary (no explicit data license stated)"
PROTOCOL_SHA = "58b463a7880ad33401eeef12cb1d8eba40f2b3a61f3e49909bc6816866d29383"
DERIVED_SHA = "3eea5200403cc424b637b7b64df37be7eea97a0c87c4dce11d1db876a9068392"
RAW_NAME = "GSE349290_RAW.tar"
RAW_SHA = "78532c265ac46d2b3121f9853ab74343e3864a7ea4429100335ae7e6db7c01fd"
RAW_SIZE = 2211840
TILE_LEN = 155
EFETCH_TEMPLATE = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}"
                   "&seq_start={start1}&seq_stop={stop1}&strand=1&rettype=fasta&retmode=text")
EFETCH_PROBE = EFETCH_TEMPLATE.format(acc="NC_000001.11", start1=1, stop1=1)
LIB5_MEMBERS = [f"{gsm}_LIB-5_batch{b}_run{r}_counts.tsv.gz"
                for gsm, b in (("GSM10090799", 1), ("GSM10090800", 2), ("GSM10090801", 3))
                for r in (1, 2)]
LIB3_MEMBERS = [f"GSM1009079{g}_LIB-3_batch{b}_run{r}_counts.tsv.gz"
                for g, b in ((6, 1), (7, 2), (8, 3)) for r in (1, 2)]
FILES = [{"name": RAW_NAME, "url": geo_suppl_url(GSE, RAW_NAME) + "?download=1",
          "sha256": RAW_SHA, "size_bytes": RAW_SIZE,
          "role": "GEO RAW tar: 12 per-sample counts tables (LIB-3 + LIB-5), no sequences"}]
METADATA_URLS = [geo_landing_url(GSE), EFETCH_PROBE]


def audit_raw(audit, directory):
    directory = Path(directory)
    tar_path = directory / RAW_NAME
    audit.eq("raw_tar_sha256", sha256_file(tar_path), RAW_SHA)
    audit.eq("raw_tar_bytes", tar_path.stat().st_size, RAW_SIZE)
    with tarfile.open(tar_path) as tar:
        members = sorted(tar.getnames())
        audit.eq("tar_members", len(members), 12)
        audit.eq("tar_lib5_members", sorted(m for m in members if "LIB-5" in m), sorted(LIB5_MEMBERS))
        audit.eq("tar_lib3_members", sorted(m for m in members if "LIB-3" in m), sorted(LIB3_MEMBERS))
        for name in LIB5_MEMBERS:
            with gzip.open(tar.extractfile(name), "rt") as fh:
                lines = fh.read().splitlines()
            audit.eq(f"lib5_data_rows:{name}", len(lines) - 1, 6237)
            audit.check(f"lib5_header:{name}",
                        lines[0].split("\t")[:5] == ["chr", "start", "end", "Free", "40S"],
                        lines[0][:60])
    parsed_path = directory / "gse349290_parsed.json"
    tiles_path = directory / "gse349290_tiles.json"
    if parsed_path.exists() and tiles_path.exists():
        parsed = json.loads(parsed_path.read_text())
        tiles = json.loads(tiles_path.read_text())
        audit.eq("parsed_rows", len(parsed), 6231)
        audit.eq("tiles", len(tiles), 1203)
        audit.check("parsed_libs", all(d["lib"] in ("5M", "5P") for d in parsed.values()),
                    "LIB-5 only (5M mut / 5P ref)")
        audit.check("tile_key_format",
                    all(len(k.split(":")) == 3 and k.split(":")[2] in ("f", "r") for k in tiles),
                    "chr:start:strand")
    derived = directory / "gse349290_5utr_derived.tsv.gz"
    if derived.exists():
        audit.eq("derived_sha256", sha256_file(derived), DERIVED_SHA)


def dry_run(args):
    audit = Audit()
    urls = probe_all(audit, FILES, timeout=args.timeout)
    check_geo_filelist(audit, GSE, {RAW_NAME: RAW_SIZE})
    meta = [http_probe(u, timeout=args.timeout) for u in METADATA_URLS]
    for m in meta:
        audit.check(f"metadata_reachable:{m['url']}", m["reachable"], m.get("error") or "")
    return audit.result(accessions=[GSE], license=LICENSE, protocol_sha256=PROTOCOL_SHA,
                        urls=urls, metadata=meta,
                        reconstruction={
                            "script": "checks/v11_methods/reconstruct_gse349290.py",
                            "tile_url_template": EFETCH_TEMPLATE,
                            "tile_length_nt": TILE_LEN, "n_tiles": 1203,
                            "reference": "GRCh38 RefSeq chromosomes NC_000001.11 .. NC_000024.10"},
                        notes=["dry-run: HEAD probe of the RAW tar only (body NOT downloaded); "
                               "efetch probe requests a single nucleotide",
                               "counts files contain no sequences; reconstruction fetches 1,203 tiles"])


def download(args):
    audit = Audit()
    dest = Path(args.dest)
    f = FILES[0]
    r = fetch_file(f["url"], dest / f["name"], expected_sha256=RAW_SHA, expected_size=RAW_SIZE)
    audit.check("download_ok:GSE349290_RAW.tar", r["ok"], r.get("error", ""))
    if r["ok"]:
        audit.eq("sha256:GSE349290_RAW.tar", r["sha256"], RAW_SHA)
        audit_raw(audit, dest)
    return audit.result(accessions=[GSE], license=LICENSE,
                        protocol_sha256=PROTOCOL_SHA, downloaded=[r],
                        notes=["tile sequences are fetched on demand by reconstruct_gse349290.py "
                               "(1,203 efetch calls); they are reference genome, not study RAW"])


def audit_local(args):
    audit = Audit()
    directory = Path(args.local)
    if not (directory / RAW_NAME).exists():
        audit.check("present:GSE349290_RAW.tar", False, str(directory / RAW_NAME))
        return audit.result(accessions=[GSE], license=LICENSE,
                            protocol_sha256=PROTOCOL_SHA, local=str(directory))
    audit_raw(audit, directory)
    return audit.result(accessions=[GSE], license=LICENSE,
                        protocol_sha256=PROTOCOL_SHA, local=str(directory))


if __name__ == "__main__":
    sys.exit(dispatch(SURFACE, build_argparser(__doc__).parse_args(),
                      dry_run, download, audit_local))
