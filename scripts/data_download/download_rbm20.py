#!/usr/bin/env python3
"""RBM20 E-rich domain surfaces: download + audit (MaveDB 00001332-a-1 / a-2, GEO GSE348647).

PRIMARY splice assay HeLa Kyoto (urn:mavedb:00001332-a-2, n=1867);
SECONDARY localization assay HeLa Kyoto (urn:mavedb:00001332-a-1, n=1865).
License: CC BY 4.0 (both score sets, MaveDB API verified; published 2026-11-26;
bioRxiv 10.64898/2026.06.10.730167).
Frozen protocol: checks/v11_methods/rbm20_esm_frozen_protocol.json
  SHA-256 52dac222d84811265c531735dbe8d95ee3743ea19985582029c1c73d2229df94
Reconstruction (READ-ONLY reference):
  checks/v11_methods/build_rbm20_derived.py (domain offset 838, three-way
  coordinate cross-check) -> derived/rbm20_{splice,loc}_derived.tsv.gz and
  rbm20_union_sequences.tsv.gz (frozen SHA-256
  b982e615085f719d9d4accf64ff6ac9ec991f297cdca09e46fe1070b3a4d51eb, n=1882).
Download route: MaveDB REST API v1 processed score tables; the 84M GEO
processed_data.xlsx was deliberately NOT downloaded (task discipline).
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (THREE_TO_ONE, Audit, build_argparser, dispatch, fetch_file,  # noqa: E402
                    geo_landing_url, http_probe, mavedb_metadata_url,
                    mavedb_scores_url, probe_all, read_fasta, read_table,
                    sha256_bytes, sha256_file, uniprot_fasta_url)

SURFACE = "rbm20"
GSE = "GSE348647"
LICENSE = "CC BY 4.0 (both score sets)"
PROTOCOL_SHA = "52dac222d84811265c531735dbe8d95ee3743ea19985582029c1c73d2229df94"
REF_SEQ_SHA = "a805e76fbddb9ac7ddc9f0a5f81b0f398d8fc5e4569fb60201416eea78d5d6e9"
OFFSET = 838
DOMAIN = ("DDRKENTMAENEAGKEEQEGMEESPQSVGRQEKEAEFSDPENTRTKKEQDWESESEAEGESWYPTNMEELVTV"
          "DEVGEEEDFIVEPDIPELEEIVPIDQKDKICPET")
PAT = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")
REFSEQ_FASTA_URL = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
                    "?db=protein&id=NP_001127835.2&rettype=fasta&retmode=text")
BENIGN10 = [("Glu", 892, "Gly"), ("Thr", 845, "Arg"), ("Phe", 875, "Ser"),
            ("Phe", 875, "Ile"), ("Met", 846, "Val"), ("Thr", 845, "Lys"),
            ("Gln", 864, "Pro"), ("Phe", 875, "Val"), ("Ala", 873, "Thr"),
            ("Phe", 875, "Thr")]

FILES = [
    {"name": "scores_splicing.csv", "url": mavedb_scores_url("urn:mavedb:00001332-a-2"),
     "sha256": "b1451385f1eb3ff138c5401b859cd02e9c0a04e3f8f5347d61dba8e0544458ba",
     "size_bytes": 154054, "role": "MaveDB processed scores, splicing assay (1,867 missense)"},
    {"name": "scores_localization.csv", "url": mavedb_scores_url("urn:mavedb:00001332-a-1"),
     "sha256": "d90b3c604418abd644452c1c13cd68b41d498b17241b7a27f8cf983ae95310d7",
     "size_bytes": 153268, "role": "MaveDB processed scores, localization assay (1,865 missense)"},
    {"name": "detail_splicing.json", "url": mavedb_metadata_url("urn:mavedb:00001332-a-2"),
     "sha256": "195f432cf9c8cf280478edf3e45ff462dbf5f51dffa77a1a496e3c6b1f478e87",
     "size_bytes": 11100, "role": "MaveDB score-set metadata (title/methodText; coordinate cross-check B)"},
    {"name": "detail_localization.json", "url": mavedb_metadata_url("urn:mavedb:00001332-a-1"),
     "sha256": "1c5bd5e65799e758be589a5411358c3a1393834ee4f4b0415fa828096ba2b9cc",
     "size_bytes": 11116, "role": "MaveDB score-set metadata (title/methodText)"},
    {"name": "Q5T481.fasta", "url": uniprot_fasta_url("Q5T481"),
     "sha256": "929d426d8109d73f161631c9654300df61ed6ee90fb1aee95506545420eb7431",
     "size_bytes": 1337, "role": "UniProt reference (1,227 aa); file hash advisory, sequence SHA canonical",
     "sequence_sha256": REF_SEQ_SHA},
    {"name": "NP_001127835.fasta", "url": REFSEQ_FASTA_URL,
     "sha256": "854f62078896c02a0de1d65b663968156bec58510eacee3dd37608ec4188fdce",
     "size_bytes": 1300, "role": "RefSeq NP_001127835.2 (identical isoform check); file hash advisory",
     "sequence_sha256": REF_SEQ_SHA},
]
METADATA_URLS = [mavedb_metadata_url("urn:mavedb:00001332-a-2"),
                 mavedb_metadata_url("urn:mavedb:00001332-a-1"),
                 geo_landing_url(GSE), "https://rest.uniprot.org/uniprotkb/Q5T481"]
DERIVED_FILES = {
    "rbm20_splice_derived.tsv.gz": "99c9120635f4c84a80818dafbd371f7436e132198d59ad9f44267a57962e0db5",
    "rbm20_loc_derived.tsv.gz": "9b4924486d983b915c168fa072716a715109286c090c1533d06b032ee595c6d5",
    "rbm20_union_sequences.tsv.gz": "b982e615085f719d9d4accf64ff6ac9ec991f297cdca09e46fe1070b3a4d51eb",
}


def audit_derived_hashes(audit, directory):
    for name, want in DERIVED_FILES.items():
        p = Path(directory) / name
        if p.exists():
            audit.eq(f"derived_sha256:{name}", sha256_file(p), want)


def load_surface(audit, path, ref, label):
    rows = {}
    bad = {"hgvs_parseable": 0, "not_ter": 0, "missense": 0, "domain_range": 0,
           "domain_ref": 0, "fullength_ref": 0, "unique": 0, "no_nan": 0}
    for r in read_table(path):
        m = PAT.match(r["hgvs_pro"] or "")
        if not m:
            bad["hgvs_parseable"] += 1
            continue
        ref3, lp, alt3 = m.group(1), int(m.group(2)), m.group(3)
        bad["not_ter"] += alt3 in ("Ter", "=")
        r1, a1 = THREE_TO_ONE[ref3], THREE_TO_ONE[alt3]
        bad["missense"] += r1 == a1
        bad["domain_range"] += not (1 <= lp <= len(DOMAIN))
        bad["domain_ref"] += DOMAIN[lp - 1] != r1
        fp = lp + OFFSET
        bad["fullength_ref"] += ref[fp - 1] != r1
        hgvs = f"p.{ref3}{fp}{alt3}"
        bad["unique"] += hgvs in rows
        sc, ap = float(r["score"]), float(r["adj_p"])
        bad["no_nan"] += not (sc == sc and ap == ap)
        rows[hgvs] = {"pos": fp, "score": sc, "adj_p": ap}
    for k, v in bad.items():
        audit.eq(f"{label}:{k}_violations", v, 0)
    return rows


def spearman(a, b):
    def rank(xs):
        order = sorted(range(len(xs)), key=lambda i: xs[i])
        rk = [0.0] * len(xs)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
                j += 1
            avg = (i + j) / 2 + 1
            for k in range(i, j + 1):
                rk[order[k]] = avg
            i = j + 1
        return rk
    ra, rb = rank(a), rank(b)
    ma, mb = sum(ra) / len(ra), sum(rb) / len(rb)
    num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    den = (sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb)) ** 0.5
    return num / den if den > 0 else 0.0


def audit_raw(audit, directory):
    directory = Path(directory)
    ref = read_fasta(directory / "Q5T481.fasta")
    audit.eq("reference_length", len(ref), 1227)
    audit.eq("reference_sequence_sha256", sha256_bytes(ref.encode()), REF_SEQ_SHA)
    audit.check("domain_offset_838", ref[OFFSET:OFFSET + len(DOMAIN)] == DOMAIN,
                "exact domain-string match (coordinate cross-check A)")
    np_ref = read_fasta(directory / "NP_001127835.fasta")
    audit.check("refseq_uniprot_identical", np_ref == ref, "NP_001127835.2 == Q5T481")
    sp = load_surface(audit, directory / "scores_splicing.csv", ref, "splice")
    loc = load_surface(audit, directory / "scores_localization.csv", ref, "loc")
    audit.eq("splice_n", len(sp), 1867)
    audit.eq("loc_n", len(loc), 1865)
    shared = sorted(set(sp) & set(loc))
    audit.eq("shared_variants", len(shared), 1850)
    audit.eq("union_variants", len(set(sp) | set(loc)), 1882)
    audit.eq("splice_adj_p_lt_0.05", sum(1 for v in sp.values() if v["adj_p"] < 0.05), 186)
    audit.eq("loc_adj_p_lt_0.05", sum(1 for v in loc.values() if v["adj_p"] < 0.05), 19)
    for label, rows, want in (("loc", loc, 0.0136), ("splice", sp, 0.2000)):
        vals = []
        for ref3, fp, alt3 in BENIGN10:
            audit.check(f"benign10_ref:{label}:p.{ref3}{fp}{alt3}",
                        ref[fp - 1] == THREE_TO_ONE[ref3], "")
            vals.append(rows[f"p.{ref3}{fp}{alt3}"]["score"])
        audit.close(f"benign10_mean:{label}", sum(vals) / len(vals), want, 5e-4)
    audit.close("cross_endpoint_spearman_shared",
                spearman([sp[h]["score"] for h in shared], [loc[h]["score"] for h in shared]),
                0.034, 1e-3)


def dry_run(args):
    audit = Audit()
    urls = probe_all(audit, FILES, timeout=args.timeout)
    meta = [http_probe(u, timeout=args.timeout) for u in METADATA_URLS]
    for m in meta:
        audit.check(f"metadata_reachable:{m['url']}", m["reachable"], m.get("error") or "")
    return audit.result(accessions=["urn:mavedb:00001332-a-2", "urn:mavedb:00001332-a-1", GSE],
                        license=LICENSE, protocol_sha256=PROTOCOL_SHA, urls=urls, metadata=meta,
                        notes=["dry-run: URL reachability + metadata only; no RAW download",
                               "84M GEO processed_data.xlsx intentionally not part of this surface"])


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
    return audit.result(accessions=["urn:mavedb:00001332-a-2", "urn:mavedb:00001332-a-1", GSE],
                        license=LICENSE, protocol_sha256=PROTOCOL_SHA, downloaded=fetched)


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
    if all((directory / f["name"]).exists() for f in FILES):
        audit_raw(audit, directory)
    audit_derived_hashes(audit, directory)
    return audit.result(accessions=["urn:mavedb:00001332-a-2", "urn:mavedb:00001332-a-1", GSE],
                        license=LICENSE, protocol_sha256=PROTOCOL_SHA, local=str(directory))


if __name__ == "__main__":
    sys.exit(dispatch(SURFACE, build_argparser(__doc__).parse_args(),
                      dry_run, download, audit_local))
