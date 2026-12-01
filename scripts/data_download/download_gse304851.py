#!/usr/bin/env python3
"""GSE304851 GCK Y2H DMS surface: download + audit (missense-only benefit surface).

Endpoint: GCK (glucokinase) Y2H deep mutational scanning fitness (select t1
enrichment; higher = more WT-like function). GCK-GKRP interaction DMS + reverse
two-hybrid; tileseqMave 1.3.1. GEO public 2026-08-31.
License: GEO public supplementary; no explicit data license stated (not CC0).
Frozen protocol (missense-only formal surface):
  checks/v11_methods/gse304851_missense_frozen_protocol.json
  SHA-256 4025e31ac7d0bf1fee9e47cacbe9d44c5495564c034e15a7d69e12dbb582a15f
Reconstruction (READ-ONLY reference):
  checks/v11_methods/run_gse304851_external.py (v1 full pool) and
  run_gse304851_missense.py (missense-only, READ-ONLY reuse of the v1 derived
  artifact). WT = the unique sequence among the 391 synonymous rows (all
  identical, asserted); 19 residues are X-masked in the source reference;
  those positions plus position 1 carry NO variant rows (445 assayed positions).
  Reference DNA carries a 5' Kozak context (GCCACC); the CDS ATG starts at
  1-based nt 109 of sequence.txt.gz (the "+5 Kozak ATG offset" pitfall recorded
  in the handover); translation from that ATG matches WT at every non-X position.
  -> derived/gse304851_derived.tsv.gz (frozen SHA-256
     f492065a84a905b90516ad1ee55dab76ba1b1a05a4633ab0befdf109eeeb1add)
NOTE: the frozen staging copy names the scores table scores.csv.gz; the GEO
supplementary filenames are GSE304851_select_t1_simple_aa.csv.gz and
GSE304851_sequence.txt.gz (byte-identical to the staging copies, hash-asserted).
"""
import csv
import gzip
import io
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (AA, Audit, build_argparser, check_geo_filelist, dispatch,  # noqa: E402
                    fetch_file, geo_landing_url, geo_suppl_url, http_probe,
                    probe_all, sha256_bytes, sha256_file)

SURFACE = "gse304851"
GSE = "GSE304851"
LICENSE = "GEO public supplementary (no explicit data license stated)"
PROTOCOL_SHA = "4025e31ac7d0bf1fee9e47cacbe9d44c5495564c034e15a7d69e12dbb582a15f"
DERIVED_SHA = "f492065a84a905b90516ad1ee55dab76ba1b1a05a4633ab0befdf109eeeb1add"
WT_SHA = "996c6c9cb4e2531bc17209f35879cb9b7cd30490a3714397605e7871d3ee2410"
X_POSITIONS = [12, 13, 15, 31, 39, 56, 90, 102, 104, 136, 140, 142, 161, 169, 291, 346, 414, 458, 459]
CODON_TABLE = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L', 'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M', 'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S', 'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T', 'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*', 'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K', 'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W', 'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R', 'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G'}

FILES = [
    {"name": "GSE304851_select_t1_simple_aa.csv.gz",
     "local_aliases": ["select_t1_simple_aa.csv.gz", "scores.csv.gz"],
     "url": geo_suppl_url(GSE, "GSE304851_select_t1_simple_aa.csv.gz"),
     "sha256": "9d6de0cc451e101c5fe1ea62cd660bb3cc8751a54418b1c357776a0ac1029720",
     "size_bytes": 174426, "role": "GEO supplementary amino-acid scores (hgvs_pro, score, se, df; "
      "8,387 data rows after comment lines)"},
    {"name": "GSE304851_sequence.txt.gz", "local_aliases": ["sequence.txt.gz"],
     "url": geo_suppl_url(GSE, "GSE304851_sequence.txt.gz"),
     "sha256": "67118fe626f002fd80db45bdf057fabb86801826b6386b448ababb7af556e4ac",
     "size_bytes": 555, "role": "reference DNA (1,607 nt incl. 5' Kozak context)"},
    {"name": "gse304851_derived.tsv.gz", "url": None,
     "sha256": DERIVED_SHA, "size_bytes": 171171,
     "role": "RECONSTRUCTED artifact (7,642 rows: 391 synonymous + 7,251 missense, 445 positions); "
      "not a direct download", "derived_from": "GSE304851_select_t1_simple_aa.csv.gz + GSE304851_sequence.txt.gz"},
]
METADATA_URLS = [geo_landing_url(GSE)]


def _read_scores(path):
    with gzip.open(path, "rt") as fh:
        lines = [l for l in fh if not l.startswith("#")]
    return list(csv.DictReader(io.StringIO("".join(lines))))


def _read_derived(path):
    with gzip.open(path, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _find(directory, names):
    for base in (directory, directory / "gse304851"):
        for n in names:
            if (base / n).exists():
                return base / n
    return None


def audit_raw(audit, directory):
    directory = Path(directory)
    scores_path = _find(directory, ["GSE304851_select_t1_simple_aa.csv.gz",
                                    "select_t1_simple_aa.csv.gz", "scores.csv.gz"])
    seq_path = _find(directory, ["GSE304851_sequence.txt.gz", "sequence.txt.gz"])
    raw = _read_scores(scores_path)
    audit.eq("raw_data_rows", len(raw), 8387)
    audit.check("raw_columns", set(raw[0]) == {"hgvs_pro", "score", "se", "df"}, str(list(raw[0])))
    dna = "".join(l.strip() for l in gzip.open(seq_path, "rt")
                  if not l.startswith(">"))
    audit.eq("reference_dna_length", len(dna), 1607)
    kozak = dna.find("GCCACCATG")
    audit.check("kozak_atg_present", kozak >= 0, f"GCCACC index={kozak}")
    return dna, kozak + 6


def audit_derived(audit, directory, dna=None, cds_start=None):
    derived = _read_derived(Path(directory) / "gse304851_derived.tsv.gz")
    audit.eq("derived_rows", len(derived), 7642)
    syn = [r for r in derived if r["alt"] == "="]
    mis = [r for r in derived if r["alt"] != "="]
    audit.eq("synonymous_rows", len(syn), 391)
    audit.eq("missense_rows", len(mis), 7251)
    audit.eq("assayed_positions", len({r["pos"] for r in derived}), 445)
    wts = {r["sequence"] for r in syn}
    audit.eq("synonymous_sequences_identical", len(wts), 1)
    wt = next(iter(wts))
    audit.eq("wt_length", len(wt), 465)
    audit.eq("wt_sequence_sha256", sha256_bytes(wt.encode()), WT_SHA)
    audit.eq("x_masked_positions", [i + 1 for i, c in enumerate(wt) if c == "X"], X_POSITIONS)
    audit.eq("no_variant_rows_at_x_or_pos1",
             len({int(r["pos"]) for r in derived} & (set(X_POSITIONS) | {1})), 0)
    bad_seq, bad_alt = 0, 0
    seen = set()
    for r in derived:
        pos, alt = int(r["pos"]), r["alt"]
        want = wt if alt == "=" else wt[:pos - 1] + alt + wt[pos:]
        bad_seq += r["sequence"] != want
        if alt != "=":
            bad_alt += alt not in AA or alt == r["ref"]
        seen.add(r["hgvs"])
    audit.eq("row_sequence_consistency_violations", bad_seq, 0)
    audit.eq("missense_alt_violations", bad_alt, 0)
    audit.eq("duplicate_hgvs", len(derived) - len(seen), 0)
    if dna is not None and cds_start is not None:
        prot = "".join(CODON_TABLE.get(dna[j:j + 3], "X")
                       for j in range(cds_start, len(dna) - 2, 3)).split("*")[0]
        audit.eq("dna_translation_length", len(prot), 465)
        mismatch = [i + 1 for i, (a, b) in enumerate(zip(prot, wt)) if a != b and b != "X"]
        audit.eq("dna_translation_vs_wt_non_x_mismatches", len(mismatch), 0)


def dry_run(args):
    audit = Audit()
    urls = probe_all(audit, [f for f in FILES if f["url"]], timeout=args.timeout)
    check_geo_filelist(audit, GSE, {"GSE304851_select_t1_simple_aa.csv.gz": 174426,
                                    "GSE304851_sequence.txt.gz": 555})
    meta = [http_probe(u, timeout=args.timeout) for u in METADATA_URLS]
    for m in meta:
        audit.check(f"metadata_reachable:{m['url']}", m["reachable"], m.get("error") or "")
    return audit.result(accessions=[GSE], license=LICENSE, protocol_sha256=PROTOCOL_SHA,
                        urls=urls, metadata=meta,
                        notes=["dry-run: URL reachability + metadata only; no RAW download",
                               "full-pool v1 benefit is reference/synonymous detection; the missense-only "
                               "surface carries the benefit claim (frozen protocol)"])


def download(args):
    audit = Audit()
    dest = Path(args.dest)
    fetched = []
    for f in FILES:
        if f["url"] is None:
            continue
        r = fetch_file(f["url"], dest / f["name"], expected_sha256=f["sha256"],
                       expected_size=f["size_bytes"])
        fetched.append(r)
        audit.check(f"download_ok:{f['name']}", r["ok"], r.get("error", ""))
        if r["ok"]:
            audit.eq(f"sha256:{f['name']}", r["sha256"], f["sha256"])
    if all(r["ok"] for r in fetched):
        dna, cds_start = audit_raw(audit, dest)
        if (dest / "gse304851_derived.tsv.gz").exists():
            audit_derived(audit, dest, dna, cds_start)
        else:
            audit.check("derived_present", False,
                        "reconstruct per frozen protocol (WT from 391 synonymous rows; X-masked "
                        "reference; Kozak ATG offset) to gse304851_derived.tsv.gz, then re-run "
                        "--mode audit-local; frozen sha256 " + DERIVED_SHA)
    return audit.result(accessions=[GSE], license=LICENSE,
                        protocol_sha256=PROTOCOL_SHA, downloaded=fetched)


def audit_local(args):
    audit = Audit()
    directory = Path(args.local)
    for f in FILES:
        candidates = [directory / f["name"], directory / "gse304851" / f["name"]]
        candidates += [directory / a for a in f.get("local_aliases", [])]
        candidates += [directory / "gse304851" / a for a in f.get("local_aliases", [])]
        p = next((c for c in candidates if c.exists()), None)
        if p is None:
            audit.check(f"present:{f['name']}", False, str(candidates[0]))
            continue
        audit.eq(f"sha256:{f['name']}", sha256_file(p), f["sha256"])
    dna = cds_start = None
    if _find(directory, ["GSE304851_select_t1_simple_aa.csv.gz", "select_t1_simple_aa.csv.gz",
                         "scores.csv.gz"]) and _find(directory, ["GSE304851_sequence.txt.gz", "sequence.txt.gz"]):
        dna, cds_start = audit_raw(audit, directory)
    derived_path = _find(directory, ["gse304851_derived.tsv.gz"])
    if derived_path:
        audit_derived(audit, derived_path.parent, dna, cds_start)
    return audit.result(accessions=[GSE], license=LICENSE,
                        protocol_sha256=PROTOCOL_SHA, local=str(directory))


if __name__ == "__main__":
    sys.exit(dispatch(SURFACE, build_argparser(__doc__).parse_args(),
                      dry_run, download, audit_local))
