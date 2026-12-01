#!/usr/bin/env python3
"""eTIS GSE324577 (RiboScan) processed tables: download + audit.

Endpoint: translation initiation efficiency (TIE), mean GFP intensity of the
RiboScan FACS-seq reporter (GFP1/GFP2 average). NOT MRL, NOT polysome load,
NOT protein yield. Same translation-initiation endpoint FAMILY as the frozen
proxy's Optimus MRL training data (disclosed in the frozen protocol).
Primary surface: HEK library1 (9,685 unique sequences; eligible 7,319).
Secondary descriptive: library4-sublibrary6 in HEK / CHO / COS7.
License: GEO public supplementary; no explicit data license stated in the GEO
record (not asserted as CC0). Verhagen & Tanenbaum, bioRxiv
10.64898/2026.05.12.723742; GEO public 2026-05-13.
Frozen protocol: checks/v11_methods/etis_frozen_protocol.json
  SHA-256 212fb242cf10b377a6f1409d51693e2b3fa54098fa3f974192d65aab13fc5973
Reconstruction (READ-ONLY reference):
  checks/v11_methods/run_etis_quasiprospective.py (eligibility, suffix50
  cluster split, frozen CNN zero-shot + train-only 4-mer ridge arms).
All 13 processed tables were downloaded; RAW was NOT downloaded.
"""
import hashlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (Audit, build_argparser, check_geo_filelist, dispatch,  # noqa: E402
                    fetch_file, geo_landing_url, geo_suppl_url, http_probe,
                    probe_all, read_table, sha256_file)

SURFACE = "etis"
GSE = "GSE324577"
LICENSE = "GEO public supplementary (no explicit data license stated); bioRxiv 10.64898/2026.05.12.723742"
PROTOCOL_SHA = "212fb242cf10b377a6f1409d51693e2b3fa54098fa3f974192d65aab13fc5973"
PRIMARY = "GSE324577_RiboScan_HEK_library1_processed_data.txt.gz"
SALT = "etis20261201:"

# (filename, bytes, sha256, frozen_in_protocol)
TABLES = [
    (PRIMARY, 239860, "bdf1808cabe722e7945560ee88359d321f9c8217ee43288df9031e1814e05a3b", True),
    ("GSE324577_RiboScan_HEK_library4-sublibrary6_processed_data.txt.gz", 16984,
     "11b5b5df934a5e41c5076c57568d68320dc864eccb3d714c4b16d4cd817538b9", True),
    ("GSE324577_RiboScan_CHO_library4-sublibrary6_processed_data.txt.gz", 17312,
     "8e4303c4b6fcc348251d3aa72f51555fb0ca31335c915314cd7d56f79d83eec0", True),
    ("GSE324577_RiboScan_COS7_library4-sublibrary6_processed_data.txt.gz", 15254,
     "1d8433295725d9cc45d70ec4df6e82905af7e6f6a02349006fcba8b0d2bc9c05", True),
    ("GSE324577_Main_Frame_HEK_library4-sublibrary1_processed_data.txt.gz", 111343,
     "1ffb9c54cb5fb8f36127b5324120187071820ccd4b435c62a5de472740eb5213", False),
    ("GSE324577_Main_Frame_HEK_library4-sublibrary6_processed_data.txt.gz", 21630,
     "c45012b6208153f2c1199f51351df6cd94bd62df07addf3431c3a5820c7970b4", False),
    ("GSE324577_RiboScan_CHO_library4-sublibrary1_processed_data.txt.gz", 114437,
     "9d1dc5ead61291ebeb2536b43ffc73ce4b9c6007769bd9ed76c93e02c769bdc4", False),
    ("GSE324577_RiboScan_HEK_library1-30+stop_processed_data.txt.gz", 51703,
     "f78992d3a4250fa1e36e1c8a31a885bf757f448ec5400d9d6585c98ded71e3f4", False),
    ("GSE324577_RiboScan_HEK_library2-30_processed_data.txt.gz", 110469,
     "ac4b0e4d750d48fbd4c1dce4a448fe371b1af29bc9d54b5c8e20ef527f6bdc2f", False),
    ("GSE324577_RiboScan_HEK_library2-30x300_processed_data.txt.gz", 213513,
     "1e43cd61de0b017acfbfaa95bd2b7fb2eaaab1c1f5a16b08668d92e34131f6d9", False),
    ("GSE324577_RiboScan_HEK_library2-70_processed_data.txt.gz", 109604,
     "7162eb67d87067db275932d13d1a4f5c45ef611eb648ecc1cb66465242e42e5d", False),
    ("GSE324577_RiboScan_HEK_library2-90_processed_data.txt.gz", 90427,
     "0a990b9c51cc39d3e71446ac7b580b8447c499808ec6afde79c53e52ac4bc36b", False),
    ("GSE324577_RiboScan_HEK_library4-sublibrary1_processed_data.txt.gz", 191447,
     "738160617054b3e639d480feef4e11a1865d843d514fd763939ed6bc97de3d31", False),
]
FILES = [{"name": n, "url": geo_suppl_url(GSE, n), "sha256": s, "size_bytes": b,
          "role": "processed table" + (" (frozen protocol artifact)" if fz else " (audit snapshot hash)")}
         for n, b, s, fz in TABLES]
METADATA_URLS = [geo_landing_url(GSE)]
ADVISORY_URLS = ["https://doi.org/10.64898/2026.05.12.723742"]


def _is_nan(v):
    return str(v).strip().lower() in ("", "nan", "na", "none")


def audit_primary(audit, directory):
    rows = read_table(Path(directory) / PRIMARY)
    audit.eq("n_raw", len(rows), 9685)
    seqs = [r["Sequence"] for r in rows]
    audit.eq("unique_sequences", len(set(seqs)), 9685)
    non_atg = sum(1 for s in seqs if s[-20:-17] != "ATG")
    nan_mean = sum(1 for r in rows if _is_nan(r["mean"]))
    short_all = sum(1 for s in seqs if len(s) - 20 < 50)
    audit.eq("non_atg_designed_start", non_atg, 21)
    audit.eq("nan_mean_rows", nan_mean, 541)
    audit.eq("upstream_lt50_all", short_all, 1809)
    eligible = [r for r in rows
                if r["Sequence"][-20:-17] == "ATG"
                and len(r["Sequence"]) - 20 >= 50
                and not _is_nan(r["mean"])]
    audit.eq("n_eligible", len(eligible), 7319)
    short_after_nan = sum(1 for r in rows
                          if r["Sequence"][-20:-17] == "ATG"
                          and len(r["Sequence"]) - 20 < 50
                          and not _is_nan(r["mean"]))
    audit.eq("short_class_excluded_after_nan", short_after_nan, 1806)
    clusters = {}
    for r in eligible:
        clusters.setdefault(r["Sequence"][-50:], []).append(r)
    audit.eq("suffix50_clusters", len(clusters), 3774)
    keys = sorted(clusters, key=lambda k: hashlib.sha256((SALT + k).encode()).hexdigest())
    n = len(keys)
    nt, nd = int(n * 0.6), int(n * 0.2)
    parts = {"train": keys[:nt], "dev": keys[nt:nt + nd], "test": keys[nt + nd:]}
    want_clusters = {"train": 2264, "dev": 754, "test": 756}
    want_rows = {"train": 4372, "dev": 1555, "test": 1392}
    for nm, ks in parts.items():
        audit.eq(f"split_clusters:{nm}", len(ks), want_clusters[nm])
        audit.eq(f"split_rows:{nm}", sum(len(clusters[k]) for k in ks), want_rows[nm])


def dry_run(args):
    audit = Audit()
    urls = probe_all(audit, FILES, timeout=args.timeout)
    check_geo_filelist(audit, GSE, {f["name"]: f["size_bytes"] for f in FILES})
    meta = [http_probe(u, timeout=args.timeout) for u in METADATA_URLS]
    for m in meta:
        audit.check(f"metadata_reachable:{m['url']}", m["reachable"], m.get("error") or "")
    for u in ADVISORY_URLS:
        m = http_probe(u, timeout=args.timeout)
        audit.advisory(f"metadata_reachable_advisory:{u}", m["reachable"],
                       (m.get("error") or "") + " (doi.org/biorxiv rate-limiting is environmental)")
    return audit.result(accessions=[GSE, "10.64898/2026.05.12.723742"], license=LICENSE,
                        protocol_sha256=PROTOCOL_SHA, urls=urls, metadata=meta,
                        notes=["dry-run: URL reachability + metadata only; no RAW download",
                               "endpoint is TIE/GFP-output, not MRL; same translation-initiation family"])


def download(args):
    audit = Audit()
    dest = Path(args.dest)
    fetched = []
    for f in FILES:
        r = fetch_file(f["url"], dest / f["name"], expected_sha256=f["sha256"],
                       expected_size=f["size_bytes"])
        fetched.append(r)
        audit.check(f"download_ok:{f['name']}", r["ok"], r.get("error", ""))
        if r["ok"]:
            audit.eq(f"sha256:{f['name']}", r["sha256"], f["sha256"])
    if (dest / PRIMARY).exists():
        audit_primary(audit, dest)
    return audit.result(accessions=[GSE], license=LICENSE,
                        protocol_sha256=PROTOCOL_SHA, downloaded=fetched)


def audit_local(args):
    audit = Audit()
    directory = Path(args.local)
    for f in FILES:
        p = directory / f["name"]
        if not p.exists():
            audit.check(f"present:{f['name']}", False, str(p))
            continue
        audit.eq(f"sha256:{f['name']}", sha256_file(p), f["sha256"])
        audit.eq(f"size:{f['name']}", p.stat().st_size, f["size_bytes"])
    if (directory / PRIMARY).exists():
        audit_primary(audit, directory)
    return audit.result(accessions=[GSE], license=LICENSE,
                        protocol_sha256=PROTOCOL_SHA, local=str(directory))


if __name__ == "__main__":
    sys.exit(dispatch(SURFACE, build_argparser(__doc__).parse_args(),
                      dry_run, download, audit_local))
