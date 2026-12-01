#!/usr/bin/env python3
"""Shared helpers for the six external-surface data-availability scripts.

Standard library only (Python >= 3.9); no pandas/numpy required, so the audit
runs on any machine. Download logic and expected hashes are a READ-ONLY
extraction of the frozen protocols and run_*_external.py / reconstruct_*.py
scripts in checks/v11_methods/ of the analysis repository (branch
paper23-gates-v1, HEAD 54420bb); nothing here re-implements or modifies the
frozen evaluation code.

Modes (per surface script):
  dry-run     probe URL reachability + metadata only (HEAD / 1-byte Range GET,
              small GEO filelist.txt / MaveDB API metadata). No file bodies,
              no RAW downloads.
  download    fetch every listed artifact, assert frozen SHA-256 / byte size,
              then run the structural audit assertions.
  audit-local run hash + structural assertions against an existing directory
              (e.g. a frozen staging copy); network is not touched.
"""
import argparse
import csv
import gzip
import hashlib
import json
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

RETRIES = 5
USER_AGENT = ("proxy-function-gap-data-availability/1.0 "
              "(+https://github.com/Cunyu-Liu/proxy-function-gap)")
AA = "ACDEFGHIKLMNPQRSTVWY"
THREE_TO_ONE = dict(zip(
    "Ala Arg Asn Asp Cys Gln Glu Gly His Ile Leu Lys Met Phe Pro Ser Thr Trp Tyr Val".split(),
    "ARNDCQEGHILKMFPSTWYV"))


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_fasta(path):
    text = Path(path).read_text()
    return "".join(l.strip() for l in text.splitlines() if l and not l.startswith(">"))


def _request(url, method="GET", headers=None, timeout=40):
    req = urllib.request.Request(url, method=method)
    req.add_header("User-Agent", USER_AGENT)
    for k, v in (headers or {}).items():
        req.add_header(k, v)
    return urllib.request.urlopen(req, timeout=timeout)


def http_probe(url, timeout=40):
    """Reachability + metadata without downloading the body.

    Tries HEAD first; if the server refuses HEAD or omits Content-Length,
    falls back to a 1-byte Range GET. Retries <= 5 with backoff.
    """
    out = {"url": url, "reachable": False, "status": None, "method": None,
           "content_length": None, "content_type": None, "last_modified": None,
           "etag": None, "error": None}
    last_err = None
    for attempt in range(RETRIES):
        for method, headers in (("HEAD", {}), ("GET", {"Range": "bytes=0-0"})):
            try:
                with _request(url, method=method, headers=headers, timeout=timeout) as resp:
                    out["status"] = resp.status
                    out["method"] = method
                    out["content_type"] = resp.headers.get("Content-Type")
                    out["last_modified"] = resp.headers.get("Last-Modified")
                    out["etag"] = resp.headers.get("ETag")
                    cl = resp.headers.get("Content-Range") or resp.headers.get("Content-Length")
                    if cl and "/" in cl:  # Content-Range: bytes 0-0/TOTAL
                        cl = cl.rsplit("/", 1)[-1]
                    try:
                        out["content_length"] = int(cl) if cl else None
                    except ValueError:
                        out["content_length"] = None
                    out["reachable"] = 200 <= resp.status < 300
                    out["error"] = None
                    return out
            except urllib.error.HTTPError as exc:
                last_err = f"HTTP {exc.code}"
                if exc.code in (405, 501) and method == "HEAD":
                    continue  # fall through to Range GET
                if exc.code in (416, 429, 503) and attempt < RETRIES - 1:
                    break  # retry whole loop
                out["error"] = last_err
                out["status"] = exc.code
                return out
            except Exception as exc:  # noqa: BLE001 - network errors are data
                last_err = f"{type(exc).__name__}: {exc}"
                break
        time.sleep(1.5 * (attempt + 1))
    out["error"] = last_err
    return out


def http_get_bytes(url, timeout=60):
    """Full GET for SMALL metadata only (filelist.txt, API JSON, 1-nt efetch)."""
    last_err = None
    for attempt in range(RETRIES):
        try:
            with _request(url, timeout=timeout) as resp:
                return resp.read(), None
        except Exception as exc:  # noqa: BLE001
            last_err = f"{type(exc).__name__}: {exc}"
            time.sleep(1.5 * (attempt + 1))
    return None, last_err


def fetch_file(url, dest, expected_sha256=None, expected_size=None, timeout=120):
    """Stream-download with retries; assert frozen hash/size before accepting."""
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for attempt in range(RETRIES):
        try:
            h = hashlib.sha256()
            n = 0
            with _request(url, timeout=timeout) as resp, open(dest, "wb") as fh:
                for chunk in iter(lambda: resp.read(1 << 20), b""):
                    fh.write(chunk)
                    h.update(chunk)
                    n += len(chunk)
            digest = h.hexdigest()
            if expected_size is not None and n != expected_size:
                raise RuntimeError(f"size mismatch: got {n}, frozen {expected_size}")
            if expected_sha256 is not None and digest != expected_sha256:
                raise RuntimeError(f"sha256 mismatch: got {digest}, frozen {expected_sha256}")
            return {"path": str(dest), "bytes": n, "sha256": digest, "ok": True}
        except Exception as exc:  # noqa: BLE001
            last_err = f"{type(exc).__name__}: {exc}"
            time.sleep(2 * (attempt + 1))
    return {"path": str(dest), "ok": False, "error": last_err}


class Audit:
    def __init__(self):
        self.checks = []

    def check(self, name, ok, detail=""):
        self.checks.append({"name": name, "ok": bool(ok), "detail": str(detail)})
        return bool(ok)

    def eq(self, name, got, want):
        return self.check(name, got == want, f"got={got!r} want={want!r}")

    def close(self, name, got, want, tol):
        try:
            ok = abs(float(got) - float(want)) <= tol
        except (TypeError, ValueError):
            ok = False
        return self.check(name, ok, f"got={got!r} want={want!r} tol={tol}")

    def advisory(self, name, ok, detail=""):
        """Informational check: recorded with its true match state but never
        fails the audit (e.g. wrapping-sensitive FASTA file hashes)."""
        self.checks.append({"name": name, "ok": True, "advisory": True,
                            "matches": bool(ok), "detail": str(detail)})
        return bool(ok)

    @property
    def n_failed(self):
        return sum(1 for c in self.checks if not c["ok"])

    def result(self, **extra):
        out = {"n_checks": len(self.checks), "n_failed": self.n_failed,
               "pass": self.n_failed == 0, "checks": self.checks}
        out.update(extra)
        return out


def open_text(path):
    """Transparent .gz text reader."""
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, "rt", newline="")
    return open(path, "r", newline="")


def read_table(path):
    with open_text(path) as fh:
        head = fh.readline()
    delim = "\t" if "\t" in head else ","
    with open_text(path) as fh:
        return list(csv.DictReader(fh, delimiter=delim))


def geo_suppl_url(gse, filename):
    stub = gse[:-3] + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{gse}/suppl/{filename}"


def geo_filelist_url(gse):
    return geo_suppl_url(gse, "filelist.txt")


def geo_landing_url(gse):
    return f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}"


def mavedb_scores_url(urn):
    return (f"https://api.mavedb.org/api/v1/score-sets/{urn}/scores"
            "?limit=100000&drop_unused_hgvs_columns=false&drop_na_columns=false")


def mavedb_metadata_url(urn):
    return f"https://api.mavedb.org/api/v1/score-sets/{urn}"


def uniprot_fasta_url(acc):
    return f"https://rest.uniprot.org/uniprotkb/{acc}.fasta"


def check_geo_filelist(audit, gse, expected):
    """Assert expected supplementary names/sizes via GEO metadata.

    Primary source: suppl/filelist.txt (format:
    '#Archive/File\\tName\\tTime\\tSize\\tType', data rows 'File|Archive\\tname\\tdate\\ttime\\tsize\\ttype').
    filelist.txt may be absent (HTTP 404, e.g. GSE312720) or stale/incomplete
    (e.g. GSE324577 lists only 3 of 20+ files); in both cases fall back to the
    suppl/ directory index HTML, which is authoritative for names.
    """
    import re
    url = geo_filelist_url(gse)
    body, err = http_get_bytes(url)
    listed = {}
    filelist_ok = body is not None
    if filelist_ok:
        for line in body.decode("utf-8", "replace").splitlines():
            if line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) >= 5 and parts[0] in ("File", "Archive"):
                try:
                    listed[parts[1]] = int(parts[4])
                except ValueError:
                    listed[parts[1]] = None
    index_ok = False
    if not filelist_ok or any(name not in listed for name in expected):
        index_url = geo_suppl_url(gse, "")
        ibody, ierr = http_get_bytes(index_url)
        if ibody is not None:
            index_ok = True
            index_names = set(re.findall(r'href="([^"/]+)"', ibody.decode("utf-8", "replace")))
            audit.check(f"geo_suppl_index_reachable:{gse}", True,
                        f"index entries={len(index_names)}"
                        + ("" if filelist_ok else "; filelist.txt absent"))
            for name in expected:
                if name not in listed and name in index_names:
                    listed[name] = None
        else:
            audit.check(f"geo_suppl_index_reachable:{gse}", False, str(ierr))
    audit.check(f"geo_metadata_reachable:{gse}", filelist_ok or index_ok,
                f"filelist={'ok' if filelist_ok else err} index={'ok' if index_ok else 'n/a'}")
    for name, size in expected.items():
        audit.check(f"filelist_lists:{name}", name in listed,
                    f"entries={len(listed)}")
        if name in listed and size is not None and listed[name] is not None:
            audit.eq(f"filelist_size:{name}", listed[name], size)


def probe_all(audit, files, timeout=40):
    """dry-run core: probe every artifact URL; compare size when advertised."""
    rows = []
    for f in files:
        r = http_probe(f["url"], timeout=timeout)
        r["name"] = f["name"]
        r["expected_size"] = f.get("size_bytes")
        if r["reachable"] and f.get("size_bytes") is not None and r["content_length"] is not None:
            r["size_match"] = r["content_length"] == f["size_bytes"]
            audit.check(f"url_size_match:{f['name']}", r["size_match"],
                        f"advertised={r['content_length']} frozen={f['size_bytes']}")
        else:
            r["size_match"] = None
        audit.check(f"url_reachable:{f['name']}", r["reachable"],
                    r.get("error") or f"status={r['status']} method={r['method']}")
        rows.append(r)
    return rows


def build_argparser(description):
    p = argparse.ArgumentParser(description=description)
    p.add_argument("--mode", choices=["dry-run", "download", "audit-local"], default="dry-run",
                   help="dry-run (default): URL/metadata probes only, no file bodies; "
                        "download: fetch + hash + structural audit; "
                        "audit-local: hash + structural audit of an existing directory")
    p.add_argument("--dest", default=None, help="download destination directory")
    p.add_argument("--local", default=None, help="existing directory for --mode audit-local")
    p.add_argument("--out", default=None, help="write result JSON to this path (also printed)")
    p.add_argument("--timeout", type=int, default=40, help="per-request timeout seconds")
    return p


def emit(result, out_path=None):
    result["timestamp_utc"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    text = json.dumps(result, indent=1, ensure_ascii=False)
    if out_path:
        path = Path(out_path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text + "\n")
    print(text)
    return 0 if result.get("pass", False) else 1


def dispatch(surface, args, dry_run, download, audit_local):
    if args.mode == "dry-run":
        result = dry_run(args)
    elif args.mode == "download":
        if not args.dest:
            print("--dest is required for --mode download", file=sys.stderr)
            return 2
        result = download(args)
    else:
        if not args.local:
            print("--local is required for --mode audit-local", file=sys.stderr)
            return 2
        result = audit_local(args)
    result["surface"] = surface
    result["mode"] = args.mode
    return emit(result, args.out)
