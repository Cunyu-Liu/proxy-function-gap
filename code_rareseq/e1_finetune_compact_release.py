#!/usr/bin/env python3
"""Package verified fine-tuning runs without checkpoints or cluster paths.

Staged text copies (JSON/TSV/...) are sanitized before hashing: cluster root,
code root and host identifiers are replaced with placeholders and replacement
counts are recorded in MANIFEST.json and the stdout report. Gzip members are
decompressed, sanitized as text and recompressed (mtime=0) only when changed,
so clean archives stay byte-identical and gz integrity is preserved. After the
zip is written every member (gz decompressed) is scanned for tenant, username
and host tokens; any hit aborts the release. Source run files are never
modified.
"""

import argparse
import gzip
import hashlib
import io
import json
import shutil
import tempfile
import zipfile
import zlib
from pathlib import Path

FILES = [
    "finetune_config.json",
    "finetune_eval_config.json",
    "finetune_validation_results.tsv",
    "finetune_results.tsv",
    "finetune_test_predictions.tsv.gz",
    "split_audit.tsv",
    "release_verification.json",
    "pre_retention_verification.json",
]

SANITIZATIONS = [
    ("/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap", "<CLUSTER_ROOT>"),
    ("/home/ProxyFunctionGap", "<CODE_ROOT>"),
    ("ZDLg6Y", "<CLUSTER_HOST>"),
]
FORBIDDEN_TOKENS = ["HoulabData_1788502323", "liucunyu", "ZDLg6Y"]
TEXT_SUFFIXES = {".json", ".tsv", ".txt", ".csv", ".md", ".yaml", ".yml", ".log"}


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sanitize_text(text, counts):
    for source, target in SANITIZATIONS:
        found = text.count(source)
        if found:
            counts[target] = counts.get(target, 0) + found
            text = text.replace(source, target)
    return text


def assert_clean_bytes(payload, label):
    hits = [token for token in FORBIDDEN_TOKENS if token.encode("utf-8") in payload]
    if hits:
        raise ValueError("sensitive content in %s: %s" % (label, ", ".join(hits)))


def decompress_or_raw(payload):
    """Valid gzip is decompressed; anything else is scanned as raw bytes."""
    try:
        return gzip.decompress(payload)
    except (OSError, EOFError, zlib.error):
        return payload


def sanitize_file(path, counts):
    """Sanitize a staged copy in place; returns True when bytes changed."""
    if path.suffix == ".gz":
        raw = path.read_bytes()
        try:
            payload = gzip.decompress(raw)
        except (OSError, EOFError, zlib.error):
            assert_clean_bytes(raw, str(path))
            return False
        try:
            text = payload.decode("utf-8")
        except UnicodeDecodeError:
            assert_clean_bytes(payload, str(path))
            return False
        sanitized = sanitize_text(text, counts)
        if sanitized == text:
            return False
        buffer = io.BytesIO()
        with gzip.GzipFile(filename="", mode="wb", fileobj=buffer, mtime=0) as handle:
            handle.write(sanitized.encode("utf-8"))
        rewritten = buffer.getvalue()
        if gzip.decompress(rewritten) != sanitized.encode("utf-8"):
            raise ValueError("gz roundtrip failed: " + str(path))
        path.write_bytes(rewritten)
        return True
    if path.suffix in TEXT_SUFFIXES:
        text = path.read_text(encoding="utf-8")
        sanitized = sanitize_text(text, counts)
        if sanitized == text:
            return False
        path.write_text(sanitized, encoding="utf-8")
        return True
    assert_clean_bytes(path.read_bytes(), str(path))
    return False


def scan_archive(zip_path):
    """Post-package scan: every member (gz decompressed) must be token-free."""
    with zipfile.ZipFile(zip_path) as archive:
        for name in archive.namelist():
            if name.endswith("/"):
                continue
            payload = archive.read(name)
            if name.endswith(".gz"):
                payload = decompress_or_raw(payload)
            assert_clean_bytes(payload, name)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--verification", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    report = json.loads(args.verification.read_text())
    if report.get("status") != "passed" or not report.get("require_eval"):
        raise ValueError("A passed evaluation verification report is required")
    runs = [Path(row["run"]) for row in report["runs"] if row.get("eval_passed")]
    if not runs:
        raise ValueError("No verified runs to package")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    manifest = {"status": "passed", "require_eval": True, "runs": []}
    counts, modified = {}, []
    with tempfile.TemporaryDirectory(prefix=".finetune_release_", dir=args.out.parent) as temporary:
        root = Path(temporary)
        for run in runs:
            if not run.is_dir():
                raise FileNotFoundError(run)
            destination = root / run.name
            destination.mkdir(parents=True)
            entry = {"run": run.name, "files": []}
            for name in FILES:
                source = run / name
                if not source.is_file():
                    if name in {"release_verification.json", "pre_retention_verification.json"}:
                        continue
                    raise FileNotFoundError(source)
                target = destination / name
                shutil.copy2(source, target)
                if sanitize_file(target, counts):
                    modified.append(str(target.relative_to(root)))
                entry["files"].append({"path": name, "bytes": target.stat().st_size, "sha256": sha256(target)})
            manifest["runs"].append(entry)
        manifest["sanitization"] = {
            "replacements": counts,
            "total_replacements": sum(counts.values()),
            "files_modified": sorted(modified),
        }
        (root / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")
        checksums = []
        for path in sorted(root.rglob("*")):
            if path.is_file() and path.name != "SHA256SUMS":
                checksums.append(f"{sha256(path)}  {path.relative_to(root)}")
        (root / "SHA256SUMS").write_text("\n".join(checksums) + "\n")
        with zipfile.ZipFile(args.out, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
            for path in sorted(root.rglob("*")):
                if path.is_file():
                    archive.write(path, path.relative_to(root))
    scan_archive(args.out)
    print(json.dumps({"status": "passed", "runs": len(runs), "out": str(args.out),
                      "bytes": args.out.stat().st_size,
                      "sanitization": manifest["sanitization"],
                      "post_package_scan": "passed"}, indent=2))


if __name__ == "__main__":
    main()
