"""Build a scanned, anonymized code release from a staged source tree."""
import argparse
import hashlib
import json
import re
import shutil
import zipfile
from pathlib import Path

TEXT_SUFFIXES = {".py", ".md", ".txt", ".json", ".yaml", ".yml", ".toml", ".ini", ".cfg", ".sh"}
REPLACEMENTS = {
    "/Users/liucunyu/Documents/课题idea 数据 结论/浙江大学/proxy-function gap": "$PROJECT_ROOT",
    "/home/proxy-function-gap-": "$PROJECT_ROOT/archive/",
    "/home/proxy-function-gap": "$PROJECT_ROOT",
    "/teams/HoulabData_1788502323/liucunyu/proxy_function_gap": "$DATA_ROOT",
    "/teams/": "$DATA_ROOT/",
    "HoulabData_1788502323": "DATA_ROOT",
    "github.com/Cunyu-Liu/proxy-function-gap": "github.com/anonymous/proxy-function-gap",
    "root@px2-jcy.matpool.com": "user@data-host.invalid",
    "px2-jcy.matpool.com": "data-host.invalid",
    "px2-jcy": "data-host",
    "paper23-gates-v1": "anonymous-release",
    "Cunyu-Liu": "anonymous",
    "Cunyu Liu": "Anonymous Author",
    "liucunyu": "anonymous",
}
FORBIDDEN = ("liucunyu", "Cunyu", "HoulabData", "matpool", "px2-jcy", "/home/proxy-function-gap", "/teams/", "root@")
EMAIL_RE = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    release = args.output / "proxy_function_gap_anonymous"
    if release.exists():
        shutil.rmtree(release)
    shutil.copytree(args.source, release, ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache", "*.pyc", "*.egg-info"))

    changed = 0
    for path in release.rglob("*"):
        if not path.is_file() or path.suffix.lower() not in TEXT_SUFFIXES:
            continue
        text = path.read_text(errors="ignore")
        original = text
        for old, new in REPLACEMENTS.items():
            if old in text:
                changed += text.count(old)
                text = text.replace(old, new)
        if text != original:
            path.write_text(text)

    violations = []
    for path in release.rglob("*"):
        if not path.is_file() or path.suffix.lower() not in TEXT_SUFFIXES:
            continue
        text = path.read_text(errors="ignore")
        for token in FORBIDDEN:
            if token in text:
                violations.append((str(path.relative_to(release)), token))
        for email in EMAIL_RE.findall(text):
            violations.append((str(path.relative_to(release)), f"email:{email}"))
    if violations:
        raise SystemExit(f"anonymization violations: {violations[:20]}")

    readme = release / "ANONYMOUS_README.md"
    readme.write_text("""# Anonymous reproduction package

This package contains code, tests, benchmark manifests, protocols and summaries for the proxy–function-gap reliability study. Raw data, model weights, checkpoints, logs and large draw records are not redistributed.

## Environment

```bash
python -m pip install -e .
export PYTHONPATH=src:checks:gate0
python -m pytest -q
```

Tests that require CUDA must run on a GPU host; tests that verify git ancestry require the original git repository and are expected to fail in this anonymized, git-free archive.

## Data

Public data access and audit scripts are in `scripts/data_download/`. Set `DATA_ROOT` to a directory containing the frozen score archives described in `DATA_AVAILABILITY.md` and the benchmark protocols.

## Reproduce the gate-head benchmark

```bash
export DATA_ROOT=/path/to/frozen/scores
export OUTPUT_ROOT=/path/to/output

python scripts/gate_cross_task/stability_gate.py \
  --input "$DATA_ROOT/parkin_scores.npz" \
  --output "$OUTPUT_ROOT/parkin"

python scripts/gate_cross_task/stability_gate_validate.py \
  --input-dir "$DATA_ROOT/esm_scores" \
  --output "$OUTPUT_ROOT/r12b"
```

Expected input arrays are documented in the scripts and protocols. The package intentionally contains no credentials, internal paths or non-public data.
""")

    files = []
    for path in sorted(release.rglob("*")):
        if path.is_file():
            files.append({
                "path": str(path.relative_to(release)),
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            })
    manifest = {
        "anonymized": True,
        "replacement_count": changed,
        "forbidden_scan": "pass",
        "file_count": len(files),
        "total_bytes": sum(x["bytes"] for x in files),
        "files": files,
    }
    (release / "ANONYMIZATION_MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")
    zip_path = args.output / "proxy_function_gap_anonymous_20261205.zip"
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zf:
        for path in sorted(release.rglob("*")):
            if path.is_file():
                zf.write(path, path.relative_to(args.output))
    print(json.dumps({"zip": str(zip_path), "files": len(files), "bytes": zip_path.stat().st_size, "replacements": changed}, indent=2))


if __name__ == "__main__":
    main()
