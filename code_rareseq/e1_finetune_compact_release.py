#!/usr/bin/env python3
"""Package verified fine-tuning runs without checkpoints or cluster paths."""

import argparse
import hashlib
import json
import shutil
import tempfile
import zipfile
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


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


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
                entry["files"].append({"path": name, "bytes": target.stat().st_size, "sha256": sha256(target)})
            manifest["runs"].append(entry)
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
    print(json.dumps({"status": "passed", "runs": len(runs), "out": str(args.out), "bytes": args.out.stat().st_size}, indent=2))


if __name__ == "__main__":
    main()
