#!/usr/bin/env python3
"""Audit ICML 2027 release gates locally and emit a verifiable receipt.

Checks manifest receipt/archive/backup SHA256s, receipt-internal PDF hashes,
anonymous-bundle identity leakage (including nested archives), gate-command
script interfaces, readiness-score consistency and environment-freeze links.
With --sanitize-anonymous, replaces the cluster tenant prefix in the anonymous
bundle with the documented <CLUSTER_ROOT> placeholder before auditing.
"""
import argparse
import ast
import hashlib
import io
import json
import re
import subprocess
import zipfile
from datetime import datetime, timezone
from pathlib import Path

IDENTITY_TOKENS = [
    b"liucunyu", b"cunyuliu", b"cunyu-liu", b"tylcy", b"houlab", b"1788502323",
    b"/users/", b"zhejiang", "浙江大学".encode("utf-8"), b"zdlg6y",
]
EMAIL_RE = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")
TEXT_SUFFIXES = {".py", ".md", ".tsv", ".json", ".txt", ".sh", ".tex", ".bib",
                 ".csv", ".yaml", ".yml", ".svg", ".sty"}
TENANT_PREFIX = b"/teams/HoulabData_1788502323/USER/ProxyFunctionGap"
PLACEHOLDER = b"<CLUSTER_ROOT>"
SANITIZE_RULES = [
    (TENANT_PREFIX, PLACEHOLDER),
    (b"-ZDLg6Y", b"-<CLUSTER_HOST>"),
]


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def parse_receipt_table(manifest_text, section):
    body = manifest_text.split(f"## {section}", 1)[1].split("\n## ", 1)[0]
    rows = []
    for line in body.splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) >= 2 and cells[0].startswith("`"):
            path = cells[0].strip("`")
            sha = cells[-1].strip("`")
            if re.fullmatch(r"[0-9a-f]{64}", sha):
                rows.append((path, sha))
    return rows


def scan_archive(data, label):
    hits = {}
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        names = archive.namelist()
        for name in names:
            if name.endswith("/"):
                continue
            payload = archive.read(name)
            lowered = payload.lower()
            for token in IDENTITY_TOKENS:
                if token in lowered:
                    hits.setdefault(token.decode("utf-8", "ignore"), []).append(f"{label}:{name}")
            if any(name.endswith(s) for s in TEXT_SUFFIXES):
                text = payload.decode("utf-8", errors="ignore")
                for match in EMAIL_RE.finditer(text):
                    hits.setdefault("email", []).append(f"{label}:{name}:{match.group(0)}")
            if name.endswith(".zip"):
                for key, value in scan_archive(payload, f"{label}:{name}").items():
                    hits.setdefault(key, []).extend(value)
    return hits


def sanitize_anonymous(zip_path):
    with zipfile.ZipFile(zip_path) as archive:
        entries = [(info, archive.read(info.filename)) for info in archive.infolist()]
    replaced = 0
    temporary = zip_path.with_suffix(".zip.tmp")
    with zipfile.ZipFile(temporary, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as out:
        for info, payload in entries:
            for source, target in SANITIZE_RULES:
                count = payload.count(source)
                if count:
                    payload = payload.replace(source, target)
                    replaced += count
            out.writestr(info, payload)
    temporary.replace(zip_path)
    return replaced


def check_hashes(root, rows, base=""):
    results = []
    for rel, expected in rows:
        path = root / base / rel
        location = "repo"
        if not path.is_file():
            path = root.parent / base / rel
            location = "project_root"
        actual = sha256_file(path) if path.is_file() else None
        results.append({"path": rel, "resolved_at": location, "expected": expected,
                        "actual": actual, "passed": actual == expected})
    return {"passed": all(r["passed"] for r in results), "files": results}


def check_gate_interfaces(root, manifest_text):
    body = manifest_text.split("## Final submission gates", 1)[1].split("\n## ", 1)[0]
    results = []
    for line in body.splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) < 3 or not cells[0] or cells[0].startswith("---") or cells[0] == "Gate":
            continue
        command = cells[2]
        for segment in re.split(r"[;；]", command):
            scripts = re.findall(r"([A-Za-z0-9_]+\.py)", segment)
            if not scripts:
                continue
            script_name = scripts[0]
            script = root / "code_rareseq" / script_name
            entry = {"gate": cells[0], "script": f"code_rareseq/{script_name}"}
            if not script.is_file():
                entry.update(passed=False, error="script missing")
                results.append(entry)
                continue
            source = script.read_text()
            defined = set(re.findall(r'add_argument\("(--[A-Za-z0-9-]+)"', source))
            required = {m.group(1) for m in re.finditer(
                r'add_argument\("(--[A-Za-z0-9-]+)"[^)]*required=True', source)}
            used = set(re.findall(r"(--[A-Za-z0-9-]+)", segment))
            entry["unknown_flags"] = sorted(used - defined)
            entry["missing_required_flags"] = sorted(required - used)
            entry["passed"] = not entry["unknown_flags"] and not entry["missing_required_flags"]
            results.append(entry)
    return {"passed": all(r["passed"] for r in results), "commands": results}


def check_scores(root, reference):
    docs = ["README.md", "ICML_2027_READINESS_REPORT.md", "RELEASE_MANIFEST_2026-12-05.md",
            "项目信息卡_2026-12-05.md", "周报/W10_2026-12-05.md"]
    results = []
    declared = re.compile(r"(?:[Rr]eadiness score|适配评分|综合评分)[：:][\s*]*(\d+)\s*/\s*100")
    for rel in docs:
        text = (root / rel).read_text()
        current = declared.findall(text)
        results.append({"path": rel, "current_scores": sorted(set(current)),
                        "passed": bool(current) and set(current) == {reference}})
    return {"passed": all(r["passed"] for r in results), "reference_score": reference, "docs": results}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--sanitize-anonymous", action="store_true",
                        help="replace the cluster tenant prefix in the anonymous bundle before auditing")
    args = parser.parse_args()
    root = args.repo_root.resolve()
    manifest_path = root / "RELEASE_MANIFEST_2026-12-05.md"
    anonymous = root / "manuscript/icml2027_anonymous_code.zip"

    sanitize_replacements = None
    if args.sanitize_anonymous:
        sanitize_replacements = sanitize_anonymous(anonymous)

    manifest_text = manifest_path.read_text()
    checks = {}
    checks["manifest_receipts"] = check_hashes(root, parse_receipt_table(manifest_text, "Validation receipts"))
    backup_base = re.search(r"Location：`([^`]+)`", manifest_text).group(1)
    checks["weight_backups"] = check_hashes(root, parse_receipt_table(manifest_text, "Weight backups"), backup_base)
    archive_rows = re.findall(r"`(manuscript/[^`]+\.zip)`（SHA256 `([0-9a-f]{64})`）", manifest_text)
    checks["release_archives"] = check_hashes(root, archive_rows)

    pdf_checks = []
    for receipt_rel, pdf_rel in [
        ("manuscript/icml2027_prototype_validation.json", "manuscript/icml2027_prototype.pdf"),
        ("manuscript/preprint_draft_v15_layout_validation.json", "manuscript/preprint_draft_v15_directionA.pdf"),
    ]:
        receipt = json.loads((root / receipt_rel).read_text())
        actual = sha256_file(root / pdf_rel)
        pdf_checks.append({"receipt": receipt_rel, "pdf": pdf_rel,
                           "expected": receipt["sha256"], "actual": actual,
                           "passed": receipt["sha256"] == actual})
    checks["receipt_pdf_hashes"] = {"passed": all(r["passed"] for r in pdf_checks), "files": pdf_checks}

    identity_hits = scan_archive(anonymous.read_bytes(), "icml2027_anonymous_code.zip")
    with zipfile.ZipFile(anonymous) as archive:
        names = archive.namelist()
        py_errors = []
        for name in names:
            if name.endswith(".py"):
                try:
                    ast.parse(archive.read(name).decode("utf-8"))
                except SyntaxError as exc:
                    py_errors.append({"file": name, "error": str(exc)})
    checks["anonymous_identity_scan"] = {
        "passed": not identity_hits,
        "hits": identity_hits,
        "entries_including_dirs": len(names),
        "files": len([n for n in names if not n.endswith("/")]),
        "python_syntax_errors": py_errors,
    }
    checks["anonymous_python_syntax"] = {"passed": not py_errors, "errors": py_errors}
    checks["gate_command_interfaces"] = check_gate_interfaces(root, manifest_text)
    reference_score = re.search(r"Readiness score[：:]\s*(\d+)\s*/\s*100", manifest_text).group(1)
    checks["readiness_score_consistency"] = check_scores(root, reference_score)

    freeze_rel = "实验日志/environment_llr_env_freeze.txt"
    freeze_path = root / freeze_rel
    checks["environment_freeze"] = {
        "passed": freeze_path.is_file(),
        "path": freeze_rel,
        "sha256": sha256_file(freeze_path) if freeze_path.is_file() else None,
    }

    head = subprocess.run(["git", "-C", str(root), "rev-parse", "HEAD"],
                          capture_output=True, text=True).stdout.strip()
    receipt = {
        "status": "passed" if all(c["passed"] for c in checks.values()) else "failed",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "repo_head": head,
        "audit_script_sha256": sha256_file(Path(__file__).resolve()),
        "sanitize_replacements": sanitize_replacements,
        "anonymous_bundle_sha256": sha256_file(anonymous),
        "checks": checks,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(receipt, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps({"status": receipt["status"],
                      "failed_checks": [k for k, c in checks.items() if not c["passed"]],
                      "sanitize_replacements": sanitize_replacements,
                      "anonymous_bundle_sha256": receipt["anonymous_bundle_sha256"],
                      "out": str(args.out)}, indent=2, ensure_ascii=False))
    if receipt["status"] != "passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()