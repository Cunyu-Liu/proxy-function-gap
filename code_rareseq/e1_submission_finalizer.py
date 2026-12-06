#!/usr/bin/env python3
"""Gate, build, verify and promote the final ICML 2027 anonymous submission bundle.

Read-only hard gate: the final LoRA release is admitted only when, under
``E1_强基线/results/e1_rnafm_finetune_strict3train_p20``, the compact-release
receipt reports ``status=passed`` with ``gate.n_runs == 10`` and the full
ten-run coverage contract, the verification report is a passed ``--require-eval``
report covering the same ten runs with every train/eval check passed, and
``continuation_compact_release.zip`` exists with SHA256 equal to the receipt's
``archive_sha256``. When gated in, the script builds a temporary anonymous
bundle (which auto-includes ``results/e1_final_release/``), independently verifies
identity and MANIFEST, atomically promotes it to ``manuscript``, atomically
refreshes the anonymous SHA and the release-gate receipt hash in
``RELEASE_MANIFEST``, runs the release gate audit, and writes
``submission_finalizer_receipt.json``. A failing gate audit rolls the promotion
and manifest edit back. The receipt file is written only on a successful apply;
dry-run, blocked and failed outcomes are printed to stdout only and leave every
file untouched. The readiness score is never modified and no git commit is made.
"""
import argparse
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import icml2027_anonymous_bundle as bundle
import e1_continuation_finalizer as contfin

MANIFEST_REL = "RELEASE_MANIFEST_2026-12-05.md"
DEFAULT_RECEIPT_REL = "manuscript/submission_finalizer_receipt.json"
EXPECTED_COVERAGE = contfin.EXPECTED_COVERAGE
CONT_RECEIPT_REL = bundle.FINAL_RELEASE_DIR + "/" + contfin.RECEIPT_NAME
CONT_VERIFICATION_REL = bundle.FINAL_RELEASE_DIR + "/" + contfin.VERIFICATION_NAME
CONT_ARCHIVE_REL = bundle.FINAL_RELEASE_DIR + "/" + contfin.ARCHIVE_NAME
ANON_LINE_RE = re.compile(
    r"(Anonymous code bundle：`manuscript/icml2027_anonymous_code\.zip`（)\d+"
    r"( 个条目/)\d+( 个文件；SHA256 `)[0-9a-f]{64}(`）)")
GATE_SENTENCE_RE = re.compile(r"Release-gate audit receipt:.*?in the table above\.", re.S)
READINESS_RE = re.compile(r"Readiness score[：:]\s*(\d+)\s*/\s*100")


def sha256_file(path):
    return bundle.sha256_file(path)


def _load_json(path):
    path = Path(path)
    if not path.is_file():
        return None, "missing"
    try:
        return json.loads(path.read_text(encoding="utf-8")), None
    except (json.JSONDecodeError, UnicodeDecodeError, OSError) as exc:
        return None, f"unreadable: {exc}"


def _coverage_set(rows):
    coverage = set()
    bad = False
    for row in rows or []:
        try:
            coverage.add((row[0], int(row[1]), int(row[2])))
        except (TypeError, ValueError, IndexError):
            bad = True
    return coverage, bad


def check_continuation_receipt(repo_root):
    entry = {"path": CONT_RECEIPT_REL, "exists": False, "status": None, "reasons": []}
    receipt, error = _load_json(Path(repo_root) / CONT_RECEIPT_REL)
    if error:
        entry["reasons"].append(error)
        entry["passed"] = False
        return entry
    entry["exists"] = True
    entry["status"] = receipt.get("status")
    if entry["status"] != "passed":
        entry["reasons"].append("status_not_passed")
    gate = receipt.get("gate") or {}
    coverage, bad = _coverage_set(gate.get("coverage"))
    if bad:
        entry["reasons"].append("bad_coverage_row")
    if coverage != EXPECTED_COVERAGE:
        entry["reasons"].append("coverage_mismatch")
    if gate.get("n_runs") != len(EXPECTED_COVERAGE):
        entry["reasons"].append("n_runs_not_ten")
    entry["coverage"] = sorted(coverage)
    entry["n_runs"] = gate.get("n_runs")
    entry["passed"] = not entry["reasons"]
    return entry


def check_continuation_verification(repo_root):
    entry = {"path": CONT_VERIFICATION_REL, "exists": False, "status": None, "reasons": []}
    report, error = _load_json(Path(repo_root) / CONT_VERIFICATION_REL)
    if error:
        entry["reasons"].append(error)
        entry["passed"] = False
        return entry
    entry["exists"] = True
    entry["status"] = report.get("status")
    if entry["status"] != "passed":
        entry["reasons"].append("status_not_passed")
    if report.get("require_eval") is not True:
        entry["reasons"].append("require_eval_not_set")
    rows = report.get("runs") or []
    if not rows:
        entry["reasons"].append("no_runs")
    coverage = set()
    for row in rows:
        if row.get("train_passed") is not True or row.get("eval_passed") is not True:
            entry["reasons"].append("run_not_passed:" + str(row.get("run")))
        try:
            coverage.add((row["mode"], int(row["fold"]), int(row["seed"])))
        except (KeyError, TypeError, ValueError):
            entry["reasons"].append("bad_run_row:" + str(row.get("run")))
    if rows and coverage != EXPECTED_COVERAGE:
        entry["reasons"].append("coverage_mismatch")
    entry["coverage"] = sorted(coverage)
    entry["n_runs"] = len(rows)
    entry["passed"] = not entry["reasons"]
    return entry


def check_continuation_archive(repo_root):
    entry = {"path": CONT_ARCHIVE_REL, "exists": False, "sha256": None,
             "expected_sha256": None, "reasons": []}
    receipt, error = _load_json(Path(repo_root) / CONT_RECEIPT_REL)
    if error:
        entry["reasons"].append("receipt_" + error)
    else:
        entry["expected_sha256"] = receipt.get("archive_sha256")
        if not entry["expected_sha256"]:
            entry["reasons"].append("receipt_archive_sha256_missing")
    path = Path(repo_root) / CONT_ARCHIVE_REL
    if not path.is_file():
        entry["reasons"].append("archive_missing")
    else:
        entry["exists"] = True
        entry["sha256"] = sha256_file(path)
        if entry["expected_sha256"] and entry["sha256"] != entry["expected_sha256"]:
            entry["reasons"].append("archive_sha256_mismatch")
    entry["passed"] = not entry["reasons"]
    return entry


def check_final_release_gate(repo_root):
    details = []
    for bundle_rel, repo_rel in bundle.FINAL_RELEASE_SOURCES:
        if repo_rel.endswith(contfin.RECEIPT_NAME):
            entry = check_continuation_receipt(repo_root)
        else:
            entry = check_continuation_verification(repo_root)
        entry = dict(entry, source=repo_rel, bundle=bundle_rel)
        details.append(entry)
    archive = check_continuation_archive(repo_root)
    passed = all(entry["passed"] for entry in details) and archive["passed"]
    return {"passed": passed, "files": details, "archive": archive}


def verify_bundle(zip_path, build_receipt):
    data = Path(zip_path).read_bytes()
    hits = bundle.scan_archive(data, Path(zip_path).name)
    prefix = bundle.BUNDLE_ROOT + "/results/"
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        names = archive.namelist()
        manifest = archive.read(bundle.BUNDLE_ROOT + "/results/MANIFEST.sha256").decode("utf-8")
        mismatches = []
        listed = set()
        for line in manifest.splitlines():
            sha, rel = line.split("  ./")
            listed.add(rel)
            if bundle.sha256_bytes(archive.read(prefix + rel)) != sha:
                mismatches.append(rel)
        present = {n[len(prefix):] for n in names if n.startswith(prefix) and not n.endswith("/")}
        coverage_ok = listed == (present - {"MANIFEST.sha256"})
    identity_passed = not hits and build_receipt.get("identity_scan", {}).get("passed", False)
    problems = build_receipt.get("archive_problems", [])
    py_errors = build_receipt.get("python_syntax_errors", [])
    passed = identity_passed and not mismatches and coverage_ok and not problems and not py_errors
    return {"passed": passed, "identity_passed": identity_passed, "identity_hits": hits,
            "manifest_entries": len(listed), "manifest_mismatches": mismatches,
            "manifest_coverage_ok": coverage_ok, "archive_problems": problems,
            "python_syntax_errors": py_errors}


def update_anonymous_sha(text, entries, files, sha):
    new, count = ANON_LINE_RE.subn(
        lambda m: f"{m.group(1)}{entries}{m.group(2)}{files}{m.group(3)}{sha}{m.group(4)}", text)
    if count != 1:
        raise ValueError(f"anonymous bundle line matched {count} times (expected 1)")
    return new


def update_gate_receipt_sentence(text, gate_rel, gate_sha):
    sentence = (f"Release-gate audit receipt: `{gate_rel}` (SHA256 `{gate_sha}`), generated by "
                f"`python3 code_rareseq/icml2027_release_gate_audit.py --out {gate_rel}`. "
                f"It is intentionally not self-hashed in the table above.")
    new, count = GATE_SENTENCE_RE.subn(lambda m: sentence, text)
    if count != 1:
        raise ValueError(f"gate receipt sentence matched {count} times (expected 1)")
    return new


class PromotionError(RuntimeError):
    def __init__(self, message, recovered=False):
        super().__init__(message)
        self.recovered = recovered


def promote_bundle(zip_path, repo_root):
    target = Path(repo_root) / bundle.FROZEN_MANUSCRIPT_ZIP
    target.parent.mkdir(parents=True, exist_ok=True)
    previous_sha = sha256_file(target) if target.exists() else None
    backup = str(target) + ".prev" if target.exists() else None
    temporary = str(target) + ".tmp"
    replaced = False
    try:
        if backup:
            shutil.copy2(target, backup)
        shutil.copy2(zip_path, temporary)
        os.replace(temporary, target)
        replaced = True
        new_sha = sha256_file(target)
    except Exception as exc:
        if os.path.exists(temporary):
            os.remove(temporary)
        if backup and os.path.exists(backup):
            if replaced:
                shutil.copy2(backup, target)
            os.remove(backup)
        raise PromotionError(str(exc), recovered=replaced) from exc
    return {"target": str(target), "sha256": new_sha,
            "previous_sha256": previous_sha, "backup": backup}


def _cleanup_gate_receipt(gate_out, preexisted, gate_backup):
    if gate_out is None:
        return
    gate_out = Path(gate_out)
    if preexisted:
        if gate_backup and os.path.exists(gate_backup):
            shutil.copy2(gate_backup, gate_out)
            os.remove(gate_backup)
    elif gate_out.exists():
        os.remove(gate_out)


def run_gate_audit(repo_root, out_path):
    script = Path(repo_root) / "code_rareseq" / "icml2027_release_gate_audit.py"
    proc = subprocess.run([sys.executable, str(script), "--repo-root", str(repo_root),
                           "--out", str(out_path)], capture_output=True, text=True)
    result = {"returncode": proc.returncode, "receipt_path": str(out_path),
              "stdout": proc.stdout.strip()[:2000], "stderr": proc.stderr.strip()[:2000]}
    if Path(out_path).is_file():
        try:
            receipt = json.loads(Path(out_path).read_text(encoding="utf-8"))
            result["status"] = receipt.get("status")
            result["failed_checks"] = [k for k, c in receipt.get("checks", {}).items()
                                       if not c.get("passed")]
        except (json.JSONDecodeError, OSError) as exc:
            result["status"] = "unreadable"
            result["error"] = str(exc)
    else:
        result["status"] = "missing"
    result["passed"] = result.get("status") == "passed" and proc.returncode == 0
    return result


def _rollback(promotion, manifest_backup, manifest_path):
    if promotion and promotion.get("backup") and os.path.exists(promotion["backup"]):
        shutil.copy2(promotion["backup"], promotion["target"])
        os.remove(promotion["backup"])
    if manifest_backup and os.path.exists(manifest_backup):
        contfin.write_atomic(manifest_path, Path(manifest_backup).read_bytes())
        os.remove(manifest_backup)


def _write_receipt(out_path, receipt):
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(receipt, indent=2, ensure_ascii=False) + "\n")
    return receipt


def finalize(repo_root, source_root, out_path=None, dry_run=False):
    repo_root = Path(repo_root).resolve()
    source_root = Path(source_root).resolve()
    if out_path is None:
        out_path = repo_root / DEFAULT_RECEIPT_REL
    out_path = Path(out_path).resolve()
    manifest_path = repo_root / MANIFEST_REL
    head = subprocess.run(["git", "-C", str(repo_root), "rev-parse", "HEAD"],
                          capture_output=True, text=True)
    receipt = {
        "status": "blocked",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "repo_root": str(repo_root),
        "source_root": str(source_root),
        "repo_head": head.stdout.strip() if head.returncode == 0 else None,
        "finalizer_script_sha256": sha256_file(Path(__file__).resolve()),
        "readiness_score_modified": False,
        "git_commit": False,
        "rolled_back": False,
        "gate_check": check_final_release_gate(repo_root),
    }
    if not receipt["gate_check"]["passed"]:
        return receipt

    manifest_orig = manifest_path.read_text(encoding="utf-8")
    readiness_before = READINESS_RE.findall(manifest_orig)
    tmpdir = tempfile.mkdtemp(prefix="e1_submission_")
    promotion = None
    manifest_backup = None
    gate_out = None
    gate_preexisted = False
    gate_backup = None
    try:
        temp_zip = Path(tmpdir) / "icml2027_anonymous_code.zip"
        build_receipt = bundle.build_bundle(repo_root, source_root, temp_zip)
        receipt["temp_bundle"] = {
            "path": str(temp_zip), "status": build_receipt["status"],
            "sha256": build_receipt["output_sha256"], "files": build_receipt["files"],
            "entries_including_dirs": build_receipt["entries_including_dirs"],
            "final_release_included": build_receipt["final_release_included"],
        }
        verification = verify_bundle(temp_zip, build_receipt)
        receipt["verification"] = verification
        if build_receipt["status"] != "passed" or not verification["passed"]:
            receipt["status"] = "failed"
            return receipt
        if dry_run:
            receipt["status"] = "dry_run_passed"
            return receipt

        new_manifest = update_anonymous_sha(
            manifest_orig, build_receipt["entries_including_dirs"],
            build_receipt["files"], build_receipt["output_sha256"])
        manifest_backup = str(manifest_path) + ".prev"
        shutil.copy2(manifest_path, manifest_backup)
        promotion = promote_bundle(temp_zip, repo_root)
        receipt["promotion"] = promotion
        contfin.write_atomic(manifest_path, new_manifest.encode("utf-8"))
        receipt["manifest_update"] = {
            "path": str(manifest_path), "anonymous_sha_old": promotion["previous_sha256"],
            "anonymous_sha_new": build_receipt["output_sha256"],
            "entries": build_receipt["entries_including_dirs"], "files": build_receipt["files"],
            "backup": manifest_backup,
        }

        gate_name = f"release_gate_audit_{datetime.now(timezone.utc).strftime('%Y-%m-%d')}.json"
        gate_rel = f"manuscript/{gate_name}"
        gate_out = repo_root / gate_rel
        gate_preexisted = gate_out.is_file()
        if gate_preexisted:
            gate_backup = str(gate_out) + ".prev"
            shutil.copy2(gate_out, gate_backup)
        gate_result = run_gate_audit(repo_root, gate_out)
        receipt["gate_audit"] = gate_result
        if gate_out.is_file():
            gate_sha = sha256_file(gate_out)
            updated = update_gate_receipt_sentence(
                manifest_path.read_text(encoding="utf-8"), gate_rel, gate_sha)
            contfin.write_atomic(manifest_path, updated.encode("utf-8"))
            receipt["manifest_update"]["gate_receipt_path"] = gate_rel
            receipt["manifest_update"]["gate_receipt_sha256"] = gate_sha

        readiness_after = READINESS_RE.findall(manifest_path.read_text(encoding="utf-8"))
        receipt["readiness_score_modified"] = readiness_before != readiness_after
        if not gate_result["passed"] or receipt["readiness_score_modified"]:
            _rollback(promotion, manifest_backup, manifest_path)
            _cleanup_gate_receipt(gate_out, gate_preexisted, gate_backup)
            receipt["rolled_back"] = True
            receipt["status"] = "failed"
            return receipt

        if promotion.get("backup") and os.path.exists(promotion["backup"]):
            os.remove(promotion["backup"])
        if os.path.exists(manifest_backup):
            os.remove(manifest_backup)
        if gate_backup and os.path.exists(gate_backup):
            os.remove(gate_backup)
        receipt["status"] = "passed"
        return _write_receipt(out_path, receipt)
    except Exception as exc:
        if isinstance(exc, PromotionError):
            _rollback(None, manifest_backup, manifest_path)
            recovered = exc.recovered
        else:
            _rollback(promotion, manifest_backup, manifest_path)
            recovered = promotion is not None
        _cleanup_gate_receipt(gate_out, gate_preexisted, gate_backup)
        receipt["rolled_back"] = recovered
        receipt["status"] = "failed"
        receipt["error"] = f"{type(exc).__name__}: {exc}"
        return receipt
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--source", type=Path, default=None)
    parser.add_argument("--out", type=Path, default=None,
                        help=f"finalizer receipt, written only on a successful apply "
                             f"(default: <repo-root>/{DEFAULT_RECEIPT_REL})")
    parser.add_argument("--dry-run", action="store_true",
                        help="gate, build and verify only; do not promote, edit the manifest "
                             "or write any receipt (print only)")
    args = parser.parse_args()
    repo_root = args.repo_root.resolve()
    source_root = (args.source or (repo_root / bundle.DEFAULT_SOURCE_REL)).resolve()
    receipt = finalize(repo_root, source_root, args.out, args.dry_run)
    receipt_target = str(args.out.resolve()) if args.out else str(repo_root / DEFAULT_RECEIPT_REL)
    print(json.dumps({
        "status": receipt["status"],
        "gate_passed": receipt["gate_check"]["passed"],
        "gate_reasons": {
            "receipt": next((e["reasons"] for e in receipt["gate_check"]["files"]
                             if e["source"] == CONT_RECEIPT_REL), []),
            "verification": next((e["reasons"] for e in receipt["gate_check"]["files"]
                                  if e["source"] == CONT_VERIFICATION_REL), []),
            "archive": receipt["gate_check"]["archive"]["reasons"],
        },
        "final_release_included": receipt.get("temp_bundle", {}).get("final_release_included"),
        "verification_passed": receipt.get("verification", {}).get("passed"),
        "gate_audit_status": receipt.get("gate_audit", {}).get("status"),
        "rolled_back": receipt["rolled_back"],
        "readiness_score_modified": receipt["readiness_score_modified"],
        "git_commit": receipt["git_commit"],
        "receipt_written": receipt_target if receipt["status"] == "passed" else None,
    }, indent=2, ensure_ascii=False))
    if receipt["status"] not in ("passed", "dry_run_passed"):
        raise SystemExit(1)


if __name__ == "__main__":
    main()