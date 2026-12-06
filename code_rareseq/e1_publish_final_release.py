#!/usr/bin/env python3
"""Publish the verified E1 continuation compact release as GitHub Release assets.

Inputs are the local mirror produced by e1_continuation_finalizer.py:
continuation_compact_release.zip, continuation_verification.json and
continuation_compact_release_receipt.json. Before any GitHub call, every gate
is hard-checked locally:

  * receipt status=passed with checksums_verified,
  * ten-run coverage (fold0 LoRA seeds 0-2, fold0 full probe seeds 0-2,
    folds 1-4 LoRA seed0) in both the receipt gate and the verification report,
    with exactly ten verification rows and unique run identifiers,
  * verification status=passed with require_eval and every run train/eval passed,
  * archive SHA256 equal to the receipt archive_sha256, plus a full internal
    re-verification (SHA256SUMS, MANIFEST.json per-file bytes/sha256, zip CRC)
    and a tenant/username/host token scan over every member (gz decompressed),
  * a release tag matching a safe git-ref regex,
  * --target (default main) existing on origin and pointing at the local HEAD
    (`git ls-remote origin refs/heads/<target>` == `git rev-parse HEAD`);
    `gh release create` receives --target.

Default mode is dry-run: validate, query the release read-only and print the
plan without writing anything. --publish generates SHA256SUMS over the three
payload files and publishes zip + verification + receipt + SHA256SUMS via
`gh release create` / `gh release upload` (never --clobber). The tag defaults
to e1-final-predictions-YYYYMMDD and is configurable with --tag.

Idempotency: an existing release is reused; an existing asset with identical
SHA256 is skipped, an asset with different content is a conflict and aborts
without overwriting anything. After publishing, every asset is downloaded back
and hash-verified. A publish receipt is written to the output directory.

Exit codes: 0 success/dry-run plan, 1 operational error, 2 validation gate
failure, 3 asset conflict. Stdlib only, Python 3.9+. No git commit/push is
performed; the only remote writes are the GitHub release and its assets.
"""

from __future__ import annotations

import argparse
import json
import posixpath
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from datetime import datetime, timezone
from pathlib import Path

from e1_continuation_finalizer import (
    ARCHIVE_NAME,
    DEFAULT_MIRROR,
    EXPECTED_COVERAGE,
    RECEIPT_NAME,
    VERIFICATION_NAME,
    mirror_file,
    sha256_file,
    verify_archive,
    write_atomic,
)
from e1_finetune_compact_release import assert_clean_bytes, sanitize_text, scan_archive

REPO = Path(__file__).resolve().parents[1]
PUBLISH_RECEIPT_NAME = "e1_final_release_publish_receipt.json"
SHA256SUMS_NAME = "SHA256SUMS"
DEFAULT_TAG_PREFIX = "e1-final-predictions-"
TAG_PATTERN = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")
DEFAULT_TARGET = "main"
DEFAULT_TITLE = "E1 final LoRA compact predictions (10-run continuation)"
DEFAULT_NOTES = (
    "Verified compact release of the E1 RNA-FM fine-tuning continuation matrix "
    "(fold0 LoRA seeds 0-2, fold0 full probe seeds 0-2, folds 1-4 LoRA seed0). "
    "Assets: continuation_compact_release.zip (predictions/configs/audits, no "
    "checkpoints), continuation_verification.json, "
    "continuation_compact_release_receipt.json and SHA256SUMS covering the "
    "three payload files. All internal checksums and the archive SHA256 were "
    "re-verified before publication."
)


class ValidationError(ValueError):
    """A hard local gate failed; nothing was sent to GitHub."""


class ConflictError(RuntimeError):
    """A remote asset exists with different content; nothing was overwritten."""


def default_tag():
    return DEFAULT_TAG_PREFIX + datetime.now().strftime("%Y%m%d")


def validate_tag(tag):
    """Reject tags that are not safe git ref names (blocks option/ref injection)."""
    if (not TAG_PATTERN.fullmatch(tag) or ".." in tag or tag.endswith(".")
            or tag.endswith(".lock")):
        raise ValidationError("invalid_tag:" + tag)
    return tag


class GitClient:
    """Read-only git queries used for the release target gate; injectable for tests."""

    def __init__(self, binary="git", cwd=REPO):
        self.binary = binary
        self.cwd = str(cwd)

    def _run(self, args, timeout=120):
        proc = subprocess.run([self.binary] + list(args), capture_output=True,
                              text=True, cwd=self.cwd, timeout=timeout)
        if proc.returncode != 0:
            raise RuntimeError("git %s rc=%d: %s"
                               % (args[0], proc.returncode, proc.stderr.strip()[:400]))
        return proc.stdout

    def local_head(self):
        return self._run(["rev-parse", "HEAD"]).strip()

    def remote_head(self, target):
        output = self._run(["ls-remote", "origin", "refs/heads/" + target]).strip()
        lines = output.splitlines()
        return lines[0].split()[0] if lines and lines[0].split() else None


def validate_target(git, target):
    """origin/<target> must exist and equal the local HEAD before publishing."""
    local = git.local_head()
    remote = git.remote_head(target)
    if remote is None:
        raise ValidationError("target_branch_missing:" + target)
    if remote != local:
        raise ValidationError("target_branch_mismatch:local=%s,remote=%s" % (local, remote))
    return {"target": target, "local_head": local, "remote_head": remote}


def _load_json(path, label, reasons):
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        reasons.append("%s_unreadable:%s" % (label, exc))
        return None


def _row_coverage(rows):
    coverage = set()
    for row in rows:
        try:
            coverage.add((row["mode"], int(row["fold"]), int(row["seed"])))
        except (KeyError, TypeError, ValueError):
            return None
    return coverage


def validate_inputs(archive_path, verification_path, receipt_path):
    """Hard gates; raises ValidationError listing every failed reason."""
    archive_path = Path(archive_path)
    verification_path = Path(verification_path)
    receipt_path = Path(receipt_path)
    reasons = []
    receipt = _load_json(receipt_path, "receipt", reasons) or {}
    report = _load_json(verification_path, "verification", reasons) or {}
    if receipt.get("status") != "passed":
        reasons.append("receipt_not_passed")
    if receipt.get("checksums_verified") is not True:
        reasons.append("receipt_checksums_not_verified")
    gate = receipt.get("gate") or {}
    gate_runs = gate.get("runs") or []
    if len(gate_runs) != len(EXPECTED_COVERAGE):
        reasons.append("receipt_run_count_mismatch")
    if len(set(gate_runs)) != len(gate_runs):
        reasons.append("duplicate_receipt_run")
    try:
        gate_coverage = {tuple(item) for item in gate.get("coverage") or []}
    except (TypeError, ValueError):
        gate_coverage = set()
    if gate_coverage != EXPECTED_COVERAGE:
        reasons.append("receipt_coverage_mismatch")
    if report.get("status") != "passed":
        reasons.append("verification_not_passed")
    if report.get("require_eval") is not True:
        reasons.append("require_eval_not_set")
    rows = report.get("runs") or []
    if len(rows) != len(EXPECTED_COVERAGE):
        reasons.append("verification_run_count_mismatch")
    seen_runs = set()
    for row in rows:
        if row.get("train_passed") is not True or row.get("eval_passed") is not True:
            reasons.append("run_not_passed:" + str(row.get("run")))
        run_id = str(row.get("run", ""))
        if run_id in seen_runs:
            reasons.append("duplicate_run:" + run_id)
        seen_runs.add(run_id)
    if _row_coverage(rows) != EXPECTED_COVERAGE:
        reasons.append("verification_coverage_mismatch")
    report_names = {posixpath.basename(str(row.get("run", ""))) for row in rows}
    if gate_runs and report_names != set(gate_runs):
        reasons.append("run_set_mismatch")
    verification_sha = None
    if verification_path.is_file():
        verification_sha = sha256_file(verification_path)
        if gate.get("verification_sha256") and verification_sha != gate["verification_sha256"]:
            reasons.append("verification_sha256_mismatch")
    archive_sha = None
    if not archive_path.is_file():
        reasons.append("archive_missing")
    else:
        archive_sha = sha256_file(archive_path)
        if receipt.get("archive_sha256") != archive_sha:
            reasons.append("archive_sha256_mismatch")
        try:
            verify_archive(archive_path, gate_runs or None)
        except (ValueError, KeyError, TypeError, zipfile.BadZipFile) as exc:
            reasons.append("archive_verify_failed:" + str(exc))
        try:
            scan_archive(archive_path)
        except (ValueError, KeyError, OSError, zipfile.BadZipFile) as exc:
            reasons.append("archive_sensitive_scan_failed:" + str(exc))
    if reasons:
        raise ValidationError("; ".join(sorted(set(reasons))))
    return {
        "receipt_status": receipt["status"],
        "verification_status": report["status"],
        "n_runs": len(rows),
        "runs": sorted(gate_runs),
        "coverage": sorted(EXPECTED_COVERAGE),
        "archive_sha256": archive_sha,
        "archive_bytes": archive_path.stat().st_size,
        "verification_sha256": verification_sha,
        "receipt_sha256": sha256_file(receipt_path),
        "checksums_verified": True,
    }


def build_sha256sums(staged):
    """sha256sum-format lines over the staged payload files, sorted by name."""
    lines = ["%s  %s" % (sha256_file(path), name) for name, path in sorted(staged.items())]
    return "\n".join(lines) + "\n"


class GhClient:
    """Thin subprocess wrapper over gh; injectable for tests."""

    def __init__(self, binary="gh", repo=None, cwd=REPO):
        self.binary = binary
        self.repo = repo
        self.cwd = str(cwd)

    def _run(self, args, timeout=1800):
        cmd = [self.binary] + list(args)
        if self.repo:
            cmd += ["--repo", self.repo]
        return subprocess.run(cmd, capture_output=True, text=True,
                              cwd=self.cwd, timeout=timeout)

    def view_release(self, tag):
        proc = self._run(["release", "view", tag, "--json", "tagName,url,isDraft,assets"],
                         timeout=120)
        if proc.returncode != 0:
            if "not found" in (proc.stderr + proc.stdout).lower():
                return None
            raise RuntimeError("gh release view rc=%d: %s"
                               % (proc.returncode, proc.stderr.strip()[:400]))
        return json.loads(proc.stdout)

    def create_release(self, tag, target, title, notes, files):
        proc = self._run(["release", "create", tag, "--target", target,
                          "--title", title, "--notes", notes]
                         + [str(path) for path in files])
        if proc.returncode != 0:
            raise RuntimeError("gh release create rc=%d: %s"
                               % (proc.returncode, proc.stderr.strip()[:400]))
        return proc.stdout.strip()

    def upload(self, tag, files):
        proc = self._run(["release", "upload", tag] + [str(path) for path in files])
        if proc.returncode != 0:
            raise RuntimeError("gh release upload rc=%d: %s"
                               % (proc.returncode, proc.stderr.strip()[:400]))

    def download_asset(self, tag, name, destination):
        proc = self._run(["release", "download", tag, "--pattern", name,
                          "--dir", str(destination)], timeout=1800)
        if proc.returncode != 0:
            raise RuntimeError("gh release download rc=%d: %s"
                               % (proc.returncode, proc.stderr.strip()[:400]))


def plan_assets(gh, tag, staged):
    """Read-only pass: classify every asset as create/upload/already_present/conflict."""
    existing = gh.view_release(tag)
    remote = {asset["name"]: asset for asset in (existing or {}).get("assets") or []}
    plan = {"release_exists": existing is not None,
            "release_url": (existing or {}).get("url"),
            "release_is_draft": (existing or {}).get("isDraft"),
            "assets": [], "conflicts": []}
    for name, path in sorted(staged.items()):
        entry = {"name": name, "bytes": path.stat().st_size, "sha256": sha256_file(path)}
        if name in remote:
            with tempfile.TemporaryDirectory(prefix=".e1_publish_check_") as temporary:
                gh.download_asset(tag, name, temporary)
                downloaded = Path(temporary) / name
                if not downloaded.is_file():
                    raise RuntimeError("downloaded asset missing: " + name)
                remote_sha = sha256_file(downloaded)
            entry["remote_sha256"] = remote_sha
            if remote_sha == entry["sha256"]:
                entry["action"] = "already_present"
            else:
                entry["action"] = "conflict"
                plan["conflicts"].append(name)
        else:
            entry["action"] = "create" if existing is None else "upload"
        plan["assets"].append(entry)
    return plan


def stage_assets(archive_path, verification_path, receipt_path, staging):
    staged = {}
    counts, modified = {}, []
    for source, name in ((archive_path, ARCHIVE_NAME),
                         (verification_path, VERIFICATION_NAME),
                         (receipt_path, RECEIPT_NAME)):
        target = Path(staging) / name
        shutil.copy2(source, target)
        if name.endswith(".json"):
            text = target.read_text(encoding="utf-8")
            sanitized = sanitize_text(text, counts)
            if sanitized != text:
                target.write_text(sanitized, encoding="utf-8")
                modified.append(name)
        assert_clean_bytes(target.read_bytes(), name)
        staged[name] = target
    sums_text = build_sha256sums(staged)
    (Path(staging) / SHA256SUMS_NAME).write_text(sums_text, encoding="utf-8")
    staged[SHA256SUMS_NAME] = Path(staging) / SHA256SUMS_NAME
    sanitization = {
        "replacements": counts,
        "total_replacements": sum(counts.values()),
        "files_modified": sorted(modified),
    }
    return staged, sums_text, sanitization


def verify_remote_assets(gh, tag, staged):
    final = gh.view_release(tag)
    if final is None:
        raise RuntimeError("release missing after publish: " + tag)
    remote = {asset["name"] for asset in final.get("assets") or []}
    for name, path in sorted(staged.items()):
        if name not in remote:
            raise RuntimeError("asset missing after publish: " + name)
        with tempfile.TemporaryDirectory(prefix=".e1_publish_verify_") as temporary:
            gh.download_asset(tag, name, temporary)
            downloaded = Path(temporary) / name
            if not downloaded.is_file() or sha256_file(downloaded) != sha256_file(path):
                raise RuntimeError("post-publish sha256 mismatch: " + name)
    return final


def publish(args, gh, staged, sums_text, evidence, target_info, sanitization):
    plan = plan_assets(gh, args.tag, staged)
    if plan["conflicts"]:
        raise ConflictError("remote asset content differs; refusing to overwrite: "
                            + ", ".join(plan["conflicts"]))
    plan["validation"] = evidence
    plan["target"] = target_info
    plan["sanitization"] = sanitization
    plan["sha256sums"] = sums_text
    if not args.publish:
        plan["mode"] = "dry_run"
        plan["status"] = "passed"
        return plan
    if not plan["release_exists"]:
        gh.create_release(args.tag, target_info["target"], args.title, args.notes,
                          [staged[name] for name in sorted(staged)])
    else:
        missing = [staged[entry["name"]] for entry in plan["assets"]
                   if entry["action"] == "upload"]
        if missing:
            gh.upload(args.tag, missing)
    final = verify_remote_assets(gh, args.tag, staged)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    sums_path = out_dir / SHA256SUMS_NAME
    with tempfile.TemporaryDirectory(prefix=".e1_publish_sums_") as temporary:
        candidate = Path(temporary) / SHA256SUMS_NAME
        candidate.write_text(sums_text, encoding="utf-8")
        mirror_file(candidate, sums_path, "SHA256SUMS")
    receipt = {
        "status": "passed",
        "mode": "publish",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "tag": args.tag,
        "repo": args.repo,
        "target": target_info["target"],
        "target_commit": target_info["local_head"],
        "release_url": final.get("url"),
        "title": args.title,
        "validation": evidence,
        "sanitization": sanitization,
        "assets": plan["assets"],
        "sha256sums_path": str(sums_path),
        "sha256sums": sums_text,
        "post_publish_checksums_verified": True,
        "publisher": "e1_publish_final_release.py",
    }
    receipt_path = out_dir / PUBLISH_RECEIPT_NAME
    write_atomic(receipt_path,
                 (json.dumps(receipt, ensure_ascii=False, indent=2) + "\n").encode("utf-8"))
    plan.update({"mode": "publish", "status": "passed", "release_url": final.get("url"),
                 "post_publish_checksums_verified": True,
                 "sha256sums_path": str(sums_path), "receipt": str(receipt_path)})
    return plan


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--mirror-dir", type=Path, default=DEFAULT_MIRROR,
                        help="Local mirror holding archive/verification/receipt")
    parser.add_argument("--archive", type=Path, help="Override archive path")
    parser.add_argument("--verification", type=Path, help="Override verification report path")
    parser.add_argument("--receipt", type=Path, help="Override continuation receipt path")
    parser.add_argument("--out-dir", type=Path,
                        help="Publish output directory (default: <mirror-dir>/github_release)")
    parser.add_argument("--tag", default=default_tag(),
                        help="Release tag (default: %sYYYYMMDD)" % DEFAULT_TAG_PREFIX)
    parser.add_argument("--repo", help="GitHub owner/name (default: gh resolves from the repo)")
    parser.add_argument("--target", default=DEFAULT_TARGET,
                        help="Release target branch; must equal local HEAD on origin (default: main)")
    parser.add_argument("--gh", default="gh", help="gh binary (mockable for tests)")
    parser.add_argument("--git", default="git", help="git binary (mockable for tests)")
    parser.add_argument("--title", default=DEFAULT_TITLE)
    parser.add_argument("--notes", default=DEFAULT_NOTES)
    parser.add_argument("--publish", action="store_true",
                        help="Actually create/update the GitHub release (default is dry-run)")
    parser.add_argument("--dry-run", action="store_true",
                        help="Explicit dry-run (the default); mutually exclusive with --publish")
    args = parser.parse_args()
    if args.publish and args.dry_run:
        parser.error("--publish and --dry-run are mutually exclusive")
    archive_path = args.archive or args.mirror_dir / ARCHIVE_NAME
    verification_path = args.verification or args.mirror_dir / VERIFICATION_NAME
    receipt_path = args.receipt or args.mirror_dir / RECEIPT_NAME
    if args.out_dir is None:
        args.out_dir = args.mirror_dir / "github_release"
    try:
        evidence = validate_inputs(archive_path, verification_path, receipt_path)
        validate_tag(args.tag)
        target_info = validate_target(GitClient(args.git), args.target)
    except ValidationError as exc:
        print(json.dumps({"status": "failed", "mode": "validation",
                          "reasons": str(exc).split("; ")}, ensure_ascii=False, indent=2))
        return 2
    except (RuntimeError, OSError, subprocess.TimeoutExpired) as exc:
        print(json.dumps({"status": "error", "message": str(exc)},
                         ensure_ascii=False, indent=2))
        return 1
    gh = GhClient(args.gh, args.repo)
    try:
        with tempfile.TemporaryDirectory(prefix=".e1_publish_stage_") as staging:
            staged, sums_text, sanitization = stage_assets(
                archive_path, verification_path, receipt_path, staging)
            plan = publish(args, gh, staged, sums_text, evidence, target_info, sanitization)
    except ConflictError as exc:
        print(json.dumps({"status": "conflict", "message": str(exc)},
                         ensure_ascii=False, indent=2))
        return 3
    except (RuntimeError, OSError, subprocess.TimeoutExpired, json.JSONDecodeError) as exc:
        print(json.dumps({"status": "error", "message": str(exc)},
                         ensure_ascii=False, indent=2))
        return 1
    print(json.dumps(plan, ensure_ascii=False, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())