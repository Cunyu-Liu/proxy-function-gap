#!/usr/bin/env python3
"""Independent final-release closer for the E1 continuation matrix.

The continuation/recovery drivers stop at ALL_DONE after writing
continuation_verification.json; neither packages continuation_compact_release.zip
(the deployment doc lists that as a manual step). This finalizer closes the gap
without touching any driver script, run marker, lock or log:

  1. Poll the cluster read-only (one batched command over the existing
     ControlMaster socket) until the status token is ALL_DONE/CAFA_V2_LAUNCHED
     AND continuation_verification.json is a passed require-eval report covering
     the full ten-run contract (fold0 LoRA seeds 0-2, fold0 full probe seeds 0-2,
     folds 1-4 LoRA seed0).
  2. Ensure continuation_compact_release.zip exists on the cluster: adopt an
     existing archive only if it passes full verification, otherwise generate it
     with the unchanged e1_finetune_compact_release.py (the only remote write is
     this finalizer's own zip).
  3. Pull the archive and re-verify every internal SHA256 (SHA256SUMS,
     MANIFEST.json per-file bytes/sha256, zip CRC) plus the transfer hash against
     the remote sha256sum.
  4. Write a receipt and mirror archive + verification report + receipt into the
     local results mirror (E1_强基线/results/e1_rnafm_finetune_strict3train_p20).

Existing local mirror files are never overwritten with different content; a
mismatch stops for human review. --dry-run performs one read-only pass and prints
the plan without any remote or mirror write. --local-mode runs the whole pipeline
against local fixture paths (offline dry run / tests). Stdlib only, Python 3.9+.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import posixpath
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DEFAULT_HOST = "root@px2-jcy.matpool.com"
DEFAULT_PORT = 29375
DEFAULT_CONTROL_PATH = "~/.ssh/controlmasters/matpool-root@px2-jcy.matpool.com-29375"
REMOTE_CODE_DIR = "/home/ProxyFunctionGap/code_rareseq"
REMOTE_PYTHON = "/root/miniconda3/envs/llr_env/bin/python"
DEFAULT_ROOT = "/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/e1_rnafm_finetune_strict3train_p20"
DEFAULT_STATUS = "/home/ProxyFunctionGap/logs/e1_finetune_continuation.status"
DEFAULT_MIRROR = REPO / "E1_强基线/results/e1_rnafm_finetune_strict3train_p20"
DONE_TOKENS = {"ALL_DONE", "CAFA_V2_LAUNCHED"}
EXPECTED_COVERAGE = {
    ("lora", 0, 0), ("lora", 0, 1), ("lora", 0, 2),
    ("full", 0, 0), ("full", 0, 1), ("full", 0, 2),
    ("lora", 1, 0), ("lora", 2, 0), ("lora", 3, 0), ("lora", 4, 0),
}
SECTION_MARK = "__E1_CONTINUATION_FINALIZER_SECTION__"
ARCHIVE_NAME = "continuation_compact_release.zip"
VERIFICATION_NAME = "continuation_verification.json"
RECEIPT_NAME = "continuation_compact_release_receipt.json"


def sha256_bytes(payload):
    return hashlib.sha256(payload).hexdigest()


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_atomic(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary = tempfile.mkstemp(prefix=path.name + ".", dir=path.parent)
    try:
        with os.fdopen(descriptor, "wb") as handle:
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    except BaseException:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass
        raise


def evaluate_gate(status_text, report):
    """Both conditions are required: driver terminal token AND passed verification."""
    reasons = []
    lines = status_text.strip().splitlines() if status_text else []
    first_line = lines[0] if lines else ""
    token = first_line.split()[0] if first_line.split() else ""
    if token not in DONE_TOKENS:
        reasons.append("status_token=" + (token or "NONE"))
    if not isinstance(report, dict):
        reasons.append("verification_missing_or_invalid")
        report = {}
    if report.get("status") != "passed":
        reasons.append("verification_not_passed")
    if report.get("require_eval") is not True:
        reasons.append("require_eval_not_set")
    rows = report.get("runs") or []
    if not rows:
        reasons.append("no_runs")
    coverage = set()
    for row in rows:
        if row.get("train_passed") is not True or row.get("eval_passed") is not True:
            reasons.append("run_not_passed:" + str(row.get("run")))
        try:
            coverage.add((row["mode"], int(row["fold"]), int(row["seed"])))
        except (KeyError, TypeError, ValueError):
            reasons.append("bad_run_row:" + str(row.get("run")))
    if rows and coverage != EXPECTED_COVERAGE:
        reasons.append("coverage_mismatch")
    return {"passed": not reasons, "token": token, "status_first_line": first_line,
            "reasons": sorted(set(reasons)), "coverage": sorted(coverage),
            "n_runs": len(rows)}


def verify_archive(zip_path, expected_runs=None):
    """Re-verify every internal checksum; raises ValueError on any mismatch."""
    with zipfile.ZipFile(zip_path) as archive:
        bad = archive.testzip()
        if bad is not None:
            raise ValueError("zip CRC failure: " + bad)
        names = [name for name in archive.namelist() if not name.endswith("/")]
        if "SHA256SUMS" not in names or "MANIFEST.json" not in names:
            raise ValueError("SHA256SUMS or MANIFEST.json missing")
        sums = {}
        for line in archive.read("SHA256SUMS").decode("utf-8").splitlines():
            digest, _, rel = line.partition("  ")
            if not rel or not digest:
                raise ValueError("malformed SHA256SUMS line: " + line)
            if rel in sums:
                raise ValueError("duplicate SHA256SUMS entry: " + rel)
            sums[rel] = digest
        members = set(names) - {"SHA256SUMS"}
        if set(sums) != members:
            raise ValueError("SHA256SUMS does not cover exactly the archive members")
        for rel, digest in sums.items():
            if sha256_bytes(archive.read(rel)) != digest:
                raise ValueError("sha256 mismatch: " + rel)
        manifest = json.loads(archive.read("MANIFEST.json"))
        if manifest.get("status") != "passed" or manifest.get("require_eval") is not True:
            raise ValueError("MANIFEST.json is not a passed require-eval manifest")
        manifest_runs = []
        for entry in manifest["runs"]:
            manifest_runs.append(entry["run"])
            for record in entry["files"]:
                rel = entry["run"] + "/" + record["path"]
                data = archive.read(rel)
                if len(data) != record["bytes"] or sha256_bytes(data) != record["sha256"]:
                    raise ValueError("MANIFEST.json mismatch: " + rel)
        if expected_runs is not None and set(manifest_runs) != set(expected_runs):
            raise ValueError("manifest run set differs from verification run set")
        return {"files": sorted(names), "manifest_runs": sorted(manifest_runs),
                "checksums_verified": True}


class SshTransport:
    """Read-only batched commands over the existing ControlMaster socket."""

    def __init__(self, host, port, control_path):
        self.host = host
        self.port = port
        self.ssh_options = ["-o", "BatchMode=yes", "-o", "ConnectTimeout=20",
                            "-o", "ControlMaster=no",
                            "-o", "ControlPath=" + os.path.expanduser(control_path)]

    def run(self, cmd, timeout=120):
        proc = subprocess.run(
            ["ssh"] + self.ssh_options + ["-p", str(self.port), self.host, cmd],
            capture_output=True, text=True, timeout=timeout)
        if proc.returncode != 0:
            raise RuntimeError("ssh rc=%d: %s" % (proc.returncode, proc.stderr.strip()[:400]))
        return proc.stdout

    def fetch(self, remote, local, timeout=1800):
        proc = subprocess.run(
            ["scp"] + self.ssh_options + ["-P", str(self.port),
                                          self.host + ":" + remote, str(local)],
            capture_output=True, text=True, timeout=timeout)
        if proc.returncode != 0:
            raise RuntimeError("scp rc=%d: %s" % (proc.returncode, proc.stderr.strip()[:400]))


class LocalTransport:
    """Offline fixture transport: paths are local, commands run via bash."""

    def run(self, cmd, timeout=120):
        proc = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True,
                              timeout=timeout)
        if proc.returncode != 0:
            raise RuntimeError("local rc=%d: %s" % (proc.returncode, proc.stderr.strip()[:400]))
        return proc.stdout

    def fetch(self, remote, local, timeout=1800):
        shutil.copy2(remote, local)


def split_sections(output):
    sections, current = [], []
    for line in output.splitlines():
        if line == SECTION_MARK:
            sections.append("\n".join(current))
            current = []
        else:
            current.append(line)
    sections.append("\n".join(current))
    return sections


def poll(transport, status_path, verification_path, zip_path):
    cmd = ("cat %s 2>/dev/null; printf '\\n%s\\n'; cat %s 2>/dev/null; printf '\\n%s\\n'; "
           "sha256sum %s 2>/dev/null; printf '\\n%s\\n'; sha256sum %s 2>/dev/null; true") % (
        shlex.quote(status_path), SECTION_MARK, shlex.quote(verification_path),
        SECTION_MARK, shlex.quote(verification_path), SECTION_MARK, shlex.quote(zip_path))
    sections = split_sections(transport.run(cmd))
    if len(sections) != 4:
        raise RuntimeError("unexpected poll output: %d sections" % len(sections))
    status_text, verification_text, verification_sha, zip_sha = sections
    report = None
    if verification_text.strip():
        try:
            report = json.loads(verification_text)
        except json.JSONDecodeError:
            report = None
    return {"status_text": status_text, "report": report,
            "verification_sha256": verification_sha.split()[0] if verification_sha.split() else None,
            "zip_sha256": zip_sha.split()[0] if zip_sha.split() else None}


def package(transport, code_dir, python, verification_path, zip_path):
    cmd = "cd %s && %s e1_finetune_compact_release.py --verification %s --out %s && sha256sum %s" % (
        shlex.quote(code_dir), shlex.quote(python), shlex.quote(verification_path),
        shlex.quote(zip_path), shlex.quote(zip_path))
    output = transport.run(cmd, timeout=1800)
    lines = output.strip().splitlines()
    if not lines:
        raise RuntimeError("packager produced no output")
    return lines[-1].split()[0]


def mirror_file(candidate, destination, label):
    """Never overwrite an existing local file with different content."""
    destination = Path(destination)
    if destination.exists():
        if sha256_file(destination) != sha256_file(candidate):
            raise RuntimeError("local %s differs from cluster version; human review required: %s"
                               % (label, destination))
        return False
    destination.parent.mkdir(parents=True, exist_ok=True)
    os.replace(candidate, destination)
    return True


def finalize_once(args, transport):
    root = args.root.rstrip("/")
    verification_path = root + "/" + VERIFICATION_NAME
    zip_path = root + "/" + ARCHIVE_NAME
    state = poll(transport, args.status, verification_path, zip_path)
    gate = evaluate_gate(state["status_text"], state["report"])
    if not gate["passed"]:
        return 2, {"action": "wait", "gate": gate}
    runs = [row["run"] for row in state["report"]["runs"]]
    expected_names = [posixpath.basename(run) for run in runs]
    mirror_dir = Path(args.mirror_dir)
    local_zip = mirror_dir / ARCHIVE_NAME
    local_verification = mirror_dir / VERIFICATION_NAME
    local_receipt = mirror_dir / RECEIPT_NAME
    plan = {"action": "finalize", "gate": gate, "archive_remote_path": zip_path,
            "archive_local_path": str(local_zip),
            "adopted_existing_remote_zip": False}
    if args.dry_run:
        plan["action"] = "dry_run_plan"
        plan["would_package"] = state["zip_sha256"] is None
        plan["would_adopt_existing_remote_zip"] = state["zip_sha256"] is not None
        plan["local_mirror_exists"] = local_zip.exists()
        return 0, plan
    mirror_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".e1_finalizer_", dir=mirror_dir) as temporary:
        staging = Path(temporary)
        candidate = staging / ARCHIVE_NAME
        adopted = False
        if state["zip_sha256"] is not None:
            transport.fetch(zip_path, candidate)
            try:
                if sha256_file(candidate) != state["zip_sha256"]:
                    raise ValueError("transfer sha256 mismatch")
                verify_archive(candidate, expected_names)
                adopted = True
            except (ValueError, KeyError, zipfile.BadZipFile):
                adopted = False
        if not adopted:
            remote_sha = package(transport, args.code_dir, args.python,
                                 verification_path, zip_path)
            transport.fetch(zip_path, candidate)
            if sha256_file(candidate) != remote_sha:
                raise RuntimeError("transfer sha256 mismatch after packaging")
        else:
            remote_sha = state["zip_sha256"]
        verified = verify_archive(candidate, expected_names)
        if sha256_file(candidate) != remote_sha:
            raise RuntimeError("transfer sha256 mismatch")
        verification_candidate = staging / VERIFICATION_NAME
        transport.fetch(verification_path, verification_candidate)
        if sha256_file(verification_candidate) != state["verification_sha256"]:
            raise RuntimeError("verification report transfer sha256 mismatch")
        archive_bytes = candidate.stat().st_size
        mirror_file(candidate, local_zip, "archive")
        mirror_file(verification_candidate, local_verification, "verification report")
        receipt = {
            "status": "passed",
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "gate": {"status_token": gate["token"],
                     "status_first_line": gate["status_first_line"],
                     "verification_remote_path": verification_path,
                     "verification_sha256": state["verification_sha256"],
                     "n_runs": len(runs), "runs": expected_names,
                     "coverage": gate["coverage"]},
            "archive_remote_path": zip_path,
            "archive_local_path": str(local_zip),
            "archive_bytes": archive_bytes,
            "archive_sha256": remote_sha,
            "transfer_sha256_match": True,
            "files": verified["files"],
            "checksums_verified": verified["checksums_verified"],
            "adopted_existing_remote_zip": adopted,
            "packager": "e1_finetune_compact_release.py",
            "verification_local_path": str(local_verification),
        }
        write_atomic(local_receipt,
                     (json.dumps(receipt, ensure_ascii=False, indent=2) + "\n").encode("utf-8"))
    plan.update({"adopted_existing_remote_zip": adopted, "archive_sha256": remote_sha,
                 "archive_bytes": archive_bytes, "receipt": str(local_receipt),
                 "checksums_verified": True})
    return 0, plan


def log(message):
    print(datetime.now(timezone.utc).isoformat() + " " + message, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--host", default=DEFAULT_HOST)
    parser.add_argument("--port", type=int, default=DEFAULT_PORT)
    parser.add_argument("--control-path", default=DEFAULT_CONTROL_PATH)
    parser.add_argument("--root", default=DEFAULT_ROOT, help="Cluster run root (or fixture root)")
    parser.add_argument("--status", default=DEFAULT_STATUS, help="Continuation status file path")
    parser.add_argument("--code-dir", default=REMOTE_CODE_DIR,
                        help="Directory holding e1_finetune_compact_release.py")
    parser.add_argument("--python", default=REMOTE_PYTHON, help="Python used to run the packager")
    parser.add_argument("--mirror-dir", type=Path, default=DEFAULT_MIRROR)
    parser.add_argument("--interval", type=int, default=1800,
                        help="Poll interval seconds (gateway rate limit: >=3-4 min)")
    parser.add_argument("--max-wait-hours", type=float, default=0,
                        help="Give up after this many hours (0 = no limit)")
    parser.add_argument("--once", action="store_true", help="Single poll, then exit")
    parser.add_argument("--dry-run", action="store_true",
                        help="One read-only pass; print the plan, write nothing")
    parser.add_argument("--local-mode", action="store_true",
                        help="Offline fixture mode: local paths, local packager invocation")
    args = parser.parse_args()
    if args.local_mode:
        args.code_dir = str(Path(__file__).resolve().parent)
        args.python = sys.executable
        transport = LocalTransport()
    else:
        transport = SshTransport(args.host, args.port, args.control_path)
    deadline = time.monotonic() + args.max_wait_hours * 3600 if args.max_wait_hours > 0 else None
    single_pass = args.once or args.dry_run
    while True:
        try:
            code, info = finalize_once(args, transport)
        except (RuntimeError, OSError, subprocess.TimeoutExpired) as exc:
            log("POLL_ERROR " + str(exc))
            if single_pass:
                return 1
            time.sleep(max(args.interval, 600))
            continue
        log(json.dumps(info, ensure_ascii=False, sort_keys=True))
        if code == 0:
            return 0
        if single_pass:
            return code
        if deadline is not None and time.monotonic() >= deadline:
            log("FINALIZER_TIMEOUT max_wait_hours=%s" % args.max_wait_hours)
            return 1
        time.sleep(args.interval)


if __name__ == "__main__":
    raise SystemExit(main())