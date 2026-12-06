import base64
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

import e1_publish_final_release as pub
from e1_continuation_finalizer import (
    ARCHIVE_NAME,
    RECEIPT_NAME,
    VERIFICATION_NAME,
    sha256_file,
)
from e1_continuation_finalizer_test import CONTRACT, make_report, make_run

CODE_DIR = Path(__file__).resolve().parent
FINALIZER = CODE_DIR / "e1_continuation_finalizer.py"
PUBLISHER = CODE_DIR / "e1_publish_final_release.py"

MOCK_GH_SOURCE = '''#!/usr/bin/env python3
"""Offline gh mock: release view/create/upload/download against a JSON state file."""
import base64
import json
import os
import sys
from pathlib import Path

state_path = Path(os.environ["MOCK_GH_STATE"])
log_path = Path(os.environ["MOCK_GH_LOG"])
with log_path.open("a") as handle:
    handle.write(json.dumps(sys.argv[1:]) + "\\n")
state = json.loads(state_path.read_text()) if state_path.exists() else {"releases": {}}
args = sys.argv[1:]
opts, pos = {}, []
i = 0
while i < len(args):
    if args[i].startswith("--"):
        opts[args[i]] = args[i + 1]
        i += 2
    else:
        pos.append(args[i])
        i += 1


def save():
    state_path.write_text(json.dumps(state))


def fail(message):
    print(message, file=sys.stderr)
    sys.exit(1)


if pos[:2] == ["release", "view"]:
    release = state["releases"].get(pos[2])
    if release is None:
        fail("release not found")
    print(json.dumps(release))
elif pos[:2] == ["release", "create"]:
    tag = pos[2]
    if tag in state["releases"]:
        fail("release already exists")
    assets = []
    for file in pos[3:]:
        data = Path(file).read_bytes()
        assets.append({"name": Path(file).name, "size": len(data),
                       "contentType": "application/octet-stream",
                       "b64": base64.b64encode(data).decode()})
    state["releases"][tag] = {"tagName": tag, "isDraft": False,
                              "url": "https://example.test/releases/" + tag,
                              "assets": assets}
    save()
    print(state["releases"][tag]["url"])
elif pos[:2] == ["release", "upload"]:
    release = state["releases"].get(pos[2])
    if release is None:
        fail("release not found")
    names = {asset["name"] for asset in release["assets"]}
    for file in pos[3:]:
        name = Path(file).name
        if name in names:
            fail("asset " + name + " already exists (no --clobber given)")
        data = Path(file).read_bytes()
        release["assets"].append({"name": name, "size": len(data),
                                  "contentType": "application/octet-stream",
                                  "b64": base64.b64encode(data).decode()})
    save()
elif pos[:2] == ["release", "download"]:
    release = state["releases"].get(pos[2])
    if release is None:
        fail("release not found")
    name = opts["--pattern"]
    for asset in release["assets"]:
        if asset["name"] == name:
            destination = Path(opts["--dir"]) / name
            destination.write_bytes(base64.b64decode(asset["b64"]))
            break
    else:
        fail("asset not found: " + name)
else:
    fail("unsupported mock gh call: " + " ".join(pos))
'''

MOCK_GIT_SOURCE = '''#!/usr/bin/env python3
"""Offline git mock: rev-parse HEAD and ls-remote origin refs/heads/<target>."""
import json
import os
import sys
from pathlib import Path

log_path = Path(os.environ["MOCK_GIT_LOG"])
with log_path.open("a") as handle:
    handle.write(json.dumps(sys.argv[1:]) + "\\n")
args = sys.argv[1:]
head = os.environ.get("MOCK_GIT_HEAD", "a" * 40)
remote = os.environ.get("MOCK_GIT_REMOTE", head)
if args[:2] == ["rev-parse", "HEAD"]:
    print(head)
elif args[:2] == ["ls-remote", "origin"]:
    if remote:
        print(remote + "\\t" + args[2])
else:
    print("unsupported mock git call: " + " ".join(args), file=sys.stderr)
    sys.exit(1)
'''


def build_mirror(base):
    """Run the real continuation finalizer in local mode to produce an authentic mirror."""
    root = base / "cluster_root"
    root.mkdir()
    for name, _, _, _ in CONTRACT:
        make_run(root, name)
    (root / VERIFICATION_NAME).write_text(json.dumps(make_report(root)))
    status = base / "e1_finetune_continuation.status"
    status.write_text("ALL_DONE 2026-12-06T00:00:00+08:00\n")
    mirror = base / "mirror"
    proc = subprocess.run(
        [sys.executable, str(FINALIZER), "--local-mode", "--root", str(root),
         "--status", str(status), "--mirror-dir", str(mirror), "--once"],
        capture_output=True, text=True, cwd=CODE_DIR)
    if proc.returncode != 0:
        raise RuntimeError(proc.stdout + proc.stderr)
    return mirror


class PublisherFixture(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._temporary = tempfile.TemporaryDirectory()
        cls.base = Path(cls._temporary.name)
        cls.mirror = build_mirror(cls.base)
        cls.mock_gh = cls.base / "mock_gh.py"
        cls.mock_gh.write_text(MOCK_GH_SOURCE)
        cls.mock_gh.chmod(0o755)
        cls.mock_git = cls.base / "mock_git.py"
        cls.mock_git.write_text(MOCK_GIT_SOURCE)
        cls.mock_git.chmod(0o755)
        cls.state_path = cls.base / "gh_state.json"
        cls.log_path = cls.base / "gh_calls.jsonl"
        cls.git_log_path = cls.base / "git_calls.jsonl"

    @classmethod
    def tearDownClass(cls):
        cls._temporary.cleanup()

    def setUp(self):
        self.work = tempfile.TemporaryDirectory(dir=self.base)
        self.workdir = Path(self.work.name)
        self.state_path.write_text(json.dumps({"releases": {}}))
        self.log_path.write_text("")
        self.git_log_path.write_text("")
        self.out_dir = self.workdir / "out"

    def tearDown(self):
        self.work.cleanup()

    def run_publisher(self, *extra, mirror=None, git_head=None, git_remote=None):
        head = git_head if git_head is not None else "a" * 40
        remote = git_remote if git_remote is not None else head
        env = dict(os.environ, MOCK_GH_STATE=str(self.state_path),
                   MOCK_GH_LOG=str(self.log_path), MOCK_GIT_LOG=str(self.git_log_path),
                   MOCK_GIT_HEAD=head, MOCK_GIT_REMOTE=remote)
        return subprocess.run(
            [sys.executable, str(PUBLISHER), "--mirror-dir", str(mirror or self.mirror),
             "--out-dir", str(self.out_dir), "--gh", str(self.mock_gh),
             "--git", str(self.mock_git),
             "--repo", "test/repo", "--tag", "e1-final-predictions-test"] + list(extra),
            capture_output=True, text=True, cwd=CODE_DIR, env=env)

    def gh_state(self):
        return json.loads(self.state_path.read_text())

    def gh_calls(self):
        return [json.loads(line) for line in self.log_path.read_text().splitlines()]

    def git_calls(self):
        return [json.loads(line) for line in self.git_log_path.read_text().splitlines()]

    def copy_mirror(self):
        copy = self.workdir / "mirror_copy"
        copy.mkdir()
        for name in (ARCHIVE_NAME, VERIFICATION_NAME, RECEIPT_NAME):
            (copy / name).write_bytes((self.mirror / name).read_bytes())
        return copy


class ValidationTest(PublisherFixture):
    def test_valid_mirror_passes(self):
        evidence = pub.validate_inputs(self.mirror / ARCHIVE_NAME,
                                       self.mirror / VERIFICATION_NAME,
                                       self.mirror / RECEIPT_NAME)
        self.assertEqual(evidence["n_runs"], 10)
        self.assertEqual(evidence["archive_sha256"], sha256_file(self.mirror / ARCHIVE_NAME))
        self.assertEqual(evidence["runs"], sorted(name for name, _, _, _ in CONTRACT))

    def test_receipt_not_passed_blocks_before_any_gh_call(self):
        mirror = self.copy_mirror()
        receipt = json.loads((mirror / RECEIPT_NAME).read_text())
        receipt["status"] = "failed"
        (mirror / RECEIPT_NAME).write_text(json.dumps(receipt))
        proc = self.run_publisher("--publish", mirror=mirror)
        self.assertEqual(proc.returncode, 2, proc.stdout + proc.stderr)
        self.assertIn("receipt_not_passed", proc.stdout)
        self.assertEqual(self.gh_calls(), [])
        self.assertEqual(self.gh_state()["releases"], {})

    def test_verification_not_passed_blocks(self):
        mirror = self.copy_mirror()
        report = json.loads((mirror / VERIFICATION_NAME).read_text())
        report["status"] = "failed"
        (mirror / VERIFICATION_NAME).write_text(json.dumps(report))
        proc = self.run_publisher("--publish", mirror=mirror)
        self.assertEqual(proc.returncode, 2)
        self.assertIn("verification_not_passed", proc.stdout)
        self.assertEqual(self.gh_calls(), [])

    def test_missing_run_coverage_blocks(self):
        mirror = self.copy_mirror()
        report = json.loads((mirror / VERIFICATION_NAME).read_text())
        report["runs"] = report["runs"][:-1]
        (mirror / VERIFICATION_NAME).write_text(json.dumps(report))
        receipt = json.loads((mirror / RECEIPT_NAME).read_text())
        receipt["gate"]["runs"] = receipt["gate"]["runs"][:-1]
        receipt["gate"]["coverage"] = receipt["gate"]["coverage"][:-1]
        receipt["gate"]["n_runs"] = 9
        (mirror / RECEIPT_NAME).write_text(json.dumps(receipt))
        proc = self.run_publisher("--publish", mirror=mirror)
        self.assertEqual(proc.returncode, 2)
        self.assertIn("coverage_mismatch", proc.stdout)
        self.assertEqual(self.gh_calls(), [])

    def test_archive_sha_mismatch_blocks(self):
        mirror = self.copy_mirror()
        receipt = json.loads((mirror / RECEIPT_NAME).read_text())
        receipt["archive_sha256"] = "0" * 64
        (mirror / RECEIPT_NAME).write_text(json.dumps(receipt))
        proc = self.run_publisher("--publish", mirror=mirror)
        self.assertEqual(proc.returncode, 2)
        self.assertIn("archive_sha256_mismatch", proc.stdout)
        self.assertEqual(self.gh_calls(), [])

    def test_tampered_archive_blocks(self):
        mirror = self.copy_mirror()
        archive = mirror / ARCHIVE_NAME
        archive.write_bytes(archive.read_bytes() + b"tampered\n")
        proc = self.run_publisher("--publish", mirror=mirror)
        self.assertEqual(proc.returncode, 2)
        self.assertIn("archive_sha256_mismatch", proc.stdout)
        self.assertEqual(self.gh_calls(), [])

    def test_duplicate_run_rows_block(self):
        mirror = self.copy_mirror()
        report = json.loads((mirror / VERIFICATION_NAME).read_text())
        report["runs"].append(dict(report["runs"][-1]))
        (mirror / VERIFICATION_NAME).write_text(json.dumps(report))
        proc = self.run_publisher("--publish", mirror=mirror)
        self.assertEqual(proc.returncode, 2)
        self.assertIn("verification_run_count_mismatch", proc.stdout)
        self.assertIn("duplicate_run", proc.stdout)
        self.assertEqual(self.gh_calls(), [])

    def test_ten_rows_with_duplicate_run_id_blocks(self):
        mirror = self.copy_mirror()
        report = json.loads((mirror / VERIFICATION_NAME).read_text())
        report["runs"][1] = dict(report["runs"][0])
        (mirror / VERIFICATION_NAME).write_text(json.dumps(report))
        proc = self.run_publisher("--publish", mirror=mirror)
        self.assertEqual(proc.returncode, 2)
        self.assertIn("duplicate_run", proc.stdout)
        self.assertIn("verification_coverage_mismatch", proc.stdout)
        self.assertEqual(self.gh_calls(), [])

    def test_sensitive_archive_blocks_even_with_consistent_checksums(self):
        mirror = self.copy_mirror()
        archive = mirror / ARCHIVE_NAME
        with zipfile.ZipFile(archive) as source:
            members = {name: source.read(name) for name in source.namelist()}
        victim = "f0_lora_r16_s0/finetune_results.tsv"
        members[victim] += b"owner=liucunyu\n"
        manifest = json.loads(members["MANIFEST.json"])
        for entry in manifest["runs"]:
            for record in entry["files"]:
                rel = entry["run"] + "/" + record["path"]
                record["bytes"] = len(members[rel])
                record["sha256"] = hashlib.sha256(members[rel]).hexdigest()
        members["MANIFEST.json"] = (json.dumps(manifest, indent=2) + "\n").encode()
        members["SHA256SUMS"] = ("\n".join(
            "%s  %s" % (hashlib.sha256(members[name]).hexdigest(), name)
            for name in sorted(members) if name != "SHA256SUMS") + "\n").encode()
        rebuilt = mirror / "rebuilt.zip"
        with zipfile.ZipFile(rebuilt, "w", compression=zipfile.ZIP_DEFLATED) as target:
            for name in sorted(members):
                target.writestr(name, members[name])
        rebuilt.replace(archive)
        receipt = json.loads((mirror / RECEIPT_NAME).read_text())
        receipt["archive_sha256"] = hashlib.sha256(archive.read_bytes()).hexdigest()
        receipt["archive_bytes"] = archive.stat().st_size
        (mirror / RECEIPT_NAME).write_text(json.dumps(receipt))
        proc = self.run_publisher("--publish", mirror=mirror)
        self.assertEqual(proc.returncode, 2, proc.stdout + proc.stderr)
        self.assertIn("archive_sensitive_scan_failed", proc.stdout)
        self.assertEqual(self.gh_calls(), [])
        self.assertEqual(self.gh_state()["releases"], {})


class StandaloneSanitizationTest(PublisherFixture):
    def test_standalone_json_assets_are_sanitized_before_publish(self):
        mirror = self.copy_mirror()
        receipt_path = mirror / RECEIPT_NAME
        verification_path = mirror / VERIFICATION_NAME
        receipt = json.loads(receipt_path.read_text())
        verification = json.loads(verification_path.read_text())
        marker = "/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/example"
        receipt["public_note"] = marker
        verification["public_note"] = marker
        verification_path.write_text(json.dumps(verification))
        receipt["gate"]["verification_sha256"] = sha256_file(verification_path)
        receipt_path.write_text(json.dumps(receipt))
        original_receipt = receipt_path.read_bytes()
        original_verification = verification_path.read_bytes()

        proc = self.run_publisher("--publish", mirror=mirror)
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        release = self.gh_state()["releases"]["e1-final-predictions-test"]
        assets = {asset["name"]: base64.b64decode(asset["b64"]) for asset in release["assets"]}
        for name in (RECEIPT_NAME, VERIFICATION_NAME):
            self.assertNotIn(marker.encode(), assets[name])
            self.assertIn(b"<CLUSTER_ROOT>", assets[name])
        self.assertEqual(receipt_path.read_bytes(), original_receipt)
        self.assertEqual(verification_path.read_bytes(), original_verification)
        published = json.loads((self.out_dir / pub.PUBLISH_RECEIPT_NAME).read_text())
        self.assertGreaterEqual(published["sanitization"]["total_replacements"], 2)
        self.assertEqual(set(published["sanitization"]["files_modified"]),
                         {RECEIPT_NAME, VERIFICATION_NAME})


class TagTest(PublisherFixture):
    def test_invalid_tags_block_before_any_call(self):
        for tag in ["bad tag", "-leading", "foo..bar", "x.lock", "a/b", "tag;", ""]:
            proc = self.run_publisher("--publish", "--tag=" + tag)
            self.assertEqual(proc.returncode, 2, tag + "\n" + proc.stdout + proc.stderr)
            self.assertIn("invalid_tag", proc.stdout)
            self.assertEqual(self.gh_calls(), [])
            self.assertEqual(self.git_calls(), [])
            self.assertEqual(self.gh_state()["releases"], {})

    def test_default_style_tag_accepted(self):
        proc = self.run_publisher("--tag", "e1-final-predictions-20261206")
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)


class TargetTest(PublisherFixture):
    def test_target_mismatch_blocks_publish(self):
        proc = self.run_publisher("--publish", git_remote="b" * 40)
        self.assertEqual(proc.returncode, 2)
        self.assertIn("target_branch_mismatch", proc.stdout)
        self.assertEqual(self.gh_calls(), [])
        self.assertEqual(self.gh_state()["releases"], {})

    def test_target_mismatch_blocks_dry_run(self):
        proc = self.run_publisher(git_remote="b" * 40)
        self.assertEqual(proc.returncode, 2)
        self.assertIn("target_branch_mismatch", proc.stdout)
        self.assertFalse(self.out_dir.exists())

    def test_missing_target_branch_blocks(self):
        proc = self.run_publisher("--publish", git_remote="")
        self.assertEqual(proc.returncode, 2)
        self.assertIn("target_branch_missing", proc.stdout)
        self.assertEqual(self.gh_calls(), [])

    def test_create_passes_target_and_receipt_records_commit(self):
        proc = self.run_publisher("--publish")
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        creates = [call for call in self.gh_calls() if call[:2] == ["release", "create"]]
        self.assertEqual(len(creates), 1)
        index = creates[0].index("--target")
        self.assertEqual(creates[0][index + 1], "main")
        ls_remote = [call for call in self.git_calls() if call[:2] == ["ls-remote", "origin"]]
        self.assertEqual(ls_remote, [["ls-remote", "origin", "refs/heads/main"]])
        receipt = json.loads((self.out_dir / pub.PUBLISH_RECEIPT_NAME).read_text())
        self.assertEqual(receipt["target"], "main")
        self.assertEqual(receipt["target_commit"], "a" * 40)

    def test_custom_target_branch(self):
        proc = self.run_publisher("--publish", "--target", "release-2026")
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        creates = [call for call in self.gh_calls() if call[:2] == ["release", "create"]]
        index = creates[0].index("--target")
        self.assertEqual(creates[0][index + 1], "release-2026")
        ls_remote = [call for call in self.git_calls() if call[:2] == ["ls-remote", "origin"]]
        self.assertEqual(ls_remote, [["ls-remote", "origin", "refs/heads/release-2026"]])
        receipt = json.loads((self.out_dir / pub.PUBLISH_RECEIPT_NAME).read_text())
        self.assertEqual(receipt["target"], "release-2026")


class DryRunTest(PublisherFixture):
    def test_default_dry_run_writes_nothing_and_creates_no_release(self):
        proc = self.run_publisher()
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        plan = json.loads(proc.stdout)
        self.assertEqual(plan["mode"], "dry_run")
        self.assertFalse(plan["release_exists"])
        self.assertEqual([entry["action"] for entry in plan["assets"]], ["create"] * 4)
        self.assertIn(ARCHIVE_NAME, plan["sha256sums"])
        self.assertIn(VERIFICATION_NAME, plan["sha256sums"])
        self.assertIn(RECEIPT_NAME, plan["sha256sums"])
        self.assertNotIn(pub.SHA256SUMS_NAME, plan["sha256sums"])
        self.assertFalse(self.out_dir.exists())
        self.assertEqual(self.gh_state()["releases"], {})
        for call in self.gh_calls():
            self.assertNotIn("create", call[:2])
            self.assertNotIn("upload", call[:2])

    def test_publish_and_dry_run_flags_conflict(self):
        proc = self.run_publisher("--publish", "--dry-run")
        self.assertEqual(proc.returncode, 2)
        self.assertIn("mutually exclusive", proc.stderr)


class PublishTest(PublisherFixture):
    def test_publish_creates_release_and_verifiable_assets(self):
        proc = self.run_publisher("--publish")
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        plan = json.loads(proc.stdout)
        self.assertEqual(plan["mode"], "publish")
        self.assertTrue(plan["post_publish_checksums_verified"])
        release = self.gh_state()["releases"]["e1-final-predictions-test"]
        self.assertEqual(sorted(asset["name"] for asset in release["assets"]),
                         sorted([ARCHIVE_NAME, VERIFICATION_NAME, RECEIPT_NAME,
                                 pub.SHA256SUMS_NAME]))
        for asset in release["assets"]:
            local = self.mirror / asset["name"]
            if asset["name"] == pub.SHA256SUMS_NAME:
                local = self.out_dir / pub.SHA256SUMS_NAME
            self.assertEqual(base64.b64decode(asset["b64"]), local.read_bytes())
        sums = (self.out_dir / pub.SHA256SUMS_NAME).read_text()
        for line in sums.splitlines():
            digest, _, name = line.partition("  ")
            self.assertEqual(digest, sha256_file(self.mirror / name))
        receipt = json.loads((self.out_dir / pub.PUBLISH_RECEIPT_NAME).read_text())
        self.assertEqual(receipt["status"], "passed")
        self.assertEqual(receipt["tag"], "e1-final-predictions-test")
        self.assertEqual(receipt["repo"], "test/repo")
        self.assertEqual(receipt["validation"]["n_runs"], 10)
        self.assertEqual(receipt["validation"]["archive_sha256"],
                         sha256_file(self.mirror / ARCHIVE_NAME))
        self.assertTrue(receipt["post_publish_checksums_verified"])
        for call in self.gh_calls():
            self.assertNotIn("--clobber", call)

    def test_rerun_is_idempotent(self):
        self.assertEqual(self.run_publisher("--publish").returncode, 0)
        before = self.state_path.read_text()
        self.log_path.write_text("")
        proc = self.run_publisher("--publish")
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        plan = json.loads(proc.stdout)
        self.assertEqual([entry["action"] for entry in plan["assets"]],
                         ["already_present"] * 4)
        self.assertEqual(self.state_path.read_text(), before)
        for call in self.gh_calls():
            self.assertNotIn("create", call[:2])
            self.assertNotIn("upload", call[:2])

    def test_partial_release_uploads_only_missing_assets(self):
        release = {"tagName": "e1-final-predictions-test", "isDraft": False,
                   "url": "https://example.test/releases/e1-final-predictions-test",
                   "assets": []}
        data = (self.mirror / ARCHIVE_NAME).read_bytes()
        release["assets"].append({"name": ARCHIVE_NAME, "size": len(data),
                                  "contentType": "application/octet-stream",
                                  "b64": base64.b64encode(data).decode()})
        self.state_path.write_text(json.dumps({"releases": {"e1-final-predictions-test": release}}))
        proc = self.run_publisher("--publish")
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        plan = json.loads(proc.stdout)
        actions = {entry["name"]: entry["action"] for entry in plan["assets"]}
        self.assertEqual(actions[ARCHIVE_NAME], "already_present")
        for name in (VERIFICATION_NAME, RECEIPT_NAME, pub.SHA256SUMS_NAME):
            self.assertEqual(actions[name], "upload")
        uploads = [call for call in self.gh_calls() if call[:2] == ["release", "upload"]]
        self.assertEqual(len(uploads), 1)
        files = [token for token in uploads[0][3:] if token not in ("--repo", "test/repo")]
        self.assertEqual(sorted(Path(file).name for file in files),
                         sorted([VERIFICATION_NAME, RECEIPT_NAME, pub.SHA256SUMS_NAME]))
        self.assertEqual(len(self.gh_state()["releases"]["e1-final-predictions-test"]["assets"]), 4)

    def test_conflicting_remote_asset_fails_without_overwrite(self):
        self.assertEqual(self.run_publisher("--publish").returncode, 0)
        state = self.gh_state()
        assets = state["releases"]["e1-final-predictions-test"]["assets"]
        for asset in assets:
            if asset["name"] == ARCHIVE_NAME:
                asset["b64"] = base64.b64encode(b"different remote content").decode()
                asset["size"] = len(b"different remote content")
        self.state_path.write_text(json.dumps(state))
        before = self.state_path.read_text()
        proc = self.run_publisher("--publish")
        self.assertEqual(proc.returncode, 3, proc.stdout + proc.stderr)
        self.assertIn("conflict", proc.stdout)
        self.assertIn(ARCHIVE_NAME, proc.stdout)
        self.assertEqual(self.state_path.read_text(), before)
        for call in self.gh_calls():
            self.assertNotIn("upload", call[:2])
            self.assertNotIn("--clobber", call)


class HelpersTest(unittest.TestCase):
    def test_default_tag_format(self):
        tag = pub.default_tag()
        self.assertTrue(tag.startswith("e1-final-predictions-"))
        self.assertEqual(len(tag), len("e1-final-predictions-") + 8)
        self.assertTrue(tag[-8:].isdigit())

    def test_sha256sums_format(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "b.txt").write_bytes(b"beta")
            (root / "a.txt").write_bytes(b"alpha")
            staged = {"b.txt": root / "b.txt", "a.txt": root / "a.txt"}
            text = pub.build_sha256sums(staged)
            lines = text.splitlines()
            self.assertEqual([line.split("  ")[1] for line in lines], ["a.txt", "b.txt"])
            for line in lines:
                digest, _, name = line.partition("  ")
                self.assertEqual(digest, sha256_file(staged[name]))


if __name__ == "__main__":
    unittest.main()