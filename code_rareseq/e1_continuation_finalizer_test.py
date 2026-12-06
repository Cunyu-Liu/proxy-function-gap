import json
import subprocess
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

import e1_continuation_finalizer as fin

CODE_DIR = Path(__file__).resolve().parent
PACKAGER = CODE_DIR / "e1_finetune_compact_release.py"
FINALIZER = CODE_DIR / "e1_continuation_finalizer.py"

CONTRACT = [
    ("f0_lora_r16_s0", "lora", 0, 0),
    ("f0_lora_s1", "lora", 0, 1),
    ("f0_lora_s2", "lora", 0, 2),
    ("f0_fullprobe_s0", "full", 0, 0),
    ("f0_fullprobe_s1", "full", 0, 1),
    ("f0_fullprobe_s2", "full", 0, 2),
    ("f1_lora_s0", "lora", 1, 0),
    ("f2_lora_s0", "lora", 2, 0),
    ("f3_lora_s0", "lora", 3, 0),
    ("f4_lora_s0", "lora", 4, 0),
]

RUN_FILES = [
    "finetune_config.json",
    "finetune_eval_config.json",
    "finetune_validation_results.tsv",
    "finetune_results.tsv",
    "finetune_test_predictions.tsv.gz",
    "split_audit.tsv",
    "pre_retention_verification.json",
]


def make_run(root, name):
    run = root / name
    run.mkdir(parents=True)
    for index, filename in enumerate(RUN_FILES):
        (run / filename).write_bytes(("%s:%s:%d\n" % (name, filename, index)).encode())
    return run


def make_report(root, entries=CONTRACT, eval_passed=True):
    return {
        "status": "passed",
        "require_eval": True,
        "require_independent_validation": False,
        "runs": [
            {"run": str(root / name), "mode": mode, "fold": str(fold), "seed": seed,
             "lora_r": 16, "n_tasks": 1, "train_passed": True, "eval_passed": eval_passed}
            for name, mode, fold, seed in entries
        ],
    }


def build_archive(root, report, out):
    verification = root / "continuation_verification.json"
    verification.write_text(json.dumps(report))
    proc = subprocess.run([sys.executable, str(PACKAGER), "--verification", str(verification),
                           "--out", str(out)], capture_output=True, text=True, cwd=CODE_DIR)
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr)
    return verification


class GateTest(unittest.TestCase):
    def test_requires_terminal_token_and_passed_report(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            report = make_report(root)
            self.assertTrue(fin.evaluate_gate("ALL_DONE 2026-12-06T00:00:00+08:00\n", report)["passed"])
            self.assertTrue(fin.evaluate_gate(
                "ALL_DONE 2026-12-06T00:00:00+08:00\nCAFA_V2_LAUNCHED 2026-12-06T00:00:01+08:00\n",
                report)["passed"])
            self.assertFalse(fin.evaluate_gate("EXPANSION_DONE 2026-12-06\n", report)["passed"])
            self.assertFalse(fin.evaluate_gate("", report)["passed"])
            self.assertFalse(fin.evaluate_gate("ALL_DONE\n", None)["passed"])
            self.assertFalse(fin.evaluate_gate("ALL_DONE\n", dict(report, status="failed"))["passed"])
            self.assertFalse(fin.evaluate_gate("ALL_DONE\n", dict(report, require_eval=False))["passed"])

    def test_requires_every_run_passed_and_full_coverage(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            self.assertFalse(fin.evaluate_gate(
                "ALL_DONE\n", make_report(root, eval_passed=False))["passed"])
            self.assertFalse(fin.evaluate_gate(
                "ALL_DONE\n", make_report(root, entries=CONTRACT[:-1]))["passed"])
            extra = CONTRACT + [("f5_lora_s0", "lora", 5, 0)]
            self.assertFalse(fin.evaluate_gate("ALL_DONE\n", make_report(root, entries=extra))["passed"])
            self.assertFalse(fin.evaluate_gate("ALL_DONE\n", make_report(root, entries=[]))["passed"])


class ArchiveTest(unittest.TestCase):
    def test_roundtrip_and_tamper_detection(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            entries = CONTRACT[:2]
            for name, _, _, _ in entries:
                make_run(root, name)
            report = make_report(root, entries=entries)
            archive_path = root / "release.zip"
            build_archive(root, report, archive_path)
            expected = [name for name, _, _, _ in entries]
            verified = fin.verify_archive(archive_path, expected)
            self.assertTrue(verified["checksums_verified"])
            self.assertIn("MANIFEST.json", verified["files"])
            self.assertIn("SHA256SUMS", verified["files"])
            self.assertEqual(verified["manifest_runs"], sorted(expected))
            with self.assertRaises(ValueError):
                fin.verify_archive(archive_path, expected + ["f0_lora_s2"])
            tampered = root / "tampered.zip"
            with zipfile.ZipFile(archive_path) as source, zipfile.ZipFile(tampered, "w") as target:
                for item in source.infolist():
                    payload = source.read(item.filename)
                    if item.filename.endswith("finetune_results.tsv"):
                        payload += b"corrupted\n"
                    target.writestr(item, payload)
            with self.assertRaises(ValueError):
                fin.verify_archive(tampered, expected)
            dropped = root / "dropped.zip"
            with zipfile.ZipFile(archive_path) as source, zipfile.ZipFile(dropped, "w") as target:
                for item in source.infolist():
                    if not item.filename.endswith("split_audit.tsv"):
                        target.writestr(item, source.read(item.filename))
            with self.assertRaises(ValueError):
                fin.verify_archive(dropped, expected)


class EndToEndLocalTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.base = Path(self.temporary.name)
        self.root = self.base / "cluster_root"
        self.root.mkdir()
        for name, _, _, _ in CONTRACT:
            make_run(self.root, name)
        self.report = make_report(self.root)
        (self.root / "continuation_verification.json").write_text(json.dumps(self.report))
        self.status = self.base / "e1_finetune_continuation.status"
        self.status.write_text("ALL_DONE 2026-12-06T00:00:00+08:00\n")
        self.mirror = self.base / "mirror"

    def tearDown(self):
        self.temporary.cleanup()

    def run_finalizer(self, *extra):
        return subprocess.run(
            [sys.executable, str(FINALIZER), "--local-mode", "--root", str(self.root),
             "--status", str(self.status), "--mirror-dir", str(self.mirror), "--once"] + list(extra),
            capture_output=True, text=True, cwd=CODE_DIR)

    def test_finalize_mirror_receipt_and_idempotent_rerun(self):
        proc = self.run_finalizer()
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        archive = self.mirror / fin.ARCHIVE_NAME
        receipt_path = self.mirror / fin.RECEIPT_NAME
        verification = self.mirror / fin.VERIFICATION_NAME
        self.assertTrue(archive.is_file() and receipt_path.is_file() and verification.is_file())
        receipt = json.loads(receipt_path.read_text())
        self.assertEqual(receipt["status"], "passed")
        self.assertTrue(receipt["checksums_verified"])
        self.assertTrue(receipt["transfer_sha256_match"])
        self.assertEqual(receipt["archive_sha256"], fin.sha256_file(archive))
        self.assertEqual(receipt["archive_bytes"], archive.stat().st_size)
        self.assertEqual(receipt["gate"]["n_runs"], 10)
        self.assertEqual(receipt["gate"]["status_token"], "ALL_DONE")
        self.assertEqual(sorted(receipt["gate"]["runs"]), sorted(name for name, _, _, _ in CONTRACT))
        self.assertFalse(receipt["adopted_existing_remote_zip"])
        fin.verify_archive(archive, receipt["gate"]["runs"])
        rerun = self.run_finalizer()
        self.assertEqual(rerun.returncode, 0, rerun.stdout + rerun.stderr)
        receipt2 = json.loads(receipt_path.read_text())
        self.assertTrue(receipt2["adopted_existing_remote_zip"])
        self.assertEqual(receipt2["archive_sha256"], receipt["archive_sha256"])

    def test_conflicting_local_mirror_stops_for_review(self):
        self.assertEqual(self.run_finalizer().returncode, 0)
        archive = self.mirror / fin.ARCHIVE_NAME
        archive.write_bytes(archive.read_bytes() + b"local divergence\n")
        proc = self.run_finalizer()
        self.assertEqual(proc.returncode, 1)
        self.assertIn("human review", proc.stdout + proc.stderr)

    def test_dry_run_writes_nothing(self):
        proc = self.run_finalizer("--dry-run")
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertIn("dry_run_plan", proc.stdout)
        self.assertFalse(self.mirror.exists())
        self.assertFalse((self.root / fin.ARCHIVE_NAME).exists())

    def test_waits_when_not_all_done(self):
        self.status.write_text("EXPANSION_DONE 2026-12-06T00:00:00+08:00\n")
        proc = self.run_finalizer()
        self.assertEqual(proc.returncode, 2)
        self.assertIn('"action": "wait"', proc.stdout)
        self.assertFalse(self.mirror.exists())
        self.assertFalse((self.root / fin.ARCHIVE_NAME).exists())


if __name__ == "__main__":
    unittest.main()