import gzip
import json
import subprocess
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

import e1_finetune_compact_release as pack
from e1_continuation_finalizer import verify_archive

CODE_DIR = Path(__file__).resolve().parent
PACKAGER = CODE_DIR / "e1_finetune_compact_release.py"

CLUSTER = "/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap"
CODE = "/home/ProxyFunctionGap"
HOST = "ZDLg6Y"


def make_sensitive_run(root, name):
    run = root / name
    run.mkdir(parents=True)
    (run / "finetune_config.json").write_text(json.dumps(
        {"run_root": CLUSTER + "/RARESeq/e1/" + name, "code_dir": CODE + "/code_rareseq",
         "host": HOST}))
    (run / "finetune_eval_config.json").write_text(json.dumps({"eval_root": CLUSTER + "/eval"}))
    (run / "finetune_validation_results.tsv").write_text("path\tvalue\n" + CLUSTER + "/x\t1\n")
    (run / "finetune_results.tsv").write_text("run\thost\n%s\t%s\n" % (name, HOST))
    predictions = "id\tscore\tsource\nseq1\t0.5\t" + CLUSTER + "/pred\n"
    (run / "finetune_test_predictions.tsv.gz").write_bytes(
        gzip.compress(predictions.encode("utf-8"), mtime=0))
    (run / "split_audit.tsv").write_text("audit\tok\n")
    (run / "pre_retention_verification.json").write_text(json.dumps(
        {"status": "passed", "root": CODE}))
    return run


def make_clean_run(root, name):
    run = root / name
    run.mkdir(parents=True)
    (run / "finetune_config.json").write_text(json.dumps({"run_root": "run/" + name}))
    (run / "finetune_eval_config.json").write_text(json.dumps({"eval_root": "eval"}))
    (run / "finetune_validation_results.tsv").write_text("path\tvalue\nx\t1\n")
    (run / "finetune_results.tsv").write_text("run\tscore\n%s\t0.5\n" % name)
    (run / "finetune_test_predictions.tsv.gz").write_bytes(
        gzip.compress(b"id\tscore\nseq1\t0.5\n", mtime=0))
    (run / "split_audit.tsv").write_text("audit\tok\n")
    return run


def make_report(root, names):
    return {"status": "passed", "require_eval": True,
            "runs": [{"run": str(root / name), "mode": "lora", "fold": "0", "seed": 0,
                      "train_passed": True, "eval_passed": True} for name in names]}


def run_packager(root, report, out):
    verification = root / "verification.json"
    verification.write_text(json.dumps(report))
    return subprocess.run(
        [sys.executable, str(PACKAGER), "--verification", str(verification), "--out", str(out)],
        capture_output=True, text=True, cwd=CODE_DIR)


class SanitizationTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)

    def tearDown(self):
        self.temporary.cleanup()

    def test_sanitizes_text_and_gz_and_records_counts(self):
        make_sensitive_run(self.root, "f0_lora_r16_s0")
        out = self.root / "release.zip"
        proc = run_packager(self.root, make_report(self.root, ["f0_lora_r16_s0"]), out)
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        report = json.loads(proc.stdout)
        self.assertEqual(report["post_package_scan"], "passed")
        self.assertEqual(report["sanitization"]["replacements"],
                         {"<CLUSTER_ROOT>": 4, "<CODE_ROOT>": 2, "<CLUSTER_HOST>": 2})
        self.assertEqual(report["sanitization"]["total_replacements"], 8)
        self.assertEqual(len(report["sanitization"]["files_modified"]), 6)
        pack.scan_archive(out)
        with zipfile.ZipFile(out) as archive:
            config = json.loads(archive.read("f0_lora_r16_s0/finetune_config.json"))
            self.assertEqual(config["run_root"], "<CLUSTER_ROOT>/RARESeq/e1/f0_lora_r16_s0")
            self.assertEqual(config["code_dir"], "<CODE_ROOT>/code_rareseq")
            self.assertEqual(config["host"], "<CLUSTER_HOST>")
            results = archive.read("f0_lora_r16_s0/finetune_results.tsv").decode()
            self.assertIn("<CLUSTER_HOST>", results)
            gz_payload = archive.read("f0_lora_r16_s0/finetune_test_predictions.tsv.gz")
            inner = gzip.decompress(gz_payload).decode("utf-8")
            self.assertEqual(inner, "id\tscore\tsource\nseq1\t0.5\t<CLUSTER_ROOT>/pred\n")
            manifest = json.loads(archive.read("MANIFEST.json"))
            self.assertEqual(manifest["sanitization"]["total_replacements"], 8)
        verified = verify_archive(out, ["f0_lora_r16_s0"])
        self.assertTrue(verified["checksums_verified"])

    def test_clean_gz_bytes_unchanged_and_zero_counts(self):
        run = make_clean_run(self.root, "f0_lora_r16_s0")
        original_gz = (run / "finetune_test_predictions.tsv.gz").read_bytes()
        out = self.root / "release.zip"
        proc = run_packager(self.root, make_report(self.root, ["f0_lora_r16_s0"]), out)
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        report = json.loads(proc.stdout)
        self.assertEqual(report["sanitization"]["total_replacements"], 0)
        self.assertEqual(report["sanitization"]["files_modified"], [])
        with zipfile.ZipFile(out) as archive:
            self.assertEqual(
                archive.read("f0_lora_r16_s0/finetune_test_predictions.tsv.gz"), original_gz)

    def test_bare_username_fails_closed(self):
        run = make_sensitive_run(self.root, "f0_lora_r16_s0")
        config = json.loads((run / "finetune_config.json").read_text())
        config["owner"] = "liucunyu"
        (run / "finetune_config.json").write_text(json.dumps(config))
        out = self.root / "release.zip"
        proc = run_packager(self.root, make_report(self.root, ["f0_lora_r16_s0"]), out)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("sensitive content", proc.stderr)
        self.assertIn("liucunyu", proc.stderr)

    def test_source_run_files_untouched(self):
        run = make_sensitive_run(self.root, "f0_lora_r16_s0")
        before = (run / "finetune_config.json").read_bytes()
        out = self.root / "release.zip"
        proc = run_packager(self.root, make_report(self.root, ["f0_lora_r16_s0"]), out)
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertEqual((run / "finetune_config.json").read_bytes(), before)
        self.assertIn(CLUSTER.encode(), before)

    def test_scan_archive_detects_plain_and_gz_tokens(self):
        plain = self.root / "plain.zip"
        with zipfile.ZipFile(plain, "w") as archive:
            archive.writestr("notes.txt", "host=" + HOST + "\n")
        with self.assertRaises(ValueError):
            pack.scan_archive(plain)
        compressed = self.root / "compressed.zip"
        with zipfile.ZipFile(compressed, "w") as archive:
            archive.writestr("inner.tsv.gz", gzip.compress(
                ("path\t" + CLUSTER + "\n").encode("utf-8"), mtime=0))
        with self.assertRaises(ValueError):
            pack.scan_archive(compressed)
        clean = self.root / "clean.zip"
        with zipfile.ZipFile(clean, "w") as archive:
            archive.writestr("inner.tsv.gz", gzip.compress(b"path\tok\n", mtime=0))
            archive.writestr("MANIFEST.json", "{}")
        pack.scan_archive(clean)


if __name__ == "__main__":
    unittest.main()