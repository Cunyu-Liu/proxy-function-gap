#!/usr/bin/env python3
import io
import json
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent))
import icml2027_anonymous_bundle as b

REPO_ROOT = Path(__file__).resolve().parent.parent


class SanitizeTest(unittest.TestCase):
    def test_tenant_prefix_variants(self):
        for user in ("liucunyu", "USER"):
            data = f"/teams/HoulabData_1788502323/{user}/ProxyFunctionGap/RARESeq/e1".encode()
            out, counts = b.sanitize_bytes(data)
            self.assertEqual(out, b"<CLUSTER_ROOT>/anonymous/RARESeq/e1")
            self.assertEqual(sum(counts.values()), 1)

    def test_username_github_host(self):
        data = (b"/home/cunyuliu/rareseq/logs\n"
                b"https://github.com/Cunyu-Liu/proxy-function-gap/x\n"
                b"root@px2-jcy.matpool.com\n")
        out, _ = b.sanitize_bytes(data)
        self.assertIn(b"/home/anonymous/rareseq/logs", out)
        self.assertIn(b"https://anonymous.example/repository/x", out)
        self.assertIn(b"anonymous@<CLUSTER_HOST>", out)
        self.assertNotIn(b"matpool", out)

    def test_run_id_suffix(self):
        data = (b"E6-ood-metric-recompute-v2-20261125-072246-ZDLg6Y\n"
                b"E5-parclip-contract-p20-20261125-{065228,065619,065953}-ZDLg6Y\n")
        out, counts = b.sanitize_bytes(data)
        self.assertEqual(counts.get("-ZDLg6Y"), 2)
        self.assertNotIn(b"ZDLg6Y", out)
        self.assertIn(b"072246-<CLUSTER_HOST>", out)
        self.assertIn(b"{065228,065619,065953}-<CLUSTER_HOST>", out)
        self.assertEqual(b.scan_payload(out, "r.tsv", {}), {})

    def test_idempotent_and_no_residual(self):
        data = b"/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq /home/cunyuliu"
        once, _ = b.sanitize_bytes(data)
        twice, counts = b.sanitize_bytes(once)
        self.assertEqual(once, twice)
        self.assertEqual(counts, {})
        self.assertEqual(b.scan_payload(once, "x.py", {}), {})


class ScanTest(unittest.TestCase):
    def test_detects_identity_classes(self):
        cases = {
            "liucunyu": b"path /teams/liucunyu/x",
            "zhejiang": b"Zhejiang University",
            "浙江大学": "浙江大学".encode(),
            "/users/": b"/Users/liucunyu/Documents",
            "matpool": b"ssh root@px2-jcy.matpool.com",
            "zdlg6y": b"E6-ood-metric-recompute-v2-20261125-072246-ZDLg6Y",
            "email": b"contact: someone@realab.edu",
        }
        for token, payload in cases.items():
            hits = b.scan_payload(payload, "f.py", {})
            self.assertTrue(hits, token)

    def test_clean_payload(self):
        self.assertEqual(b.scan_payload(b"<CLUSTER_ROOT>/anonymous/RARESeq", "f.py", {}), {})

    def test_placeholder_email_allowed(self):
        self.assertEqual(b.scan_payload(b"anonymous@<CLUSTER_HOST> a@anonymous.example", "f.md", {}), {})

    def test_nested_zip_detected(self):
        inner = io.BytesIO()
        with zipfile.ZipFile(inner, "w") as z:
            z.writestr("deep.txt", b"liucunyu was here")
        outer = io.BytesIO()
        with zipfile.ZipFile(outer, "w") as z:
            z.writestr("results/predictions.zip", inner.getvalue())
        hits = b.scan_payload(outer.getvalue(), "bundle.zip", {})
        self.assertIn("liucunyu", hits)


class ManifestTest(unittest.TestCase):
    def test_format_sorted_and_hashes(self):
        entries = {"b.tsv": b"BBB", "a/sub.json": b"AAA"}
        text = b.make_manifest(entries).decode()
        lines = text.splitlines()
        self.assertEqual([l.split("  ./")[1] for l in lines], ["a/sub.json", "b.tsv"])
        for line in lines:
            sha, rel = line.split("  ./")
            self.assertEqual(sha, b.sha256_bytes(entries[rel]))
        self.assertTrue(text.endswith("\n"))


class ZipTest(unittest.TestCase):
    def setUp(self):
        self.entries = {"code/a.py": b"x = 1\n", "results/r.tsv": b"a\tb\n",
                        "results/MANIFEST.sha256": b.make_manifest({"r.tsv": b"a\tb\n"}),
                        "README.md": b"# readme\n"}

    def test_deterministic_and_structure(self):
        with tempfile.TemporaryDirectory() as tmp:
            p1, p2 = Path(tmp) / "one.zip", Path(tmp) / "two.zip"
            b.write_deterministic_zip(self.entries, p1)
            b.write_deterministic_zip(self.entries, p2)
            self.assertEqual(p1.read_bytes(), p2.read_bytes())
            with zipfile.ZipFile(p1) as z:
                names = z.namelist()
                self.assertEqual(names, sorted(names))
                self.assertTrue(all(n.startswith("icml2027_anonymous/") for n in names))
                self.assertEqual({i.date_time for i in z.infolist()}, {b.FIXED_DATE_TIME})
                self.assertIn("icml2027_anonymous/", names)
                self.assertIn("icml2027_anonymous/code/", names)
                self.assertEqual(z.read("icml2027_anonymous/code/a.py"), b"x = 1\n")
            problems, py_errors = b.verify_archive(p1, self.entries)
            self.assertEqual(problems, [])
            self.assertEqual(py_errors, [])


class EndToEndTest(unittest.TestCase):
    def _fixture(self, root):
        repo, source = root / "repo", root / "source"
        (repo / "code_rareseq").mkdir(parents=True)
        (repo / "figures").mkdir()
        (repo / "E1" / "results").mkdir(parents=True)
        (repo / "manuscript").mkdir()
        source.mkdir()
        (repo / "code_rareseq" / "included.py").write_text(
            'ROOT = "/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq"\n')
        (repo / "code_rareseq" / "excluded.py").write_text("x = 1\n")
        (repo / "figures" / "fig.py").write_text("print('fig')\n")
        (repo / "figures" / "f.svg").write_text("<svg></svg>\n")
        (repo / "E1" / "results" / "r.tsv").write_text(
            "out\t/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq"
            "\tE6-ood-metric-recompute-v2-20261125-072246-ZDLg6Y\n")
        (repo / "ENV.md").write_text("# env\n")
        (source / "README.md").write_text("# anonymous bundle\n")
        return repo, source

    def _patches(self):
        return [
            mock.patch.object(b, "CODE_EXCLUDE", {"excluded.py"}),
            mock.patch.object(b, "FIGURE_CODE_SCRIPT", ("code/fig.py", "figures/fig.py")),
            mock.patch.object(b, "RESULT_SELECTION", [("results/r.tsv", "E1/results/r.tsv")]),
            mock.patch.object(b, "FIGURE_SELECTION", [("figures/f.svg", "figures/f.svg")]),
            mock.patch.object(b, "ENVIRONMENT_REPO_REL", "ENV.md"),
        ]

    def test_build_passed(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            repo, source = self._fixture(root)
            out = root / "out.zip"
            for patch in self._patches():
                patch.start()
            try:
                receipt = b.build_bundle(repo, source, out)
            finally:
                mock.patch.stopall()
            self.assertEqual(receipt["status"], "passed")
            self.assertTrue(receipt["identity_scan"]["passed"])
            self.assertEqual(receipt["result_files"], 1)
            self.assertEqual(receipt["code_files"], 2)
            self.assertEqual(receipt["sanitize_replacements"].get(
                "/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap"), 2)
            self.assertEqual(receipt["sanitize_replacements"].get("-ZDLg6Y"), 1)
            with zipfile.ZipFile(out) as z:
                names = z.namelist()
                self.assertIn("icml2027_anonymous/code/included.py", names)
                self.assertNotIn("icml2027_anonymous/code/excluded.py", names)
                self.assertIn(b"<CLUSTER_ROOT>/anonymous",
                              z.read("icml2027_anonymous/code/included.py"))
                result = z.read("icml2027_anonymous/results/r.tsv")
                self.assertIn(b"072246-<CLUSTER_HOST>", result)
                self.assertNotIn(b"ZDLg6Y", result)
                self.assertIn("icml2027_anonymous/results/MANIFEST.sha256", names)
            self.assertTrue((root / "out_receipt.json").is_file())
            saved = json.loads((root / "out_receipt.json").read_text())
            self.assertEqual(saved["output_sha256"], receipt["output_sha256"])

    def test_identity_leak_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            repo, source = self._fixture(root)
            (source / "README.md").write_text("contact someone@realab.edu\n")
            for patch in self._patches():
                patch.start()
            try:
                receipt = b.build_bundle(repo, source, root / "out.zip")
            finally:
                mock.patch.stopall()
            self.assertEqual(receipt["status"], "failed")
            self.assertIn("email", receipt["identity_scan"]["hits"])

    def test_refuses_frozen_target(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            repo, source = self._fixture(root)
            frozen = repo / b.FROZEN_MANUSCRIPT_ZIP
            frozen.write_bytes(b"PK")
            with self.assertRaises(ValueError):
                b.build_bundle(repo, source, frozen)

    def test_refuses_existing_without_force(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            repo, source = self._fixture(root)
            out = root / "out.zip"
            out.write_bytes(b"existing")
            for patch in self._patches():
                patch.start()
            try:
                with self.assertRaises(FileExistsError):
                    b.build_bundle(repo, source, out)
                receipt = b.build_bundle(repo, source, out, force=True)
            finally:
                mock.patch.stopall()
            self.assertEqual(receipt["status"], "passed")


class FinalReleaseTest(unittest.TestCase):
    CONT_DIR = "E1_强基线/results/e1_rnafm_finetune_strict3train_p20"

    def _setup(self, root, receipt="passed", verification="passed",
               write_receipt=True, write_verification=True):
        repo, source = EndToEndTest._fixture(self, root)
        if write_receipt or write_verification:
            cont = repo / self.CONT_DIR
            cont.mkdir(parents=True, exist_ok=True)
            if write_receipt:
                (cont / "continuation_compact_release_receipt.json").write_text(
                    json.dumps({"status": receipt}))
            if write_verification:
                (cont / "continuation_verification.json").write_text(
                    json.dumps({"status": verification}))
        return repo, source

    def _build(self, root, **kwargs):
        repo, source = self._setup(root, **kwargs)
        for patch in EndToEndTest._patches(self):
            patch.start()
        try:
            return b.build_bundle(repo, source, root / "out.zip"), root / "out.zip"
        finally:
            mock.patch.stopall()

    def test_included_when_both_passed(self):
        with tempfile.TemporaryDirectory() as tmp:
            receipt, out = self._build(Path(tmp))
            self.assertTrue(receipt["final_release_included"])
            self.assertEqual(receipt["result_files"], 3)
            with zipfile.ZipFile(out) as z:
                names = z.namelist()
                self.assertIn("icml2027_anonymous/results/e1_final_release/receipt.json", names)
                self.assertIn("icml2027_anonymous/results/e1_final_release/verification.json", names)
                man = z.read("icml2027_anonymous/results/MANIFEST.sha256").decode()
                self.assertIn("./e1_final_release/receipt.json", man)
                self.assertIn("./e1_final_release/verification.json", man)

    def test_absent_keeps_content(self):
        with tempfile.TemporaryDirectory() as tmp:
            receipt, out = self._build(Path(tmp), write_receipt=False, write_verification=False)
            self.assertFalse(receipt["final_release_included"])
            self.assertEqual(receipt["result_files"], 1)
            with zipfile.ZipFile(out) as z:
                self.assertFalse(any("e1_final_release" in n for n in z.namelist()))

    def test_not_passed_excluded(self):
        with tempfile.TemporaryDirectory() as tmp:
            receipt, _ = self._build(Path(tmp), verification="failed")
            self.assertFalse(receipt["final_release_included"])
            self.assertEqual(receipt["result_files"], 1)

    def test_partial_missing_excluded(self):
        with tempfile.TemporaryDirectory() as tmp:
            receipt, _ = self._build(Path(tmp), write_verification=False)
            self.assertFalse(receipt["final_release_included"])
            self.assertEqual(receipt["result_files"], 1)


class SelectionIntegrityTest(unittest.TestCase):
    def test_default_sources_exist(self):
        if not (REPO_ROOT / "code_rareseq").is_dir():
            self.skipTest("authoritative repo not present")
        missing = [rel for _, rel in b.RESULT_SELECTION + b.FIGURE_SELECTION
                   if not (REPO_ROOT / rel).is_file()]
        if not (REPO_ROOT / b.FIGURE_CODE_SCRIPT[1]).is_file():
            missing.append(b.FIGURE_CODE_SCRIPT[1])
        self.assertEqual(missing, [])
        self.assertTrue((REPO_ROOT / b.ENVIRONMENT_REPO_REL).is_file())
        source = REPO_ROOT / b.DEFAULT_SOURCE_REL
        if source.is_dir():
            self.assertTrue((source / b.README_SOURCE_REL).is_file())


if __name__ == "__main__":
    unittest.main()