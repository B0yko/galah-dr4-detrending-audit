"""Reproducibility checks. Never write into the archived input directories."""
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "verify_audit.py"
DATA = ROOT / "data"
PDF_TEXT = ROOT / "kos2025_aa703_a104_extracted.txt"
INPUTS = [DATA / name for name in ("versions.json", "original.json.gz", "revised.json.gz", "rubidium.json.gz")]


class PackageTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)

    def verify(self, *args, flags=()):
        return subprocess.run([sys.executable, *flags, SCRIPT, *args], cwd=self.work,
                              capture_output=True, text=True, timeout=30)

    def rejected(self, result, reason):
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(reason, result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        self.assertNotIn("ALL ASSERTIONS PASSED", result.stdout)

    def test_exact_five_inputs_from_another_working_directory(self):
        result = self.verify("--checksums-only")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(len(result.stdout.splitlines()), 5)
        for path in INPUTS + [PDF_TEXT]:
            self.assertIn(path.name, result.stdout)
            self.assertIn(hashlib.sha256(path.read_bytes()).hexdigest(), result.stdout)
        self.assertNotIn("ALL ASSERTIONS PASSED", result.stdout)

    def test_relocated_inputs_use_the_same_pins(self):
        folder = self.work / "copied data"
        folder.mkdir()
        for path in INPUTS:
            shutil.copyfile(path, folder / path.name)
        text = self.work / "copy.txt"
        shutil.copyfile(PDF_TEXT, text)
        args = ["--checksums-only", "--data-dir", folder, "--pdf-text", text]
        result = self.verify(*args)
        self.assertEqual(result.returncode, 0, result.stderr)
        for path in [folder / p.name for p in INPUTS] + [text]:
            with self.subTest(file=path.name):
                size = path.stat().st_size
                with path.open("ab") as f:
                    f.write(b"x")
                self.rejected(self.verify(*args), f"SHA-256 mismatch for {path}")
                with path.open("r+b") as f:
                    f.truncate(size)

    def test_missing_pdf_text_cannot_silently_drop_section_one(self):
        self.rejected(self.verify("--pdf-text", "missing.txt"), "Missing required file: missing.txt")

    def test_missing_slice_is_a_clean_error(self):
        self.rejected(self.verify("--data-dir", self.work), "Missing required file:")

    def test_full_audit_rejects_modified_input_before_parsing(self):
        (self.work / "versions.json").write_bytes(b"not JSON")
        self.rejected(self.verify("--data-dir", self.work), "SHA-256 mismatch")

    def test_optimized_python_cannot_report_success(self):
        for flag in ("-O", "-OO"):
            with self.subTest(flag=flag):
                self.rejected(self.verify(flags=[flag]), "Assertions are disabled")

    def test_manuscript_uses_the_bundled_figure(self):
        figure = "figure1_galah_dr4_audit.pdf"
        original = (ROOT / "figures" / figure).read_bytes()
        self.assertTrue(original.startswith(b"%PDF-"))
        self.assertEqual(original, (ROOT / "rnaas" / figure).read_bytes())
