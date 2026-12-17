import unittest
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from tr_settings import resolve_settings


class InputInheritanceTests(unittest.TestCase):
    def test_manual_input_overrides_are_rejected(self):
        for key in ("chromosomes", "mask", "panel", "assembly_fasta_dir", "reference_fasta",
                    "reference_trf", "pairwise", "reference_mask", "sample_masks"):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, "unsupported settings"):
                resolve_settings({"shared_output_dir": "shared", "output_dir": "out", key: None}, Path("."))

    def test_preprocessing_directory_is_required(self):
        with self.assertRaisesRegex(ValueError, "shared_output_dir"):
            resolve_settings({"output_dir": "out"}, Path("."))
