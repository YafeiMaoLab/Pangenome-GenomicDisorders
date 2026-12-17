import csv
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from recount_other_reference import confirmed_zero
import summarize_native_ref
import import_ref


class ZeroTests(unittest.TestCase):
    def test_both_directions_and_completion_required(self):
        call = [None, None, "0", {"invalidates_CN": False}]
        self.assertTrue(confirmed_zero(call, 0, 0))
        self.assertFalse(confirmed_zero(call, 0, 1))
        self.assertFalse(confirmed_zero(call, 1, 0))
        call[-1]["invalidates_CN"] = True
        self.assertFalse(confirmed_zero(call, 0, 0))

    def test_reference_windows(self):
        with tempfile.TemporaryDirectory() as root:
            p = Path(root)
            (p / "chr1").mkdir()
            panel = p / "panel.tsv"
            panel.write_text("sample\trole\nref\treference\nzero\tsample\nmissing\tsample\n"
                             "positive\tsample\nblocked\tsample\nambiguous\tsample\n")
            (p / "chr1/can.VNTR.pos").write_text("chr1\t1\t20\t10\tAC\n")
            with (p / "chr1/a.pos.csv").open("w") as f:
                w = csv.writer(f, delimiter="\t")
                w.writerow(["0", "1", "2", "3", "4", "5", "status"])
                for name, cn, start, state in [
                    ("ref", 10, 1, "called"), ("zero", 0, 11, "confirmed_absent"),
                    ("positive", 0, 1, "confirmed_absent"), ("positive", 3, 50, "called"),
                    ("blocked", 0, 1, "confirmed_absent"), ("blocked", ".", 50, "invalid_window"),
                    ("ambiguous", 0, 1, "confirmed_absent"), ("ambiguous", 0, 50, "confirmed_absent")]:
                    w.writerow(["chr1_1_20@1", cn, name, "chr1", start, start + 9, state])
            opts = ["--panel", str(panel), "--chromosomes", "chr1"]
            with patch.object(sys, "argv", ["summarize", "--calls", root, "--output", str(p/"mat"), *opts]):
                summarize_native_ref.main()
            with patch.object(sys, "argv", ["import", "--matrix", str(p/"mat"), "--legacy-root", root,
                                             "--output", str(p/"out"), *opts]):
                import_ref.main()
            def calls(name):
                with (p / "out" / (name + ".tsv")).open() as f:
                    return list(csv.DictReader(f, delimiter="\t"))
            z, = calls("zero")
            self.assertEqual((z["status"], z["CN"], z["match_start"], z["window_start"], z["window_end"]),
                             ("confirmed_absent", "0", ".", "10", "20"))
            self.assertEqual(float(calls("positive")[0]["CN"]), 3)
            for name in ["blocked", "missing", "ambiguous"]:
                self.assertFalse(calls(name))
