import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from tr_overlap_filter import resolve


def sample(a, b):
    return ("sample", {"A": ("c", 0, a), "B": ("c", b, b + 5)}, {"A", "B"}, set())


class DedupTests(unittest.TestCase):
    def test_strict_shorter_fraction(self):
        self.assertFalse(resolve([sample(10, 9)])[0])
        self.assertFalse(resolve([sample(10, 7), sample(10, 9)])[0])
        self.assertEqual(resolve([sample(10, 7)])[0], {"B": "A"})
        self.assertFalse(resolve([sample(10, 10)])[0])

    def test_configurable_threshold(self):
        self.assertFalse(resolve([sample(10, 8)])[0])
        self.assertEqual(resolve([sample(10, 8)], min_fraction=0.2)[0], {"B": "A"})
        self.assertFalse(resolve([sample(10, 7.5)])[0])
        self.assertEqual(resolve([sample(10, 7.4)])[0], {"B": "A"})
        with self.assertRaises(ValueError):
            resolve([], min_fraction=1.1)

    def test_all_comparable_samples(self):
        self.assertFalse(resolve([sample(10, 7), sample(10, 11)])[0])
        self.assertFalse(resolve([sample(10, 7), ("other", {}, {"A", "B"}, set())])[0])
        self.assertEqual(resolve([sample(10, 7), ("other", {}, {"A"}, set())])[0], {"B": "A"})

    def test_discordance_and_shared_absence(self):
        for a, b in [("A", "B"), ("B", "A")]:
            self.assertFalse(resolve([sample(10, 7), ("s", {}, {a}, {b})])[0])
        both_absent = ("s", {}, set(), {"A", "B"})
        self.assertFalse(resolve([both_absent])[0])
        self.assertEqual(resolve([sample(10, 7), both_absent])[0], {"B": "A"})

    def test_chain_and_contig(self):
        hits = {"A": ("c", 0, 10), "B": ("c", 8, 17), "C": ("c", 16, 20),
                "D": ("d", 0, 7)}
        self.assertEqual(resolve([("s", hits, set(hits), set())], min_fraction=0.2)[0], {"B": "A"})

    def test_median_and_tie(self):
        data = [sample(100, 0), sample(3, 0), sample(4, 0)]
        self.assertEqual(resolve(data)[0], {"A": "B"})
        self.assertEqual(resolve(data[::-1])[0], {"A": "B"})
        self.assertEqual(resolve([sample(5, 1)])[0], {"B": "A"})


class ReferenceTypeTests(unittest.TestCase):
    def test_reference_threshold(self):
        from assemble_matrix import reference_type
        for cn, expected in [(".", "NONREF"), ("0", "NONREF"), ("1", "NONREF"),
                             ("1.9", "NONREF"), ("2", "REF"), ("3.0", "REF")]:
            self.assertEqual(reference_type(cn), expected)


class CNOrderTests(unittest.TestCase):
    def check_order(self, a, b):
        from tr_overlap_filter import cn_order
        return cn_order(dict(enumerate(a)), dict(enumerate(b)))[0]

    def test_scaled_profiles_with_small_deviations(self):
        self.assertTrue(self.check_order([1, 2, 4], [5, 11, 22]))
        self.assertTrue(self.check_order([0, 1, 2], [0, 5, 11]))

    def test_reversed_order_is_rejected(self):
        self.assertFalse(self.check_order([1, 2, 4], [5, 22, 11]))

    def test_ties_are_neutral(self):
        self.assertTrue(self.check_order([1, 2, 2, 4], [5, 10, 11, 22]))
        self.assertFalse(self.check_order([1, 2, 3], [5, 5, 4]))

    def test_constant_profiles(self):
        self.assertTrue(self.check_order([2, 2, 2], [11, 11, 11]))
        self.assertFalse(self.check_order([2, 2, 2], [5, 11, 22]))

    def test_missing_calls_use_shared_samples(self):
        from tr_overlap_filter import cn_order
        self.assertTrue(cn_order({0: 1, 1: 2}, {0: 5, 1: 11, 2: 0})[0])
        self.assertFalse(cn_order({0: 1}, {1: 5})[0])

    def test_cn_one_participates_in_deduplication(self):
        data = [(str(i), {"A": ("c", 0, 100), "B": ("c", 10, 90)},
                 {"A", "B"}, set(), {"A": a, "B": b})
                for i, (a, b) in enumerate([(1, 5), (2, 11), (4, 22)])]
        removed, spans, pairs = resolve(data)
        self.assertEqual(removed, {"B": "A"})
        self.assertEqual(pairs["A", "B"].cn_order_reversals, 0)
        self.assertEqual(pairs["A", "B"].cn_samples, 3)
        bad = list(data)
        row = bad[-1]
        bad[-1] = (*row[:4], {"A": 4, "B": 10})
        self.assertFalse(resolve(bad)[0])


class CollectCNProfilesTests(unittest.TestCase):
    def test_all_single_copy_locus_cannot_suppress_a_tr(self):
        import csv
        import gzip
        import tempfile
        from tr_overlap_filter import collect, KINDS
        with tempfile.TemporaryDirectory() as temporary:
            work = Path(temporary)
            raw = work / "before_dedup"
            raw.mkdir()
            for kind in KINDS:
                directory = work / kind
                directory.mkdir()
                (directory / "samples.tsv").write_text("sample\tcalls\nS\tS.tsv\nT\tT.tsv\n")
                with gzip.open(raw / f"{kind}.CN.tsv.gz", "wt") as stream:
                    stream.write("TR_id\tS\tT\n")
                    if kind == "REF":
                        stream.write("single\t1\t1\nrepeat\t2\t4\n")
                for sample in ["S", "T"]:
                    text = "TR_id\tcontig\tmatch_start\tmatch_end\n"
                    if kind == "REF":
                        text += "single\tc\t0\t100\nrepeat\tc\t10\t90\n"
                    (directory / f"{sample}.tsv").write_text(text)
            samples = list(collect(raw, work))
            self.assertEqual(samples[0][2], {"repeat"})
            self.assertEqual(samples[1][4], {"repeat": 4})
            self.assertEqual(resolve(samples)[0], {})
