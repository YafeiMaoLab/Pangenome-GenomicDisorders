import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from matrix_positions import positions, reference_coordinates, overlap_groups
from tr_overlap_filter import has_repeat


class PositionTests(unittest.TestCase):
    def test_population_filter(self):
        for calls in [[".", "."], ["0", "."], ["1", "0", "."], ["1.9"]]:
            self.assertFalse(has_repeat(calls))
        self.assertTrue(has_repeat([".", "2.0"]))

    def test_reference_and_single_copy(self):
        hits = {"R": ("chr1", 2, 8), "S": ("ctg", 90, 130)}
        row = {"R": "2", "S": "8", "TR_type": "REF"}
        p = positions(row, "R", hits, "S")
        self.assertEqual(p["TR_sample"], "R")
        self.assertEqual(p["TR_region"], p["ref_region"])
        row.update(R="1", TR_type="NONREF")
        p = positions(row, "R", hits, "S")
        self.assertEqual(p["TR_region"], "ctg:90-130")
        self.assertEqual(p["ref_region"], "chr1:2-8")
        self.assertEqual(p["ref_mapping"], "MATCH")

    def test_source_and_fallback(self):
        hits = {"A": ("c", 1, 21), "B": ("c", 4, 50)}
        row = {"TR_type": ".", "R": ".", "A": "3", "B": "6"}
        self.assertEqual(positions(row, "R", hits, "A")["TR_sample"], "A")
        row["A"] = "1"
        self.assertEqual(positions(row, "R", hits, "A")["TR_sample"], "B")


    def test_primary_reference_interval_after_recount(self):
        row = {"R": "3", "S": "8", "TR_type": "REF", "ref_start": "100"}
        p = positions(row, "R", {"R": ("chr1", 90, 180), "S": ("ctg", 300, 500)}, "S")
        self.assertEqual((p["ref_chrom"], p["ref_start"], p["ref_end"]), ("chr1", "90", "180"))
        self.assertEqual(p["representative_region"], "R|chr1:90-180")
        self.assertEqual(row["ref_start"], "100")

    def test_single_reference_copy_with_another_representative(self):
        row = {"R": "1", "S": "8", "TR_type": "NONREF"}
        hits = {"R": ("chr1", 90, 100), "S": ("ctg", 300, 500)}
        p = positions(row, "R", hits, "S", {"S": "HG00097_hap1"}, {"S": {"ctg": "HG00097#1#ctg"}})
        self.assertEqual((p["ref_chrom"], p["ref_start"], p["ref_end"]), ("chr1", "90", "100"))
        self.assertEqual(p["representative_region"], "HG00097_hap1|HG00097#1#ctg:300-500")
        self.assertEqual(p["TR_sample"], "S")
        self.assertEqual(p["ref_mapping"], "MATCH")

    def test_nonreference_primary_interval_without_reference_match(self):
        for cn in ("0", "."):
            row = {"R": cn, "S": "8", "TR_type": "NONREF" if cn == "0" else "."}
            p = positions(row, "R", {"S": ("ctg", 300, 500)}, "S")
            self.assertEqual((p["ref_chrom"], p["ref_start"], p["ref_end"]), (".", ".", "."))
            self.assertEqual(p["representative_region"], "S|ctg:300-500")
            self.assertEqual(p["ref_region"], ".")


class ReferenceCoordinateTests(unittest.TestCase):
    def test_projected_and_nearest_intervals(self):
        for value in ("chr7:100-200", "chr7:100-101"):
            columns = reference_coordinates(value)
            self.assertEqual(columns["ref_chrom"], "chr7")
            self.assertEqual(columns["ref_start"], "100")
            self.assertEqual(columns["ref_end"], value.rsplit("-", 1)[1])

    def test_multiple_segments_and_tied_anchors(self):
        result = reference_coordinates("chr7:100-150;chr7:200-230;chr10:300-301")
        self.assertEqual(result, {"ref_chrom": "chr7;chr7;chr10", "ref_start": "100;200;300", "ref_end": "150;230;301"})

    def test_unmapped(self):
        self.assertEqual(reference_coordinates("."), {"ref_chrom": ".", "ref_start": ".", "ref_end": "."})

    def test_invalid_placement(self):
        for value in ("chr7:100-100", "chr7:200-100", "chr7:x-200"):
            with self.assertRaises(ValueError):
                reference_coordinates(value)


class SampleExportTests(unittest.TestCase):
    def record(self, cn, status):
        from matrix_positions import sample_record
        row = dict(TR_id="INS::chr7::0000001", TR_type="NONREF", ref_mapping="NEAREST",
                   ref_region="chr7:17-18", anchor_distance="+3", motif="AC", S=cn)
        call = dict(status=status, CN=cn, contig="ctg", match_start="5", match_end="11",
                    window_start="4", window_end="12")
        return sample_record(row, "S", call, {"ctg": "S#1#ctg"})

    def test_matrix_id_last(self):
        anchor, bed = self.record("3", "called")
        self.assertEqual(bed[:6], ("S#1#ctg", 5, 11, "AC", 6, "3"))
        self.assertEqual(bed[-1], anchor[0])
        self.assertEqual(len(bed), 8)
        self.assertEqual(bed[-2], "NONREF")

    def test_single_zero_missing(self):
        for cn, status in [("1", "called"), ("0", "confirmed_absent"), (".", "called")]:
            anchor, bed = self.record(cn, status)
            self.assertIsNone(bed)
            self.assertEqual(anchor[6:8], (5, 11) if cn == "1" else (".", "."))
            if cn == ".":
                self.assertEqual(anchor[4], "filtered")


class ConflictGroupTests(unittest.TestCase):
    @staticmethod
    def bed(uid, start, end, chrom="ctg"):
        return (chrom, start, end, "AC", end-start, "2", "NONREF", uid)

    def test_exact_half_is_not_grouped(self):
        beds = [self.bed("a", 0, 100), self.bed("b", 50, 150)]
        self.assertEqual(overlap_groups(beds, "S"), {})

    def test_shorter_interval_is_the_denominator(self):
        beds = [self.bed("large", 0, 1000), self.bed("small", 100, 120),
                self.bed("other_contig", 100, 120, "other")]
        result = overlap_groups(beds, "S")
        self.assertEqual(result["large"], result["small"])
        self.assertNotIn("other_contig", result)

    def test_transitive_and_deterministic_groups(self):
        beds = [self.bed("a", 0, 100), self.bed("b", 40, 140), self.bed("c", 80, 180),
                self.bed("d", 500, 520), self.bed("e", 500, 520)]
        result = overlap_groups(beds, "S")
        self.assertEqual(result["a"], result["c"])
        self.assertNotEqual(result["a"], result["d"])
        self.assertEqual(result, overlap_groups(list(reversed(beds)), "S"))
        self.assertNotEqual(result["a"], overlap_groups(beds, "T")["a"])


class TestConfigurableOverlap(unittest.TestCase):
    def test_threshold_is_strict_and_configurable(self):
        beds = [("chr7", 0, 100, "m", 100, 2, "REF", "A"),
                ("chr7", 60, 160, "m", 100, 2, "REF", "B")]
        self.assertEqual(overlap_groups(beds, "S", 0.4), {})
        self.assertEqual(set(overlap_groups(beds, "S", 0.39)), {"A", "B"})
        self.assertEqual(overlap_groups(beds, "S", 1), {})
        with self.assertRaises(ValueError):
            overlap_groups(beds, "S", -0.1)


class UnifiedIDTests(unittest.TestCase):
    def test_matrix_bed_and_anchor_ids_match(self):
        import csv
        import gzip
        import tempfile
        from matrix_positions import unified_ids
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            output, work = base / "final_results", base / "work"
            (output / "sample_annotations").mkdir(parents=True)
            work.mkdir()
            rows = [{"TR_id": "INS::chr7::58", "TR_type": "NONREF", "S": "."},
                    {"TR_id": "chr7_100_200", "TR_type": "REF", "S": "2"}]
            bed = output / "sample_annotations/S.bed"
            bed.write_text("chr7\t100\t200\tAC\t100\t2\tREF\t.\tchr7_100_200\n")
            with gzip.open(work / "all_TR.anchors.tsv.gz", "wt") as stream:
                writer = csv.DictWriter(stream, ["TR_id", "TR_type"], delimiter="\t")
                writer.writeheader()
                writer.writerows({k: row[k] for k in ("TR_id", "TR_type")} for row in rows)
            unified_ids(output, work, list(rows[0]), rows)
            with gzip.open(output / "all_TR.CN.tsv.gz", "rt") as stream:
                public = list(csv.DictReader(stream, delimiter="\t"))
            self.assertEqual([r["TR_id"] for r in public], ["TR000001", "TR000002"])
            self.assertEqual(public[0]["S"], ".")
            self.assertTrue(bed.read_text().endswith("TR000002\n"))
            with gzip.open(work / "all_TR.original_ID.CN.tsv.gz", "rt") as stream:
                self.assertEqual(list(csv.DictReader(stream, delimiter="\t")), rows)
            with gzip.open(work / "all_TR.anchors.tsv.gz", "rt") as stream:
                anchors = list(csv.DictReader(stream, delimiter="\t"))
            self.assertEqual(anchors[0]["original_TR_id"], rows[0]["TR_id"])
            self.assertEqual(anchors[0]["TR_id"], "TR000001")
