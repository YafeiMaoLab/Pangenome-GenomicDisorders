import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS))
from tr_settings import account_single_job, tr_parameters
from reuse_cn_results import adopt_completed


class ParameterTests(unittest.TestCase):
    def test_reference_location_without_minimum_span(self):
        from legacy.tr_motif import reference_location
        self.assertNotIn("min_flank_coverage", tr_parameters({})["motif"])
        self.assertEqual(reference_location("AAAAAA", "AA", "TT", 100), (100, 102))
        self.assertEqual(reference_location("AAAAAA", "AAA", "TTT", 100), (100, 103))
        self.assertEqual(reference_location("AAA", "AAATTT", "AAATTT", 100), (100, 103))
        self.assertIsNone(reference_location("", "A", "T", 100))

    def test_example_preserves_defaults(self):
        cfg = yaml.safe_load((ROOT / "tr.config.yaml").read_text())
        self.assertEqual(cfg["tr_parameters"], tr_parameters({}))
        self.assertEqual(tr_parameters({"batch_size": 3})["parallel"]["batch_size"], 3)

    def test_invalid_parameters(self):
        for section, values in [
            ("parallel", {"sample_parallel": 0}),
            ("parallel", {"chrom_parallel": 1.2}),
            ("memory", {"total_mb": -1}),
            ("motif", {"max_iterations": 0}),
            ("motif", {"fallback_anchor_search_bp": -1}),
            ("motif", {"candidate_max_edit_ratio": 0.3}),
            ("motif", {"review_distance": 0.2}),
            ("motif", {"max_edit_ratio": 1.1}),
            ("motif", {"min_flank_coverage": 1.1}),
            ("trf", {"max_period": 2001}),
            ("trf", {"min_socre": 50}),
        ]:
            with self.subTest(values=values), self.assertRaises(ValueError):
                tr_parameters({"tr_parameters": {section: values}})

    def test_candidate_similarity_without_span_cutoff(self):
        from legacy.tr_motif import candidate_match, CANDIDATE_MAX_EDIT_RATIO
        self.assertEqual(CANDIDATE_MAX_EDIT_RATIO, 0.3)
        from legacy.tr_motif import REVIEW_DISTANCE
        self.assertEqual(REVIEW_DISTANCE, 0.2)
        self.assertNotIn("review_distance", tr_parameters({})["motif"])
        self.assertNotIn("candidate_max_edit_ratio", tr_parameters({})["motif"])
        for copies in (1, 2, 3, 12):
            repeat = "CAG" * copies
            self.assertEqual(candidate_match("CAG", "TT" + repeat + "TT", 2), repeat)
        self.assertEqual(candidate_match("CAG", "CAGTTTTTCAGCAG", 8), "CAGCAG")
        self.assertEqual(candidate_match("ACGT", "ACAT", 2), "ACAT")
        self.assertIsNone(candidate_match("CAG", "TTTTTT", 3))
        self.assertIsNone(candidate_match("CAG", "", 0))

    def test_reference_thresholds(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / "mask").touch()
            (root / "trf").write_text(
                "#chr\tstart\tend\tCopyNumber\tMotif\n"
                "chr7\t0\t10\t5\tAC\n"
                "chr7\t20\t29\t1\tACG\n"
                "chr7\t40\t52\t1.5\tACG\n"
                "chr7\t55\t68\t4\tACG\n"
                "chr7\t60\t75\t5\tACG\n")
            model = {"motif": {"min_motif_bp": 3, "max_tr_bp": 13}}
            subprocess.run([sys.executable, SCRIPTS / "prepare_ref_seeds.py",
                            "--mask", root / "mask", "--trf", root / "trf", "--output", root,
                            "--chromosomes", "chr7"], check=True,
                           env=dict(os.environ, PANVNTR_MOTIF=json.dumps(model)))
            self.assertEqual((root / "chr7.tsv").read_text(), "chr7\t41\t52\t1.5\tACG\n")

    def test_recounted_reference_cn(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / "chr7").mkdir()
            (root / "panel").write_text("sample\trole\nR\treference\nS\tsample\n")
            (root / "chr7/a.pos.csv").write_text(
                "0\t1\t2\nA\t1\tR\nA\t5\tS\nB\t1.5\tR\nB\t0\tS\n")
            subprocess.run([sys.executable, SCRIPTS / "summarize_native_ref.py",
                            "--calls", root, "--panel", root / "panel", "--output", root / "matrix",
                            "--chromosomes", "chr7"], check=True)
            self.assertEqual((root / "matrix").read_text(), "\tR\tS\nB\t1.5\t0.0\n")

    def test_shared_length_limits(self):
        from legacy.tr_motif import keep_tr, keep_trf_hit
        for motif, length, expected in [('A', 10, False), ('AC', 9999, True),
                                        ('AC', 10000, False), ('ACG', 10001, False)]:
            with self.subTest(motif=motif, length=length):
                self.assertEqual(keep_tr(motif, length), expected)
                # Deliberately use a different TRF period from the consensus length.
                fields = ['11', str(10 + length), '3'] + ['0'] * 10 + [motif]
                self.assertEqual(keep_trf_hit(fields), expected)

    def test_other_and_ins_catalogue_lengths(self):
        # Both catalogues must drop the 10 kb boundary and a motif reduced to A.
        cases = [('AC', 9999), ('AC', 10000), ('AAA', 40)]
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / 'ref').touch()
            with (root / 'other.tsv').open('w') as stream:
                writer = csv.writer(stream, delimiter='\t')
                writer.writerow(['1', '2', '3', '5', '7', '12', '13'])
                for motif, length in cases:
                    writer.writerow(['chr7', 50, 50 + length, motif, 'S@1', 'n', 'n'])
            with (root / 'ins.tsv').open('w') as stream:
                writer = csv.writer(stream, delimiter='\t')
                writer.writerow(['record_id', 'sample', 'bed', 'nodes', 'source_start',
                                 'source_end', 'motif', 'node_segments'])
                for i, (motif, length) in enumerate(cases):
                    segments = json.dumps([['n', 'chr7', 0, 20000, '+']])
                    writer.writerow([i, 'S_1', 'unused', 'n', 50, 50 + length, motif, segments])
            for script, args, key in [
                ('integrate.py', ['--input', root / 'other.tsv', '--annotation', root / 'ref',
                                  '--chrom', 'chr7', '--workers', '1'], 'ref_end'),
                ('build_ins_node_catalog.py', ['--records', root / 'ins.tsv'], 'source_end'),
            ]:
                dest = root / script
                subprocess.run([sys.executable, SCRIPTS / script, *args, '--outdir', dest],
                               check=True, capture_output=True)
                with (dest / 'catalog.tsv').open() as stream:
                    rows = list(csv.DictReader(stream, delimiter='\t'))
                self.assertEqual([r[key] for r in rows], ['10049'])

    def test_trf_argument_order(self):
        model = {"trf": {"min_score": 60, "max_period": 250}}
        result = subprocess.check_output(
            [sys.executable, "-c", "from legacy.tr_motif import TRF_ARGS; print(' '.join(TRF_ARGS))"],
            cwd=SCRIPTS, text=True, env=dict(os.environ, PANVNTR_MOTIF=json.dumps(model)))
        self.assertEqual(result.strip(), "2 7 7 80 10 60 250 -h -l 20 -ngs")

    def test_cache_requires_matching_parameters(self):
        with tempfile.TemporaryDirectory() as folder:
            out = Path(folder) / "calls.tsv"
            out.touch()
            out.with_suffix(".iterations.json").touch()
            out.with_suffix(".validation.json").write_text(json.dumps(
                dict(status="validated", reuse_policy="reuse_converged_v2", motif_settings="A")))
            self.assertTrue(adopt_completed({"motif_settings": "A"}, out))
            self.assertFalse(adopt_completed({"motif_settings": "B"}, out))

    @patch("snakemake.__version__", "9.13.5")
    def test_single_job_accounted_once(self):
        class Scheduler:
            def __init__(self, patched):
                self.patched = patched
                self.resources = {"_cores": 4, "mem_mb": 8000}

            def job_selector(self, jobs):
                if self.patched:
                    self.update_available_resources(jobs)
                return jobs

            def update_available_resources(self, jobs):
                self.resources["_cores"] -= len(jobs)
                self.resources["mem_mb"] -= 2000 * len(jobs)

        for patched in (True, False):
            scheduler = Scheduler(patched)
            account_single_job(scheduler)
            scheduler.job_selector([1])
            self.assertEqual(scheduler.resources, {"_cores": 3, "mem_mb": 6000})
