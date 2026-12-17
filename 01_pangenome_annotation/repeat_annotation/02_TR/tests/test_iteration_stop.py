"""Exercise the production motif counter with controlled per-round matches."""
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pysam

SCRIPTS = Path(__file__).resolve().parents[1] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
from recount_other_reference import count_windows


class IterationTests(unittest.TestCase):
    def run_search(self, series):
        # AA has a single cyclic phase. Reverse searches see only T bases.
        sys.path.insert(0, str(SCRIPTS / 'legacy'))
        self.addCleanup(sys.path.pop, 0)
        import vnre_fun_moti
        rounds = []

        def synthesize(_, motif, seq, interval, ratio, groups, motifs):
            if seq[0] == 'T':
                return
            n = series[len(rounds)]
            rounds.append(n)
            if n:
                # An initial window starting at 0 keeps the fetch origin fixed.
                start = 2 if n > 0 else 12
                groups.append([(start + 2*i, start + 2*i + 1) for i in range(abs(n))])

        with tempfile.TemporaryDirectory() as tmp:
            fa = Path(tmp) / 'test.fa'
            fa.write_text('>x\n' + 'A'*250 + '\n')
            pysam.faidx(str(fa))
            row = {0:'id', '1':'id', '2':0, '3':0, '5':'AA', '12':'window',
                   '13':'window', 'chr':'x', 'corres_path':0, 'core':(2,6)}
            with patch.object(vnre_fun_moti, 'expand_motif', synthesize):
                calls, _ = count_windows([row], {0:{'window':0}}, {0:{'window':6}},
                                         fa, SCRIPTS / 'legacy', Path(tmp)/'result', 'test')
            call, = calls
            self.assertFalse(call[-1]['hit_limit'])
            self.assertEqual(rounds, series)
            return tuple(int(call[i]) for i in (2,5,6))

    def test_continues_past_round_50(self):
        self.assertEqual(self.run_search(list(range(1, 56)) + [55]*3), (55, 3, 112))

    def test_custom_window_limit_before_fetch(self):
        sys.path.insert(0, str(SCRIPTS / "legacy"))
        self.addCleanup(sys.path.pop, 0)
        import tr_motif
        import vnre_fun_moti
        sizes = []

        def synthesize(_, motif, seq, interval, ratio, groups, motifs):
            sizes.append(len(seq))
            groups.append([(2, 3), (4, 5)])

        with tempfile.TemporaryDirectory() as tmp:
            fa = Path(tmp) / "test.fa"
            fa.write_text(">x\n" + "A"*250 + "\n")
            pysam.faidx(str(fa))
            row = {0:"id", "1":"id", "2":0, "3":0, "5":"AA", "12":"window",
                   "13":"window", "chr":"x", "corres_path":0, "core":(2,6)}
            with patch.dict(tr_motif.MOTIF, max_tr_bp=28), patch.object(
                    vnre_fun_moti, "expand_motif", synthesize):
                calls, _ = count_windows([row], {0:{"window":0}}, {0:{"window":6}},
                                         fa, SCRIPTS / "legacy", Path(tmp)/"result", "test")
            report = calls[0][-1]
            self.assertEqual(sizes, [28])
            self.assertTrue(report["invalidates_CN"])
            self.assertEqual(report["expanded_window_limit"]["window_bp"], 32)
            self.assertEqual(report["expanded_window_limit"]["round"], 2)

    def test_empty_after_first_hit(self):
        self.assertEqual(self.run_search([3, 0, 0, 0]), (3, 3, 8))

    def test_ignore_larger_disjoint_run(self):
        self.assertEqual(self.run_search([3, -6, -7, -8]), (3, 3, 8))

    def test_only_new_max_resets_streak(self):
        self.assertEqual(self.run_search([0, 2, 2, 0, 4, 2, 3, 4]), (4, 3, 10))
