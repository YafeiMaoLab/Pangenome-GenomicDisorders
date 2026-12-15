import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from reference_positions import Placement, chains


class ReferencePositions(unittest.TestCase):
    def test_gap_cutoff(self):
        for q, r, count in [(49, 49, 1), (50, 49, 2), (49, 50, 2)]:
            parts = [(0, 10, 'c', 100, 110, '+'), (10+q, 20+q, 'c', 110+r, 120+r, '+')]
            self.assertEqual(len(list(chains(parts))), count)

    def test_reverse_partial(self):
        p = Placement(5, 30)
        p.accept((0, 10, 'c', 100, 110, '-'))
        p.accept((20, 35, 'c', 80, 95, '-'))
        p.accept((30, 40, 'c', 0, 10, '+'))
        self.assertEqual(p.fields(), ['PARTIAL', 15, 'PROJECTED_FRAGMENT', 'c', '85', '105', '-', '5', '.', '.'])

    def test_flanks(self):
        p = Placement(10, 20)
        self.assertEqual(p.fields()[2], 'NO_ANCHOR')
        p.accept((0, 8, 'c', 12, 20, '+'))
        p.accept((22, 30, 'c', 12, 20, '-'))
        self.assertEqual(p.fields()[2], 'NEAREST_ANCHOR')
        p.accept((22, 30, 'c', 22, 30, '-'))
        self.assertEqual(p.fields()[2:6], ['NEAREST_ANCHOR_TIED', 'c;c', '20;30', '21;31'])
        p.accept((21, 29, 'c', 50, 58, '+'))
        self.assertEqual(p.fields()[-2:], ['right', '1'])
