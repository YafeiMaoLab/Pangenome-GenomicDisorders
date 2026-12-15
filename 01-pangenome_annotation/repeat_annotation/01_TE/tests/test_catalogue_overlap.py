import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'vendor/nonref/scripts'))
from iterate_catalogue import build


class CatalogueTest(unittest.TestCase):
    def test_candidate_coverage(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            def bed(sample, fragments):
                (root/sample).mkdir()
                (root/sample/'nonref_candidate.bed').write_text(''.join(
                    f'{sample}#1#c\t{s}\t{e}\tAlu\t{e-s}\t+\tSINE\tAlu\t-1\t1\tSV_TE\t{i}\n'
                    for i, s, e in fragments))
            bed('A', [(1,0,10),(1,20,30),(2,40,50)])
            bed('B', [(1,0,50),(2,100,120),(3,200,300),(4,400,460),(4,450,470),
                      (4,500,530),(5,600,700),(6,800,900)])
            # Exact thresholds, 4 bp, 9%, two fragments of one ID, two IDs, repeated bases.
            hits = [(0,0,5),(0,100,104),(0,200,209),(0,400,405),(20,500,505),
                    (0,600,605),(40,605,610),(0,800,806),(20,803,809)]
            (root/'B/B.sim.iter.END').write_text(''.join(
                f'B#1#c\t{s}\t{e}\tA#1#c:{a}-{a+10}\t{a}\t{a+10}\t1\tCOMPLI\n'
                for a,s,e in hits))
            out = root/'out'
            build(dict(source_samples=['A','B'], backfill_policy='direct_only',
                       nonref_root=root, refine_root=root), out)
            with (out/'group_decisions.tsv').open() as stream:
                excluded = {r['ID'] for r in csv.DictReader(stream, delimiter='\t')
                            if r['action']=='ASSOCIATED_NOT_ADDED'}
            self.assertEqual(excluded, {'1','4'})
            with (out/'association_audit.tsv').open() as stream:
                rows = list(csv.DictReader(stream, delimiter='\t'))
            self.assertEqual({r['candidate_union_bp'] for r in rows if r['target_ID']=='4'}, {'100'})
            self.assertEqual({r['overlap_union_bp'] for r in rows if r['target_ID']=='6'}, {'9'})


if __name__ == '__main__':
    unittest.main()
