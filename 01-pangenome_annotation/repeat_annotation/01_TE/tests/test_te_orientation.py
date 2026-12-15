"""Regression checks for REF and SAMPLE path orientation."""
import csv
import gzip
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / 'scripts'), str(ROOT / 'vendor/nonref/scripts')]
from te_orientation import Paths, orient_ref, strand
from annotation_backfill import QUEUE_FIELDS, enrich_queue, read, transfer


class TestOrientation(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.graph = self.root / 'graph_anchor'
        self.graph.mkdir()
        for name, traversal in [('CHM13_0', '>>>'), ('A_1', '<>>'), ('B_2', '>>>')]:
            file = self.graph / (name + '_' + name.replace('_', '@') + '@c@0@30.bed')
            file.write_text(''.join(f'c\t\t\tc\t{i*10}\t{i*10+10}\t{name}\t{i}\t{sign}\n'
                                    for i, sign in enumerate(traversal)))

    def test_paths(self):
        paths = Paths(self.graph)
        for a, b, expected in [(0, 10, '-'), (10, 20, '+'), (0, 20, '.')]:
            self.assertEqual(paths.direction(('A#1#c', a, b), ('B#2#c', a, b)), expected)
        self.assertEqual(paths.direction(('A#1#c', 0, 10), ('B#2#c', 10, 20)), '.')
        self.assertEqual(strand('-', '-'), '+')
        self.assertEqual(strand('+', '.'), '.')

    def test_ref(self):
        inp, out = self.root / 'in', self.root / 'out'
        inp.write_text('V1\tV2\tV3\tV6\tV10\tque_chr\tque_s\tque_e\nCHM13#0#c\t0\t10\t+\t7\tc\t0\t10\n')
        orient_ref(self.graph, 'A#1#', inp, out)
        self.assertEqual(next(read(out))['V6'], '-')

    def test_ref_length_uses_target_coordinates(self):
        inp, out = self.root / 'in', self.root / 'out'
        inp.write_text('V1\tV2\tV3\tV5\tV6\tV10\tque_chr\tque_s\tque_e\n'
                       'CHM13#0#c\t0\t10\t10\t+\t7\tc\t0\t9\n'
                       'CHM13#0#c\t10\t19\t9\t-\t7\tc\t10\t20\n'
                       'CHM13#0#c\t20\t30\t10\t+\t7\tc\t31\t38\n')
        orient_ref(self.graph, 'A#1#', inp, out)
        self.assertEqual([(r['V5'], r['V6']) for r in read(out)],
                         [('9', '-'), ('10', '-'), ('7', '.')])

    def test_projection_before_matrix(self):
        clean = self.root / 'clean'
        clean.write_text('A#1#c\t0\t10\tAlu\t10\t+\tSINE\tAlu\t-1\t1\tSV_TE\t1\n')
        # The REF fragment touches the original interval, the SAMPLE fragment overlaps it.
        for kind, prefix, start in [('REF', 'REF', 10), ('SAMPLE', 'B_hap2', 0)]:
            folder = self.root / kind
            folder.mkdir()
            uid = prefix + '::B#2#c::7'
            region = f'B#2#c:{start}-{start+10}'
            tail = '' if kind == 'REF' else '\tSV_TE\t' + uid
            (folder/'bed').write_text(f'B#2#c\t{start}\t{start+10}\tL1\t10\t+\tLINE\tL1\t-1\t7{tail}\n')
            with gzip.open(folder/'decision_calls.tsv.gz', 'wt') as stream:
                stream.write('ID\treason\tbest_target_ID\tValue\tscore\tlen_ratio\ttarget_contig\n')
                stream.write(uid + '\tSCORE_AND_LENGTH_PASS\t\t1\t0.8\t0.8\tA#1#c\n')
            with gzip.open(folder/'score_anchors.tsv.gz', 'wt') as stream:
                stream.write('source_ID\tsource_region\ttarget_chr\ttarget_start\ttarget_end\tsim\tanno\n')
                stream.write(f'{uid}\t{region}\tA#1#c\t{start}\t{start+10}\t1\tCOMPLI\n')
        out = self.root/'out'
        transfer(clean, 'A_hap1', out, self.root/'REF', self.root/'SAMPLE',
                 self.root/'REF/bed', self.root/'SAMPLE/bed', self.graph)
        rows = [line.split() for line in (out/'added.bed').read_text().splitlines()]
        self.assertEqual([r[10:] for r in rows], [['REF_TRANSFER', '2'], ['SAMPLE_OVERLAP', '3']])
        self.assertEqual([r[5] for r in rows], ['+', '-'])
        self.assertEqual((out/'RM_TE_clean.supplemented.bed').read_bytes(),
                         clean.read_bytes() + (out/'added.bed').read_bytes())

    def test_nonref_uses_original_path(self):
        q = self.root / 'nonref/annotation_check/B_hap2/queue'
        q.parent.mkdir(parents=True)
        uid = 'A_hap1::A#1#c::7'
        with q.open('w') as stream:
            writer = csv.writer(stream, delimiter='\t')
            writer.writerow(QUEUE_FIELDS)
            writer.writerow([uid, 'A#1#c:0-10', 'B_hap2', 'B#2#c', 0, 10, 1, 'COMPLI', 1, 1])
        source = self.root / 'source'
        source.write_text('A#1#c\t0\t10\tAlu\t10\t+\tSINE\tAlu\t-1\t1\tSV_TE\t' + uid + '\n')
        audit = self.root / 'audit'
        audit.write_text('source_region\tstatus\trepresentative_region\nA#1#c:0-10\tVIA_REPRESENTATIVE\tCHM13#0#c:0-10\n')
        out = self.root / 'out'
        enrich_queue(q, source, audit, out)
        self.assertEqual(next(read(out))['target_strand'], '-')


if __name__ == '__main__':
    unittest.main()
