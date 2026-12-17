"""Check reference-specific filenames and headers without using a real assembly."""
import csv
import gzip
import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / 'scripts'), str(ROOT / 'vendor/nonref/scripts')]
from export_annotations import export
from refine_frequency import frequency
from te_orientation import orient_ref


class ReferenceNames(unittest.TestCase):
    def test_reference_name(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root/'frequency').mkdir()
            (root/'catalogue').mkdir()
            uid = 'S::S#1#chr1::9'
            (root/'calls').write_text(f'ID\tValue\treason\n{uid}\t1\tANNOTATION_MATCH\n')
            (root/'target').write_text(f'ID\ttarget_sample\trefined_value\n{uid}\tS\t1\n')
            (root/'ref').write_text('GenomeA#2#chr1\t0\t5\tAlu\t5\t+\tSINE\tAlu\t-1\t7\n')
            (root/'catalogue/nonref.representatives.bed').write_text(
                f'S#1#chr1\t0\t5\tAlu\t5\t+\tSINE\tAlu\t-1\t9\tSV_TE\t{uid}\n')
            spec = dict(reference_sample='RefA', reference_status_file=str(root/'calls'),
                        output_dir=folder, reference_bed=str(root/'ref'), targets=['S'],
                        refined_files={'S': str(root/'target')})
            (root/'spec').write_text(json.dumps(spec))
            freq = root/'frequency/nonref.frequency.with_RefA.tsv.gz'
            frequency(spec, freq)
            with gzip.open(freq, 'rt') as stream:
                row = next(csv.DictReader(stream, delimiter='\t'))
                self.assertEqual(row['RefA_final'], '1')
                self.assertEqual(row['n_target_haplotypes'], '1')
            with gzip.open(root/'matrix.gz', 'wt') as stream:
                stream.write(f'ID\tS\nREF::chr1::7\t1\nSAMPLE::{uid}\t1\n')
            (root/'empty').touch()
            (root/'graph').write_text(json.dumps({'sample_beds': [
                dict(chrom='chr1', sample=s, bed=str(root/'empty')) for s in ('RefA', 'S')]}))
            export(root/'spec', root/'matrix.gz', root/'annotations.tsv', graph_manifest=root/'graph')
            with (root/'annotations.tsv').open() as stream:
                rows = list(csv.DictReader(stream, delimiter='\t'))
            self.assertEqual(list(rows[0]), 'ID fragment_ID contig start end repeat_name length strand class family reference_status ref_mapping ref_region projected_bp anchor_distance'.split())
            self.assertEqual([r['ref_mapping'] for r in rows], ['ORIGINAL', 'UNMAPPED'])
            self.assertEqual(rows[1]['ref_region'], '.')
            with (root/'annotations.full.tsv').open() as stream:
                rows = list(csv.DictReader(stream, delimiter='\t'))
            self.assertEqual([r['source_sample'] for r in rows], ['RefA', 'S'])
            self.assertEqual([r['annotation_type'] for r in rows], ['REF', 'SAMPLE'])
            self.assertEqual([r['reference_status'] for r in rows], ['REF', 'REF'])
            self.assertEqual([r['RefA_final'] for r in rows], ['1', '1'])

    def test_short_reference_contig(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root/'lengths').write_text('GenomeA#2#chr1\t10\n')
            for genome, hap, sign in [('GenomeA', 2, '>'), ('S', 1, '<')]:
                file = root/f'{genome}_{hap}_{genome}@{hap}@chr1@0@10.bed'
                file.write_text(f'chr1\t0\t10\tchr1\t0\t10\t{genome}_{hap}\t1\t{sign}\n')
            (root/'in').write_text('V1\tV2\tV3\tV6\tV10\tque_chr\tque_s\tque_e\nchr1\t0\t10\t+\t1\tchr1\t0\t10\n')
            orient_ref(root, 'S#1#', root/'in', root/'out', root/'lengths')
            with (root/'out').open() as stream:
                self.assertEqual(next(csv.DictReader(stream, delimiter='\t'))['V6'], '-')


if __name__ == '__main__':
    unittest.main()
