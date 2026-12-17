"""Export source annotation fragments for every TE in the combined matrix."""
import argparse
from reference_positions import FIELDS as POSITION_FIELDS, annotate
import csv
import gzip
import json
from pathlib import Path

SOURCE_FIELDS = ['ID', 'annotation_type', 'source_sample', 'contig', 'start', 'end',
          'repeat_name', 'length', 'strand', 'class', 'family', 'source_ID']
FULL_FIELDS = SOURCE_FIELDS[:-1] + ['divergence', 'annotation_ID', 'annotation_source', 'source_ID']


FIELDS = ['ID', 'fragment_ID', 'contig', 'start', 'end', 'repeat_name', 'length',
          'strand', 'class', 'family', 'reference_status', 'ref_mapping',
          'ref_region', 'projected_bp', 'anchor_distance']


def public_row(row):
    mapping = {
        'REFERENCE_FRAGMENT': 'ORIGINAL',
        'PROJECTED_FRAGMENT': row['projection_status'],
        'NEAREST_ANCHOR': 'NEAREST',
        'NEAREST_ANCHOR_TIED': 'NEAREST',
        'NO_ANCHOR': 'UNMAPPED',
    }[row['location_type']]
    regions, distances = [], []
    keys = ('ref_chr', 'ref_start', 'ref_end', 'anchor_side', 'anchor_distance_bp')
    for chrom, start, end, side, distance in zip(*(str(row[k]).split(';') for k in keys), strict=True):
        regions.append(f'{chrom}:{start}-{end}' if chrom != '.' else '.')
        sign = {'left': '-', 'right': '+', 'both': '±', '.': ''}[side]
        distances.append(sign + distance)
    return dict(row, ref_mapping=mapping,
                ref_region=';'.join(regions), anchor_distance=';'.join(distances))


def export(spec_path, matrix_path, output_path, full_output_path=None, *, graph_manifest):
    spec = json.loads(Path(spec_path).read_text())
    with gzip.open(matrix_path, 'rt') as stream:
        ids = [row['ID'] for row in csv.DictReader(stream, delimiter='\t')]
    if len(ids) != len(set(ids)):
        raise ValueError('Duplicate matrix IDs')
    reference = spec.get('reference_sample') or spec['chm13_sample']
    final_column = f'{reference}_final'
    sample_prefix = 'NONREF::' if any(i.startswith('NONREF::') for i in ids) else 'SAMPLE::'
    states = {}
    with gzip.open(Path(spec['output_dir'])/'frequency'/f'nonref.frequency.with_{reference}.tsv.gz', 'rt') as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            states[sample_prefix + row['source_unique_ID']] = (row[final_column], row['reference_status'])
    fragments = {uid: [] for uid in ids}
    inputs = [('REF', Path(spec['reference_bed'])),
              ('SAMPLE', Path(spec['output_dir']) / 'catalogue/nonref.representatives.bed')]
    for kind, path in inputs:
        with path.open() as stream:
            for number, line in enumerate(stream, 1):
                if not line.strip() or line.startswith('#'):
                    continue
                fields = line.rstrip('\n').split('\t')
                expected = 10 if kind == 'REF' else 12
                if len(fields) != expected:
                    raise ValueError(f'{path}:{number}: expected {expected} columns')
                if kind == 'REF':
                    source_id = fields[9]
                    uid = 'REF::' + fields[0].rsplit('#', 1)[-1] + '::' + source_id
                    sample, source = reference, 'REF'
                else:
                    source_id = fields[11]
                    uid = sample_prefix + source_id
                    sample, source = source_id.split('::', 1)[0], fields[10]
                if uid not in fragments:
                    raise ValueError('Annotation ID absent from combined matrix: ' + uid)
                values = [uid, kind, sample, *fields[:10], source, source_id]
                value, status = ('1', 'REF') if kind == 'REF' else states[uid]
                fragments[uid].append(dict(zip(FULL_FIELDS + [final_column, 'reference_status'], values + [value, status])))
    missing = [uid for uid in ids if not fragments[uid]]
    if missing:
        raise ValueError('Missing annotations for matrix IDs: ' + ', '.join(missing[:10]))
    output_path = Path(output_path)
    full_output_path = Path(full_output_path) if full_output_path else output_path.with_name(
        output_path.stem + '.full' + output_path.suffix)
    if output_path.resolve() == full_output_path.resolve():
        raise ValueError('Final and full annotation output paths must differ')
    annotate(fragments, reference, graph_manifest)
    full_columns = FULL_FIELDS + [final_column, 'reference_status'] + POSITION_FIELDS
    for destination, columns in ((full_output_path, full_columns), (output_path, FIELDS)):
        temporary = destination.with_suffix(destination.suffix + '.partial')
        with temporary.open('w', newline='') as stream:
            writer = csv.DictWriter(stream, columns, delimiter='\t', extrasaction='ignore')
            writer.writeheader()
            for uid in ids:
                for row in fragments[uid]:
                    writer.writerow(public_row(row) if destination == output_path else row)
        temporary.replace(destination)
    return len(ids), sum(map(len, fragments.values()))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--spec', required=True)
    parser.add_argument('--matrix', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--full-output')
    parser.add_argument('--graph-manifest', required=True)
    args = parser.parse_args()
    count, fragments = export(args.spec, args.matrix, args.output, args.full_output, graph_manifest=args.graph_manifest)
    print(f'Exported {fragments} annotation fragments for {count} matrix TE IDs')
