"""Build an offline TE evidence browser from an existing completed run."""
import argparse
import re
import csv
import gzip
import json
from pathlib import Path


def read(path):
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'rt', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def build(run, output):
    run = Path(run)
    spec = json.loads((run/'te_compute/nonref/inputs.resolved.json').read_text())
    matrix_path, = (run/'final_results').glob('*.all_TE.matrix.tsv.gz')
    matrix = read(matrix_path)
    source_path, = (run/'final_results').glob('*.all_TE.annotations.tsv')
    data = dict(samples=spec['targets'], matrix=matrix, sources=read(source_path), annotations={}, calls={}, anchors={}, comparisons={})
    data['version'] = ' · '.join(filter(None, [run.resolve().parents[1].name, matrix_path.name.split('.all_TE')[0]]))
    matrix_ids = {r['ID'] for r in matrix}
    sample_prefix = 'NONREF::' if any(i.startswith('NONREF::') for i in matrix_ids) else 'SAMPLE::'
    for sample in spec['targets']:
        rows = [line.split('\t') for line in (run/'final_results/sample_annotations'/f'{sample}.bed').read_text().splitlines() if line.strip()]
        for row in rows:
            assert len(row) == 13
            assert {re.sub(r':(?:AMBIGUOUS|UNDETERMINED)$', '', token)
                    for token in row[-1].split(';') if token != '.'} <= matrix_ids
        data['annotations'][sample] = rows
        calls, anchors, comparisons = {}, {}, {}
        for folder, reference in [(Path(spec['nonref_root'])/sample/'decision_evidence', True), (Path(spec['output_dir'])/'annotation_check'/sample, False)]:
            def uid(v):
                if not reference:
                    return sample_prefix+v
                _, chrom, number = v.split('::')
                return 'REF::'+chrom.rsplit('#', 1)[-1]+'::'+number
            for row in read(folder/'decision_calls.tsv.gz'):
                calls[uid(row['ID'])] = row
            for row in read(folder/'score_anchors.tsv.gz'):
                anchors.setdefault(uid(row['source_ID']), []).append(row)
            for row in read(folder/'comparison_groups.tsv.gz'):
                for source in row['source_IDs'].split('|'):
                    comparisons.setdefault(uid(source), []).append(row)
        refined = run/'te_compute/nonref/refined'/sample/'TE_status.refined.tsv.gz'
        if refined.exists():
            for row in read(refined):
                call = calls.get(sample_prefix+row['ID'])
                if call:
                    call.update({k:row.get(k,'') for k in ('refined_reason','pair_check')})
        data['calls'][sample] = calls
        data['anchors'][sample] = anchors
        data['comparisons'][sample] = comparisons
    reference = spec.get('reference_sample') or spec['chm13_sample']
    for row in data['sources']:
        if 'source_sample' not in row:
            prefix, source, _ = row['ID'].split('::', 2)
            row['source_sample'] = reference if prefix == 'REF' else source
    states = {r['ID']: r.get(f'{reference}_final') for r in data['sources']}
    for row in matrix:
        if states.get(row['ID']):
            row[reference] = states[row['ID']]
    reference_rows = []
    for line in (run/'final_results/sample_annotations'/f'{reference}.bed').read_text().splitlines():
        if not line.strip():
            continue
        row = line.split('\t')
        assert len(row) == 11
        reference_rows.append(row[:10] + ['REF', row[9], row[10]])
    data['samples'] = [reference] + spec['targets']
    data['reference'] = reference
    data['annotations'][reference] = reference_rows
    for name in ['calls', 'anchors', 'comparisons']:
        data[name][reference] = {}
    if not any('best_target_ID' in c for calls in data['calls'].values() for c in calls.values()):
        data['version'] += ' · 旧版判定记录，未全量重跑最佳匹配'
    template = Path(__file__).with_name('viewer.html').read_text()
    payload = json.dumps(data, ensure_ascii=False, separators=(',', ':')).replace('<', '\\u003c')
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(template.replace('/*__DATA__*/null', payload))
    print(f'{output}: {len(data["samples"])} haplotypes, {sum(map(len,data["annotations"].values()))} annotation rows, {len(matrix)} matrix rows; {output.stat().st_size/1024/1024:.1f} MB')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run', required=True, help='Completed results/02_TE directory')
    p.add_argument('--output', required=True, help='Standalone output HTML')
    args = p.parse_args()
    build(args.run, args.output)
