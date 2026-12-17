"""Label score passes by best hit and fallback calls by retained comparison edges."""
import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path


def read_tsv(path):
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'rt', newline='') as stream:
        yield from csv.DictReader(stream, delimiter='\t')


def overlap_labels(nonref, sample_prefix):
    """Read historical catalogue exclusions once, excluding rejected overlaps."""
    result = defaultdict(lambda: defaultdict(set))
    catalogue = nonref / 'catalogue'
    excluded = {(r['sample'], r['contig'], r['ID'])
                for r in read_tsv(catalogue / 'group_decisions.tsv')
                if r['action'] == 'ASSOCIATED_NOT_ADDED'}
    for r in read_tsv(catalogue / 'association_audit.tsv'):
        sample = r['target_sample']
        key = (r['target_contig'], r['target_ID'])
        if (sample, *key) in excluded and r.get('passes_thresholds', '1') == '1':
            result[sample][key].add(sample_prefix + r['source_unique_ID'])
    return result


def fallback_labels(sample, ref_dir, refined, ref_ids, overlaps, missing, matrix, sample_prefix):
    """Describe unassigned groups without promoting them to decision evidence."""
    labels = defaultdict(set)
    for r in read_tsv(ref_dir / 'ref_related_ids.tsv'):
        key = (r['contig'], r['sample_te_id'])
        if key not in missing:
            continue
        ids = ref_ids[r['ref_id']]
        if len(ids) != 1:
            raise ValueError('Cannot resolve reference ID uniquely: ' + r['ref_id'])
        labels[key].add(next(iter(ids)) + ':AMBIGUOUS')
    for key in missing:
        for uid in overlaps.get(key, ()):
            if uid not in matrix:
                raise ValueError('Unknown catalogue anchor: ' + uid)
            labels[key].add(uid + ':AMBIGUOUS')
    for r in read_tsv(refined):
        if r['source_sample'] != sample or r['refined_reason'] != 'SOURCE_C_NOT_FULL':
            continue
        key = (r['source_contig'], r['source_ID'])
        uid = sample_prefix + r['ID']
        if key in missing and not labels.get(key) and matrix[uid][sample] == '.':
            labels[key].add(uid + ':UNDETERMINED')
    return labels


def label(spec_path, matrix_path, output_dir):
    spec = json.loads(Path(spec_path).read_text())
    nonref = Path(spec['output_dir'])
    parent = Path(spec['nonref_root'])
    targets = spec['targets']
    matrix = {row['ID']: row for row in read_tsv(matrix_path)}
    ref_ids = defaultdict(set)
    with open(spec['reference_bed']) as stream:
        reference = [line.rstrip('\n').split('\t') for line in stream if line.strip()]
    for fields in reference:
        uid = 'REF::' + fields[0].rsplit('#', 1)[-1] + '::' + fields[9]
        if uid not in matrix:
            raise ValueError('Reference annotation absent from matrix: ' + uid)
        ref_ids[fields[9]].add(uid)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    sample_prefix = 'NONREF::' if any(i.startswith('NONREF::') for i in matrix) else 'SAMPLE::'
    exclusions = overlap_labels(nonref, sample_prefix)
    report = {}
    ref_sample = spec.get('reference_sample') or spec['chm13_sample']
    for uid, values in matrix.items():
        if uid.startswith('REF::'):
            values[ref_sample] = '1'
    for record in read_tsv(nonref/'frequency'/f'nonref.frequency.with_{ref_sample}.tsv.gz'):
        matrix[sample_prefix + record['source_unique_ID']][ref_sample] = record[f'{ref_sample}_final']
    for sample in [*targets, ref_sample]:
        is_ref = sample == ref_sample
        job = '_reference_' + ref_sample if is_ref else sample
        source = nonref / 'annotation_supplement' / job / 'RM_TE_clean.supplemented.bed'
        with source.open() as stream:
            rows = [line.rstrip('\n').split('\t') for line in stream if line.strip()]
        if any(len(row) != 12 for row in rows):
            raise ValueError('Expected 12-column sample annotation: ' + str(source))
        # Older supplemented BEDs retained the reference length after projection.
        if not is_ref:
            for row in rows:
                if row[10] == 'REF':
                    row[4] = str(int(row[2]) - int(row[1]))
        groups = {(row[0], row[11]) for row in rows}
        links = defaultdict(set)
        counts = Counter()
        native_links = []
        unresolved = []

        def add(key, uid, kind, call):
            if uid not in matrix:
                raise ValueError('Evidence ID absent from matrix: ' + uid)
            if key not in groups:
                raise ValueError('Evidence TE absent from final sample BED: ' + repr((sample, key, uid)))
            links[key].add(uid)
            native_links.append(dict(matrix_ID=uid, contig=key[0], sample_TE_ID=key[1], evidence_type=kind, final_value=matrix[uid][sample],
                                     reason=call['reason'], evaluation_ID=call['evaluation_ID'],
                                     comparison_group=call['comparison_group'], raw_value=call['Value']))
            counts[kind] += 1
            counts['evidence_call_state_' + matrix[uid][sample]] += 1

        added = defaultdict(set)
        for record in read_tsv(source.parent / 'supplement_audit.tsv'):
            if record['new_clean_ID']:
                added[record['source_ID']].add((record['target_chr'], record['new_clean_ID']))

        def decision_links(evidence_dir, reference=False):
            calls = list(read_tsv(evidence_dir / 'decision_calls.tsv.gz'))
            comparisons = {}
            for group in read_tsv(evidence_dir / 'comparison_groups.tsv.gz'):
                key = (group['group'], group['target_contig'])
                if key in comparisons:
                    raise ValueError('Duplicate comparison group: ' + repr(key))
                comparisons[key] = group
            seen = set()
            for call in calls:
                if call['ID'] in seen:
                    raise ValueError('Expected one selected decision per source ID')
                seen.add(call['ID'])
                if reference:
                    prefix, contig, source_id = call['ID'].split('::')
                    if prefix != 'REF':
                        raise ValueError('Invalid reference evidence ID: ' + call['ID'])
                    uid = 'REF::' + contig.rsplit('#', 1)[-1] + '::' + source_id
                else:
                    uid = sample_prefix + call['ID']
                if uid not in matrix:
                    raise ValueError('Decision ID absent from matrix: ' + uid)
                counts['decision_' + call['reason']] += 1
                value = matrix[uid][sample]
                if is_ref and value != '1':
                    continue
                expected = {'1': '1', '0': '-1', '-1': '-1'}.get(call['Value'])
                if value != '.' and value != expected:
                    raise ValueError(f'{sample} {uid}: decision {call["Value"]} disagrees with matrix {value}')
                if 'best_target_ID' not in call:
                    raise ValueError(f'{sample}: regenerate feature evidence with best-target ranking')
                best = call['best_target_ID']
                if best:
                    contig, te_id = best.rsplit('::', 1)
                    if contig != call['target_contig']:
                        raise ValueError('Best target outside selected contig: ' + uid)
                if call['reason'] == 'SCORE_AND_LENGTH_PASS':
                    if best:
                        add((contig, te_id), uid, 'best_score_anchor_match', call)
                    elif added[call['ID']]:
                        for key in sorted(added[call['ID']]):
                            if key[0] != call['target_contig']:
                                raise ValueError('Supplement outside selected contig: ' + uid)
                            add(key, uid, 'projected_annotation', call)
                    else:
                        unresolved.append(dict(matrix_ID=uid, reason=call['reason'],
                                               target_contig=call['target_contig'],
                                               evaluation_ID=call['evaluation_ID'],
                                               explanation='Native score position exists; no compatible target TE'))
                if call['reason'] not in ('ANNOTATION_MATCH', 'ANNOTATION_DIFFERENT'):
                    continue
                key = (call['comparison_group'], call['target_contig'])
                if key not in comparisons:
                    raise ValueError('Selected annotation comparison is missing: ' + repr(key))
                group = comparisons[key]
                if call['ID'] not in group['source_IDs'].split('|'):
                    raise ValueError('Decision source absent from its comparison group')
                if call['Value'] != group['Value']:
                    raise ValueError('Decision and comparison-group states disagree')
                retained = set(filter(None, call['comparison_target_IDs'].split('|')))
                if not retained.issubset(group['target_IDs'].split('|')):
                    raise ValueError('Comparison edge outside retained group: ' + uid)
                for target in sorted(retained):
                    contig, te_id = target.rsplit('::', 1)
                    if contig != call['target_contig']:
                        raise ValueError('Comparison target outside selected contig: ' + uid)
                    add((contig, te_id), uid, 'reference_comparison' if reference else 'sample_comparison', call)

        if is_ref:
            for row in reference:
                uid = 'REF::' + row[0].rsplit('#', 1)[-1] + '::' + row[9]
                links[row[0], row[9]].add(uid)
        else:
            decision_links(parent / sample / 'decision_evidence', reference=True)
        decision_links(nonref / 'annotation_check' / job)
        # A retained supplement may predate the SAMPLE public ID prefix.
        with (source.parent / 'projections.tsv').open() as src, (output_dir / (sample + '.projections.tsv')).open('w') as dst:
            for line in src:
                if sample_prefix == 'SAMPLE::':
                    line = line.replace('NONREF::', 'SAMPLE::').replace('NONREF_OVERLAP', 'SAMPLE_OVERLAP').replace('NONREF_TRANSFER', 'SAMPLE_TRANSFER')
                dst.write(line)
        # Catalogue membership alone does not establish a sample call.
        with gzip.open(output_dir / (sample + '.sources.tsv.gz'), 'wt', newline='') as stream:
            writer = csv.writer(stream, delimiter='\t')
            writer.writerow(['matrix_ID', 'contig', 'sample_TE_ID', 'final_value'])
            for uid, values in matrix.items():
                if uid.startswith(sample_prefix + sample + '::'):
                    _, _, contig, te_id = uid.split('::')
                    writer.writerow([uid, contig, te_id, values[sample]])
        fields = ['matrix_ID', 'contig', 'sample_TE_ID', 'evidence_type', 'final_value',
                  'reason', 'evaluation_ID', 'comparison_group', 'raw_value']
        with gzip.open(output_dir / (sample + '.evidence.tsv.gz'), 'wt', newline='') as stream:
            writer = csv.DictWriter(stream, fields, delimiter='\t')
            writer.writeheader()
            seen_evidence = set()
            for record in native_links:
                key = tuple(record[f] for f in fields)
                if key not in seen_evidence:
                    writer.writerow(record)
                    seen_evidence.add(key)
        fallback = {}
        if not is_ref:
            fallback = fallback_labels(sample, parent / sample, spec['refined_files'][sample],
                                       ref_ids, exclusions[sample], groups - links.keys(), matrix, sample_prefix)
        status_counts = Counter()
        temporary = output_dir / (sample + '.bed.partial')
        with temporary.open('w') as stream:
            for row in rows:
                key = (row[0], row[11])
                labels = sorted(links.get(key) or fallback.get(key, ()))
                if not is_ref:
                    if sample_prefix == 'SAMPLE::' and row[10] in ('NONREF_OVERLAP', 'NONREF_TRANSFER'):
                        row[10] = row[10].replace('NONREF_', 'SAMPLE_')
                    status = 'DIRECT' if links.get(key) else labels[0].rsplit(':', 1)[1] if labels else 'UNASSIGNED'
                    status_counts[status] += 1
                if is_ref:
                    if not labels:
                        continue
                    row = row[:9] + [row[11]]
                stream.write('\t'.join(row + [';'.join(labels) if labels else '.']) + '\n')
        temporary.replace(output_dir / (sample + '.bed'))
        assigned = set().union(*links.values()) if links else set()
        positive = {uid for uid, row in matrix.items() if row[sample] == '1'}
        report[sample] = dict(annotation_fragments=len(rows), labeled_fragments=sum(
                              bool(links.get(k) or fallback.get(k)) for k in ((r[0], r[11]) for r in rows)),
                              sample_fragment_status=dict(status_counts),
                              matrix_ids_assigned=len(assigned), positive_calls_without_annotation_link=sorted(positive-assigned),
                              unresolved_score_annotation_identity=unresolved, evidence_counts=dict(counts))
    (output_dir / 'labeling_report.json').write_text(json.dumps(report, indent=2) + '\n')
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--spec', required=True)
    parser.add_argument('--matrix', required=True)
    parser.add_argument('--output-dir', required=True)
    args = parser.parse_args()
    report = label(args.spec, args.matrix, args.output_dir)
    print('Labeled {} target haplotypes and the reference'.format(len(report)-1))
