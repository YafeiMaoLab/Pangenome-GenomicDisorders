"""Group existing INS records by direct collinear shared-node evidence.

Input TSV columns: record_id, sample, bed, motif, nodes.
BED paths identify sample graph paths. Reference insertion coordinates are optional
metadata and never define locus identity.
"""

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path
from legacy.tr_motif import MOTIF, keep_tr, REVIEW_DISTANCE
from statistics import median

from ins_node_alignment import read_nodes
from integrate import canonical, representative


def load_records(filename):
    with filename.open() as stream:
        records = list(csv.DictReader(stream, delimiter='\t'))
    if len({r['record_id'] for r in records}) != len(records):
        raise ValueError('Record IDs must be unique')
    wanted = defaultdict(set)
    for row in records:
        row['node_set'] = set(row['nodes'].split(','))
        row['bed'] = str(Path(row['bed']).resolve())
        if not row.get('node_segments'):
            wanted[row['bed']].update(row['node_set'])
    indexes = {path: read_nodes(path, ids) for path, ids in wanted.items()}
    for row in records:
        if row.get('node_segments'):
            index = defaultdict(set)
            for node,chrom,start,end,orientation in json.loads(row['node_segments']):
                index[node].add((row['sample'],chrom,int(start),int(end),orientation))
        else:
            index = indexes[row['bed']]
        if not row['node_set'] <= index.keys():
            raise ValueError('Missing original TR nodes for ' + row['record_id'])
        row['index'] = {node: index[node] for node in row['node_set']}
        hits = [hit for values in row['index'].values() for hit in values]
        if any(hit[0] != row['sample'] for hit in hits):
            raise ValueError('Sample mismatch in ' + row['record_id'])
        if len({hit[1] for hit in hits}) != 1:
            raise ValueError('TR crosses contigs')
        row['start'] = min(hit[2] for hit in hits)
        row['end'] = max(hit[3] for hit in hits)
        row['contig'] = hits[0][1]
        if row.get('source_start') and row.get('source_end'):
            start, end = int(row['source_start']), int(row['source_end'])
            if not row['start'] <= start < end <= row['end']:
                raise ValueError('Localized TR coordinates outside node span')
            row['start'], row['end'] = start, end
            row['index'] = {node: {hit for hit in hits if hit[2] < end and hit[3] > start}
                            for node, hits in row['index'].items()}
            row['index'] = {node: hits for node, hits in row['index'].items() if hits}
            row['node_set'] = set(row['index'])
        row['node_offsets'] = {}
        for node, occurrences in row['index'].items():
            if len(occurrences) != 1:
                continue
            hit = next(iter(occurrences))
            lo, hi = max(row['start'], hit[2]), min(row['end'], hit[3])
            if lo >= hi:
                continue
            row['node_offsets'][node] = (lo-hit[2], hi-hit[2]) if hit[4] == '>' else (hit[3]-hi, hit[3]-lo)
        row['canonical'] = canonical(row['motif'])
    return records


def direct_match(a, b, threshold=None):
    if a.get('sample') and a.get('sample') == b.get('sample'):
        if a['contig'] != b['contig'] or a['start'] >= b['end'] or b['start'] >= a['end']:
            return False, 0
    shared = a['node_set'] & b['node_set']
    if 'node_offsets' not in a or 'node_offsets' not in b:
        return bool(shared), len(shared)
    supported = 0
    for node in shared:
        if node not in a['node_offsets'] or node not in b['node_offsets']:
            continue
        x, y = a['node_offsets'][node], b['node_offsets'][node]
        supported += max(0, min(x[1], y[1])-max(x[0], y[0]))
    return supported > 0, supported


def integrate(records, threshold=None):
    """Every member must directly match every existing member of its locus."""
    groups = []
    node_groups = defaultdict(set)
    audit = []
    for row in sorted(records, key=lambda r: (-(r['end']-r['start']), r['record_id'])):
        eligible = []
        candidate_groups = set()
        for node in row['node_set']:
            candidate_groups.update(node_groups[node])
        for index in sorted(candidate_groups):
            group = groups[index]
            decisions = [direct_match(row, other, threshold) for other in group]
            if all(decision[0] for decision in decisions):
                eligible.append(index)
        if len(eligible) == 1:
            groups[eligible[0]].append(row)
            reason = 'direct_node_match'
        else:
            groups.append([row])
            reason = 'multiple_locus_matches' if eligible else 'independent_locus'
        assigned = eligible[0] if len(eligible) == 1 else len(groups) - 1
        for node in row['node_set']:
            node_groups[node].add(assigned)
        audit.append(dict(record_id=row['record_id'], reason=reason, eligible_groups=eligible))
    return groups, audit


def main():
    import edlib

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--records', type=Path, required=True)
    parser.add_argument('--outdir', type=Path, required=True)
    parser.add_argument('--id-prefix', default='INS_NODE')
    args = parser.parse_args()
    records = load_records(args.records)
    if any(not r.get('source_start') or not r.get('source_end') for r in records):
        raise ValueError('Precise TR intervals are required. Run locate_ins_motifs.py on the original region records first.')
    records = [r for r in records if keep_tr(r['canonical'], r['end'] - r['start'])]
    groups, audit = integrate(records)
    args.outdir.mkdir(parents=True, exist_ok=True)
    catalog, members, motifs, overlaps = [], [], [], []
    for number, group in enumerate(groups, 1):
        uid = f'{args.id_prefix}::{number:07d}'
        support = defaultdict(set)
        for row in group:
            support[row['canonical']].add(row['sample'])
        chosen, costs, distances = representative(support, edlib)
        by_sample = defaultdict(list)
        for row in group:
            by_sample[row['sample']].append(row['end'] - row['start'])
        length = median([median(values) for values in by_sample.values()])
        seed = group[0]
        catalog.append(dict(locus_id=uid, source_bed=seed['bed'], source_sample=seed['sample'],
                            source_start=seed['start'], source_end=seed['end'], motif=chosen,
                            nodes=','.join(sorted(seed['node_set'])), tr_length_bp=length,
                            source_anchor_nodes=seed.get('anchor_nodes',''),
                            sample_count=len(by_sample), record_count=len(group),
                            ins_ids=','.join(sorted({identity for row in group for identity in row.get('ins_ids','').split(',') if identity})),
                            status='heterogeneous_review' if max(distances.values()) > REVIEW_DISTANCE else 'ok'))
        for row in group:
            members.append(dict(locus_id=uid, record_id=row['record_id'], sample=row['sample'],
                                bed=row['bed'], start=row['start'], end=row['end'], original_motif=row['motif']))
        for i, a in enumerate(group):
            for b in group[i+1:]:
                _, shared_bp = direct_match(a, b)
                overlaps.append(dict(locus_id=uid, record_A=a['record_id'], record_B=b['record_id'],
                    shared_TR_bp=shared_bp, fraction_A=shared_bp/(a['end']-a['start']),
                    fraction_B=shared_bp/(b['end']-b['start'])))
        for motif in sorted(support):
            motifs.append(dict(locus_id=uid, motif=motif, sample_support=len(support[motif]),
                               samples=','.join(sorted(support[motif])), weighted_mean_distance=costs[motif],
                               distance_to_representative=distances[motif]))
    for name, rows in [('catalog', catalog), ('members', members), ('motifs', motifs)]:
        with (args.outdir/(name+'.tsv')).open('w') as stream:
            if rows:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter='\t')
                writer.writeheader()
                writer.writerows(rows)
    (args.outdir/'audit.json').write_text(json.dumps(audit, indent=2))
    with (args.outdir/'overlap_audit.tsv').open('w') as stream:
        writer = csv.DictWriter(stream, fieldnames=['locus_id','record_A','record_B',
                                'shared_TR_bp','fraction_A','fraction_B'], delimiter='\t')
        writer.writeheader()
        writer.writerows(overlaps)
    (args.outdir/'summary.json').write_text(json.dumps(dict(records=len(records), loci=len(groups),
        rule='localized hits must overlap in graph-node sequence coordinates; region membership alone is insufficient'), indent=2))


if __name__ == '__main__':
    main()
