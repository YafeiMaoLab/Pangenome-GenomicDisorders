import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path
from sd_status_classifier import interval


def pair(row):
    return tuple(sorted((row['A'], row['B'])))


def spans(row):
    return tuple(sorted(interval(row, side) for side in ('ref', 'que')))


def deduplicate(rows):
    best = {}
    for row in rows:
        score = (float(row['A_sim']) + float(row['B_sim']),
                 float(row['identity']), int(row['align_len']))
        k = spans(row), row['orient']
        if k not in best or score > best[k][0]:
            best[k] = score, row
    return [row for _, row in best.values()]


def overlap(a, b):
    return max(0, min(a[2], b[2]) - max(a[1], b[1])) if a[0] == b[0] else 0


def qualifies(a, b, min_fraction=0.5):
    shorter = min(a[2]-a[1], b[2]-b[1])
    return shorter > 0 and overlap(a, b) / shorter > min_fraction


def links(kept, matrix_keys, min_fraction=0.5):
    buckets = defaultdict(list)
    for k, rows in kept.items():
        if k not in matrix_keys:
            continue
        for row in rows:
            a, b = spans(row)
            buckets[a[0], b[0]].append((a, b, k))
    edges = set()
    for entries in buckets.values():
        active = []
        for a, b, k in sorted(entries):
            active = [(x,y,j) for x,y,j in active if x[2] > a[1]]
            for x, y, j in active:
                if k != j and ((qualifies(x, a, min_fraction) and qualifies(y, b, min_fraction)) or
                               (qualifies(x, b, min_fraction) and qualifies(y, a, min_fraction))):
                    edges.add(tuple(sorted((k,j))))
            active.append((a,b,k))
    return sorted(edges)


def groups(edges):
    parent = {}
    def find(k):
        parent.setdefault(k, k)
        while k != parent[k]:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k
    for a, b in edges:
        x, y = sorted((find(a), find(b)))
        parent[y] = x
    ids = {}
    return {k: ids.setdefault(find(k), 'OG%06d' % (len(ids)+1)) for k in sorted(parent)}


def cohort(root, samples):
    counts = Counter()
    edges = set()
    for sample in samples:
        data = json.loads((root/'samples'/sample/'overlap.json').read_text())
        local = [(tuple(a),tuple(b)) for a,b in data['edges']]
        edges.update(local)
        counts.update({k for edge in local for k in edge})
    ids = groups(edges)
    (root/'overlap_groups.json').write_text(json.dumps([(*k,v) for k,v in ids.items()]))
    return ids, counts


def flag(n, total):
    return f'{int(n > 0)};{n}/{total}'


def export(root, sample, output):
    root = Path(root)
    folder = root/'samples'/sample
    local = json.loads((folder/'overlap.json').read_text())
    linked = {tuple(k) for edge in local['edges'] for k in edge}
    ids = {(a,b):g for a,b,g in json.loads((root/'overlap_groups.json').read_text())}
    fields = ('ref_chr ref_start ref_end que_chr que_start que_end match_base mismatch_base '
              'orient identity align_len matchindel SAT_cov TR_len align_ref align_query '
              'align_reflen align_quelen B A A_sim B_sim status overlap_flag overlap_group').split()
    Path(output).parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(folder/'retained.tsv.gz','rt') as src, open(output,'w',newline='') as dst:
        writer = csv.DictWriter(dst, fields, delimiter='\t', lineterminator='\n',
                                restval='.', extrasaction='ignore')
        writer.writeheader()
        for row in csv.DictReader(src, delimiter='\t'):
            k = pair(row)
            row['overlap_flag'] = int(k in linked)
            row['overlap_group'] = ids[k] if k in linked else '.'
            if row['identity'] != '.':
                row['align_ref'], row['align_query'] = row['quesou'], row['refsou']
                for side, field in [('ref','align_reflen'), ('que','align_quelen')]:
                    _, start, end = interval(row, side)
                    row[field] = end-start
            writer.writerow(row)
