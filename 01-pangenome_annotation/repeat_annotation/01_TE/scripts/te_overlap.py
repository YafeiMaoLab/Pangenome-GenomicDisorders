import argparse
import gzip
from collections import Counter
from pathlib import Path

import yaml


def identifiers(field):
    return {uid for uid in field.split(';')
            if uid != '.' and not uid.endswith((':AMBIGUOUS', ':UNDETERMINED'))}


def sample_links(path, fraction, parent):
    intervals = []
    with path.open() as stream:
        for line in stream:
            fields = line.rstrip('\n').split('\t')
            for uid in identifiers(fields[-1]):
                intervals.append((fields[0], int(fields[1]), int(fields[2]), uid))

    def root(uid):
        parent.setdefault(uid, uid)
        while parent[uid] != uid:
            parent[uid] = parent[parent[uid]]
            uid = parent[uid]
        return uid

    active = []
    linked = set()
    for contig, start, end, uid in sorted(intervals):
        active = [item for item in active if item[0] == contig and item[2] > start]
        for _, left, right, other in active:
            if uid == other or min(end, right) - start <= fraction * min(end - start, right - left):
                continue
            linked.update((uid, other))
            a, b = root(uid), root(other)
            parent[max(a, b)] = min(a, b)
        active.append((contig, start, end, uid))
    return linked


def export(matrix, beds, output, fraction):
    if not 0 <= fraction <= 1:
        raise ValueError('overlap_flag_min_fraction must be between 0 and 1')
    parent = {}
    counts = Counter()
    paths = sorted(beds.glob('*.bed'))
    if not paths:
        raise ValueError('No TE sample BEDs found')
    for path in paths:
        linked = sample_links(path, fraction, parent)
        counts.update(linked)
        with path.open() as src, path.with_suffix('.pending').open('w') as dst:
            for line in src:
                prefix, labels = line.rstrip('\n').rsplit('\t', 1)
                hits = sorted(identifiers(labels) & linked)
                dst.write('\t'.join((prefix, hits[0] if hits else '.', labels)) + '\n')

    roots = sorted(uid for uid in parent if parent[uid] == uid)
    groups = {uid: f'OG{i:06d}' for i, uid in enumerate(roots, 1)}
    for uid in sorted(parent):
        groups[uid] = groups[parent[uid]]
    for path in paths:
        pending = path.with_suffix('.pending')
        with pending.open() as src, path.open('w') as dst:
            for line in src:
                prefix, uid, labels = line.rsplit('\t', 2)
                dst.write('\t'.join((prefix, groups.get(uid, '.'), labels)))
        pending.unlink()

    with gzip.open(matrix, 'rt') as src, gzip.open(output, 'wt') as dst:
        dst.write(next(src).rstrip('\n') + '\toverlap_flag\toverlap_group\n')
        for line in src:
            uid = line.split('\t', 1)[0]
            n = counts[uid]
            flag = f'{int(n > 0)};{n}/{len(paths)}'
            dst.write(line.rstrip('\n') + '\t' + flag + '\t' + groups.get(uid, '.') + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('matrix', type=Path)
    parser.add_argument('beds', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('config', type=Path)
    args = parser.parse_args()
    thresholds = yaml.safe_load(args.config.read_text()).get('thresholds', {})
    export(args.matrix, args.beds, args.output, float(thresholds.get('overlap_flag_min_fraction', 0)))
