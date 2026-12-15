"""Project REF fragment lengths and resolve strand from the two actual graph paths."""
import argparse
import csv
from bisect import bisect_left
from functools import lru_cache
from pathlib import Path


def strand(source, direction):
    if source not in ('+', '-') or direction not in ('+', '-'):
        return '.'
    return source if direction == '+' else {'+': '-', '-': '+'}[source]


class Paths:
    def __init__(self, directory):
        self.files = {}
        if directory:
            for path in Path(directory).glob('*.bed'):
                key = path.stem.rsplit('@', 2)[0]
                self.files.setdefault(key, []).append(path)
        self.load = lru_cache(maxsize=3)(self._load)

    def _load(self, contig):
        key = contig.replace('#', '_', 1).rsplit('#', 1)[0] + '_' + contig.replace('#', '@')
        nodes = []
        for path in self.files.get(key, []):
            with path.open() as stream:
                for line in stream:
                    r = line.rstrip('\r\n').split('\t')
                    if len(r) >= 9 and r[8] in ('>', '<') and r[7] not in ('', '.'):
                        nodes.append((int(r[4]), int(r[5]), r[7], r[8]))
        nodes.sort()
        ends = []
        end = 0
        for node in nodes:
            end = max(end, node[1])
            ends.append(end)
        return nodes, ends

    def region(self, chrom, start, end):
        nodes, ends = self.load(chrom)
        found = {}
        for i in range(bisect_left(ends, start + 1), len(nodes)):
            a, b, node, sign = nodes[i]
            if a >= end:
                break
            if b > start:
                found[node] = None if node in found else sign
        return found

    def anchor(self, row):
        chrom, interval = row['source_region'].rsplit(':', 1)
        start, end = map(int, interval.split('-'))
        return self.direction((chrom, start, end),
                              (row['target_chr'], int(row['target_start']), int(row['target_end'])))

    def direction(self, source, target):
        left, right = self.region(*source), self.region(*target)
        votes = {'+' if left[k] == right[k] else '-' for k in left.keys() & right.keys()
                 if left[k] and right[k]}
        return votes.pop() if len(votes) == 1 else '.'


def orient_ref(anchors, prefix, src, dst, reference_lengths=None):
    reference_names = {}
    if reference_lengths:
        with open(reference_lengths) as stream:
            for line in stream:
                if line.strip():
                    name = line.split()[0]
                    reference_names[name.rsplit('#', 1)[-1]] = name
    paths = Paths(anchors)
    with open(src) as inp, open(dst, 'w', newline='') as out:
        rows = csv.DictReader(inp, delimiter='\t')
        writer = csv.DictWriter(out, rows.fieldnames + ['path_orientation'], delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in rows:
            direction = '.'
            if row['que_chr'] not in ('-1', '', 'NA') and row['V10'] != '-1':
                ref = row['V1']
                if '#' not in ref:
                    ref = reference_names.get(ref, ref)
                start, end = int(row['que_s']), int(row['que_e'])
                if start < 0 or end < start:
                    raise ValueError(f"Invalid target interval {row['que_chr']}:{start}-{end}")
                # V5 is the target BED fragment length, independent of strand.
                if 'V5' in row:
                    row['V5'] = str(end - start)
                direction = paths.direction((ref, int(row['V2']), int(row['V3'])),
                                            (prefix + row['que_chr'], start, end))
            row['path_orientation'] = direction
            row['V6'] = strand(row['V6'], direction)
            writer.writerow(row)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    for name in ('anchors', 'prefix', 'src', 'dst'):
        parser.add_argument(name)
    parser.add_argument('--reference-lengths')
    orient_ref(**vars(parser.parse_args()))
