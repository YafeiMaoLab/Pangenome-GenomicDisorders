#!/usr/bin/env python3
import argparse
import csv
import heapq
from collections import defaultdict
from pathlib import Path


def interval(row, prefix):
    start, end = int(row[prefix + '_start']), int(row[prefix + '_end'])
    if end <= start:
        raise ValueError('Expected end > start: ' + repr(row))
    return row[prefix + '_chr'], start, end


def contains(outer, inner):
    return outer[1] <= inner[1] and outer[2] >= inner[2]


def related(a1, b1, a2, b2, tolerance):
    for x2, y2 in ((a2, b2), (b2, a2)):
        if a1[0] != x2[0] or b1[0] != y2[0]:
            continue
        if contains(a1, x2) and contains(b1, y2):
            return True
        if contains(x2, a1) and contains(y2, b1):
            return True
        if all(abs(x[i] - y[i]) <= tolerance
               for x, y in ((a1, x2), (b1, y2)) for i in (1, 2)):
            return True
    return False


def main():
    parser = argparse.ArgumentParser(description='Preserve SD rows and append unique row IDs and directly related row IDs.')
    parser.add_argument('input', help='Input comma-delimited ALL.SD.filt')
    parser.add_argument('-o', '--output', default='ALL.SD.filt.related.csv')
    parser.add_argument('--boundary-bp', type=int, default=100)
    args = parser.parse_args()
    if args.boundary_bp < 0:
        parser.error('--boundary-bp must be nonnegative')
    if Path(args.input).resolve() == Path(args.output).resolve():
        parser.error('Output must differ from input')
    groups = defaultdict(list)
    with open(args.input, newline='', encoding='utf-8-sig') as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames
        required = {'ref_chr', 'ref_start', 'ref_end', 'que_chr',
                    'que_start', 'que_end', 'orient'}
        if not fields or not required.issubset(fields):
            parser.error('Missing columns: ' + ', '.join(sorted(required - set(fields or []))))
        if {'row_id', 'related_ids'} & set(fields):
            parser.error('Input already contains row_id or related_ids')
        rows = list(reader)
    for index, row in enumerate(rows):
        a, b = interval(row, 'ref'), interval(row, 'que')
        if a > b:
            a, b = b, a
        groups[(a[0], b[0], row['orient'])].append((a, b, index))
    links = [[] for _ in rows]
    edges = 0
    for group in groups.values():
        group.sort(key=lambda x: (x[0][1], x[0][2], x[2]))
        active, ends = {}, []
        for current in group:
            a2, b2, n2 = current
            while ends and ends[0][0] < a2[1]:
                _, expired = heapq.heappop(ends)
                active.pop(expired, None)
            for a1, b1, n1 in active.values():
                if related(a1, b1, a2, b2, args.boundary_bp):
                    links[n1].append(n2 + 1)
                    links[n2].append(n1 + 1)
                    edges += 1
            active[n2] = current
            heapq.heappush(ends, (a2[2] + args.boundary_bp, n2))
    with open(args.output, 'w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=fields + ['row_id', 'related_ids'])
        writer.writeheader()
        for row_id, (row, neighbors) in enumerate(zip(rows, links), 1):
            writer.writerow(dict(row, row_id=row_id,
                                 related_ids='-'.join(map(str, sorted(neighbors)))))
    print('Rows preserved:', len(rows))
    print('Related row pairs:', edges)
    print('Rows with related IDs:', sum(bool(x) for x in links))
    print('Output:', args.output)


if __name__ == '__main__':
    main()
