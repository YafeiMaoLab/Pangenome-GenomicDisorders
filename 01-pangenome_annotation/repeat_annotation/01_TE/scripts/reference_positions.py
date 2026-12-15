"""Reference placements of individual TE fragments from shared graph nodes."""
from bisect import bisect_left, bisect_right
from collections import defaultdict
import json
from pathlib import Path

FIELDS = ['fragment_ID', 'projection_status', 'projected_bp', 'location_type', 'ref_chr',
          'ref_start', 'ref_end', 'ref_orientation', 'filled_ref_gap_bp',
          'anchor_side', 'anchor_distance_bp']


def chains(segments):
    """Join collinear segments in query order. Neither gap may reach 50 bp."""
    groups = defaultdict(set)
    for x, y, chrom, a, b, direction in segments:
        groups[chrom, direction].add((x, y, a, b))
    for (chrom, direction), pieces in sorted(groups.items()):
        last = None
        for x, y, a, b in sorted(pieces):
            if last:
                gap = a - last[2] if direction == '+' else last[1] - b
                if 0 <= x - last[0] < 50 and 0 <= gap < 50:
                    lo, hi = min(lo, a), max(hi, b)
                    filled += gap
                else:
                    yield chrom, lo, hi, direction, filled
                    lo, hi, filled = a, b, 0
            else:
                lo, hi, filled = a, b, 0
            last = y, a, b
        yield chrom, lo, hi, direction, filled


class Placement:
    def __init__(self, start, end):
        self.start, self.end = start, end
        self.segments = set()
        self.nearest = defaultdict(set)
        self.distance = None

    def accept(self, node):
        s, e, chrom, a, b, direction = node
        x, y = max(s, self.start), min(e, self.end)
        if x < y:
            if direction == '+':
                left, right = a + x - s, a + y - s
            else:
                left, right = b - (y - s), b - (x - s)
            self.segments.add((x, y, chrom, left, right, direction))
            return
        if e <= self.start:
            side, distance = 'left', self.start - e
            pos = b if direction == '+' else a
        elif s >= self.end:
            side, distance = 'right', s - self.end
            pos = a if direction == '+' else b
        else:
            return
        if self.distance is None or distance < self.distance:
            self.distance = distance
            self.nearest.clear()
        if distance == self.distance:
            self.nearest[chrom, pos].add((side, direction))

    def fields(self):
        if self.segments:
            covered, cursor = 0, self.start
            for x, y, *_ in sorted(self.segments):
                covered += max(0, y - max(x, cursor))
                cursor = max(cursor, y)
            state = 'FULL' if covered == self.end - self.start else 'PARTIAL'
            positions = [(c, a, b, sign, gap, '.', '.') for c, a, b, sign, gap in chains(self.segments)]
            kind = 'PROJECTED_FRAGMENT'
        elif self.nearest:
            state, covered = 'NO_SHARED_FRAGMENT', 0
            kind = 'NEAREST_ANCHOR_TIED' if len(self.nearest) > 1 else 'NEAREST_ANCHOR'
            positions = []
            for (chrom, pos), evidence in sorted(self.nearest.items()):
                sides, signs = map(set, zip(*evidence))
                sign = signs.pop() if len(signs) == 1 else '.'
                side = sides.pop() if len(sides) == 1 else 'both'
                positions.append((chrom, pos, pos+1, sign, '.', side, self.distance))
        else:
            state, covered, kind = 'NO_SHARED_FRAGMENT', 0, 'NO_ANCHOR'
            positions = [('.',) * 7]
        return [state, covered, kind, *(';'.join(map(str, col)) for col in zip(*positions))]


def scan(path, queries, reference):
    # Each query uses only nodes on its own assembly contig. Keep one
    # chromosome and sample in memory at a time, even for split paths.
    nodes = defaultdict(list)
    with open(path) as stream:
        for line in stream:
            r = line.rstrip('\r\n').split('\t')
            if len(r) < 9 or r[3] not in queries or r[8] not in ('>', '<'):
                continue
            sign = reference.get(r[7])
            if not sign or r[1] in ('', '.', 'NA') or r[2] in ('', '.', 'NA'):
                continue
            s, e = int(r[4]), int(r[5])
            # Reference columns are 1-based inclusive, sample columns are BED.
            a, b = int(float(r[1])) - 1, int(float(r[2]))
            if a < 0 or e <= s or e-s != b-a:
                continue
            nodes[r[3]].append((s, e, r[0], a, b, '+' if sign == r[8] else '-'))
    for contig, data in nodes.items():
        data.sort()
        by_end = sorted(data, key=lambda row: row[1])
        ends = [row[1] for row in by_end]
        max_ends = []
        for node in data:
            max_ends.append(max(node[1], max_ends[-1] if max_ends else 0))
        for item in queries[contig]:
            lo = bisect_right(max_ends, item.start)
            hi = bisect_left(data, (item.end,))
            for i in range(lo, hi):
                if data[i][1] > item.start:
                    item.accept(data[i])
            if item.segments:
                continue
            i = bisect_right(ends, item.start)
            if i:
                for j in range(bisect_left(ends, ends[i-1]), i):
                    item.accept(by_end[j])
            if hi < len(data):
                for j in range(hi, bisect_left(data, (data[hi][0]+1,))):
                    item.accept(data[j])


def annotate(fragments, reference, manifest):
    queries = defaultdict(lambda: defaultdict(list))
    pending = []
    for rows in fragments.values():
        for index, row in enumerate(rows, 1):
            s, e = int(row['start']), int(row['end'])
            contig = row['contig'].rsplit('#', 1)[-1]
            row['fragment_ID'] = index
            if row['annotation_type'] == 'REF':
                row.update(zip(FIELDS[1:], ['REFERENCE_SELF', e-s, 'REFERENCE_FRAGMENT',
                                           contig, s, e, '+', 0, '.', '.']))
            else:
                item = Placement(s, e)
                queries[row['source_sample']][contig].append(item)
                pending.append((row, item))
    if pending:
        beds = defaultdict(dict)
        for entry in json.loads(Path(manifest).read_text())['sample_beds']:
            beds[entry['chrom']][entry['sample']] = entry['bed']
        if not beds:
            raise ValueError('No graph paths in sample_beds')
        for chrom, files in beds.items():
            if reference not in files:
                raise ValueError(f'Missing graph path for reference {reference} on {chrom}')
            signs = {}
            with open(files[reference]) as stream:
                for line in stream:
                    r = line.rstrip('\r\n').split('\t')
                    if len(r) >= 9 and r[8] in ('>', '<'):
                        if signs.setdefault(r[7], r[8]) != r[8]:
                            signs[r[7]] = None
            for sample in queries:
                if sample not in files:
                    raise ValueError(f'Missing graph path for {sample} on {chrom}')
                scan(files[sample], queries[sample], signs)
    for row, item in pending:
        row.update(zip(FIELDS[1:], item.fields()))
