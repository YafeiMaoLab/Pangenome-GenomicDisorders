
import argparse
import csv
from collections import defaultdict
from pathlib import Path


def read_nodes(path, wanted=None):
    nodes = defaultdict(set)
    with Path(path).open() as stream:
        for number, line in enumerate(stream, 1):
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) != 9:
                raise ValueError(f'{path}:{number}: expected nine columns')
            _, _, _, contig, start, end, sample, node, strand = fields
            if wanted is not None and node not in wanted:
                continue
            start, end = int(start), int(end)
            if start < 0 or end <= start or strand not in ('>', '<'):
                raise ValueError(f'{path}:{number}: invalid node coordinates')
            nodes[node].add((sample, contig, start, end, strand))
    return nodes


def align_nodes(source, target, gap=0):
    if gap < 0:
        raise ValueError('gap must be nonnegative')
    groups = defaultdict(list)
    ambiguous = []
    for node in sorted(source.keys() & target.keys()):
        if len(source[node]) != 1 or len(target[node]) != 1:
            ambiguous.append(node)
            continue
        a, b = next(iter(source[node])), next(iter(target[node]))
        if a[3] - a[2] != b[3] - b[2]:
            raise ValueError(f'Shared node {node} has different lengths')
        strand = '+' if a[4] == b[4] else '-'
        groups[a[0], a[1], b[0], b[1], strand].append((a[2], a[3], b[2], b[3], node))
    blocks = []
    for key, matches in sorted(groups.items()):
        current = None
        for start, end, query_start, query_end, node in sorted(matches):
            if current:
                query_gap = query_start - current['b_end'] if key[-1] == '+' else current['b_start'] - query_end
                reference_gap = start - current['a_end']
                if 0 <= reference_gap <= gap and 0 <= query_gap <= gap:
                    current['a_end'] = end
                    current['b_start'] = min(current['b_start'], query_start)
                    current['b_end'] = max(current['b_end'], query_end)
                    current['nodes'].append(node)
                    continue
            current = dict(zip(('sample_A', 'contig_A', 'sample_B', 'contig_B', 'strand'), key))
            current.update(a_start=start, a_end=end, b_start=query_start, b_end=query_end, nodes=[node])
            blocks.append(current)
    return blocks, ambiguous


def main():
    parser = argparse.ArgumentParser(description='Align two sample graph BEDs by unique shared nodes and merge collinear anchors.')
    parser.add_argument('--source-bed', type=Path, required=True)
    parser.add_argument('--target-bed', type=Path, required=True)
    parser.add_argument('--gap', type=int, default=0)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    blocks, ambiguous = align_nodes(read_nodes(args.source_bed), read_nodes(args.target_bed), args.gap)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fields = ['sample_A', 'contig_A', 'sample_B', 'contig_B', 'strand', 'a_start', 'a_end', 'b_start', 'b_end', 'nodes']
    with args.output.open('w') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        for block in blocks:
            writer.writerow({**block, 'nodes': ','.join(block['nodes'])})
    args.output.with_suffix('.ambiguous_nodes.txt').write_text('\n'.join(ambiguous))


if __name__ == '__main__':
    main()
