"""Project block labels onto each original GFA P record."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection


def load_templates(path, lengths):
    memberships = defaultdict(lambda: defaultdict(list))
    colors = {}
    template_bp = defaultdict(int)
    if path.exists():
        with path.open() as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                block = row['block_id']
                step = row['template_step']
                memberships[row['node']][block].append((int(step[:-1]), step[-1]))
                colors[block] = row['color']
                template_bp[block] += lengths[row['node']]
    return memberships, colors, template_bp


def assign(step, memberships):
    groups = memberships.get(step[:-1], {})
    if len(groups) != 1:
        return None
    block, hits = next(iter(groups.items()))
    signs = {strand for _, strand in hits}
    direction = '?' if len(signs) != 1 else ('+' if step[-1] in signs else '-')
    rank = hits[0][0] if len(hits) == 1 else None
    return block, direction, rank


def resumes_order(steps, index, pos, last_end, block, direction, previous, lengths,
                  memberships, max_gap):
    """Find a later ordered anchor without crossing conflicting evidence."""
    for candidate_index in range(index + 1, len(steps)):
        pos += lengths[steps[candidate_index - 1][:-1]]
        if pos - last_end > max_gap:
            break
        step = steps[candidate_index]
        hit = assign(step, memberships)
        if hit is None:
            if step[:-1] in memberships:
                break
            continue
        if hit[0] != block:
            break
        if hit[1] != direction:
            continue
        rank = hit[2]
        if rank is not None and (
            (direction == '+' and rank > previous) or
            (direction == '-' and rank < previous)
        ):
            return True
    return False


def project(steps, lengths, memberships, max_gap=0):
    pos = 0
    current = None
    for index, step in enumerate(steps):
        end = pos + lengths[step[:-1]]
        hit = assign(step, memberships)
        if current:
            start, last_end, start_step, last_step, block, direction, previous = current
            if hit is None and step[:-1] not in memberships and end - last_end <= max_gap:
                pos = end
                continue
            if hit and hit[:2] == (block, direction):
                rank = hit[2]
                ordered = previous is None or rank is None or (
                    (direction == '+' and rank > previous) or
                    (direction == '-' and rank < previous)
                )
            else:
                ordered = False
            if (not ordered and hit and hit[0] == block
                    and direction != '?' and previous is not None and resumes_order(
                        steps, index, pos, last_end, block, direction, previous, lengths,
                        memberships, max_gap,
                    )):
                pos = end
                continue
            if not ordered:
                yield current[:6]
                current = None
        if hit:
            block, direction, rank = hit
            if current:
                last_rank = rank if rank is not None else current[6]
                current = (current[0], end, current[2], index + 1, block, direction, last_rank)
            else:
                current = (pos, end, index, index + 1, block, direction, rank)
        pos = end
    if current:
        yield current[:6]


def graph_records(path, kind):
    with path.open() as handle:
        for line in handle:
            if line.startswith(kind + '\t'):
                yield line.rstrip('\n').split('\t')


def draw(output, names, lengths, runs, directions, colors):
    fig, ax = plt.subplots(figsize=(14, max(4, min(54, .085 * len(names) + 2))),
                           layout='constrained')
    ax.add_collection(LineCollection([[(0, i), (n, i)] for i, n in enumerate(lengths)],
                                     colors='#dddddd', linewidths=2))
    for block, intervals in runs.items():
        ax.add_collection(LineCollection(intervals, colors=colors[block], linewidths=2.5,
                                         rasterized=True))
    for direction, point_list in directions.items():
        if point_list:
            x, y = zip(*point_list)
            ax.scatter(x, y, s=5, marker={'+': '>', '-': '<', '?': 'o'}[direction],
                       c='#222222', linewidths=0, rasterized=True)
    stride = max(1, (len(names) + 69) // 70)
    ticks = range(0, len(names), stride)
    ax.set(yticks=list(ticks), yticklabels=[names[i] for i in ticks],
           xlabel='Position on original haplotype path (bp)', ylabel='GFA path',
           xlim=(0, max(lengths, default=1)), ylim=(len(names) - .5, -.5))
    ax.tick_params(axis='y', labelsize=7)
    for extension in ('png', 'pdf'):
        fig.savefig(output / f'haplotypes.{extension}', dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('gfa', type=Path)
    parser.add_argument('templates', type=Path)
    parser.add_argument('summary', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--no-plot', action='store_true', help='Export tables only')
    parser.add_argument('--min-length-ratio', type=float, default=.5,
                        help='Require min(query bp, template bp)/max(query bp, template bp) > this value')
    parser.add_argument('--max-match-gap-bp', type=int, default=1000,
                        help='Largest unassigned gap allowed between ordered hits of the same block')
    args = parser.parse_args()
    if not 0 <= args.min_length_ratio < 1 or args.max_match_gap_bp < 0:
        parser.error('Require 0 <= min-length-ratio < 1 and max-match-gap-bp >= 0')
    if not args.templates.exists() and not args.summary.exists():
        parser.error('Missing block chain output')
    lengths = {row[1]: len(row[2]) for row in graph_records(args.gfa, 'S')}
    memberships, colors, template_bp = load_templates(args.templates, lengths)
    names, path_lengths = [], []
    lines, directions = defaultdict(list), defaultdict(list)
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / 'sample_blocks.tsv').open('w') as out, (
        args.output / 'sample_block_coverage.tsv'
    ).open('w') as coverage:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        stats = csv.writer(coverage, delimiter='\t', lineterminator='\n')
        writer.writerow(['sample', 'haplotype', 'path', 'block_id', 'start_bp',
                         'end_bp', 'strand', 'color'])
        stats.writerow(['path', 'path_bp', 'assigned_bp', 'ambiguous_bp',
                        'uncolored_bp', 'block_occurrences'])
        for y, row in enumerate(graph_records(args.gfa, 'P')):
            path = row[1]
            steps = row[2].split(',')
            fields = path.split('#')
            sample, hap = fields[:2] if len(fields) == 3 else (path, '0')
            names.append(path)
            length = sum(lengths[step[:-1]] for step in steps)
            path_lengths.append(length)
            covered, count = 0, 0
            uncertain = sum(lengths[s[:-1]] for s in steps
                            if len(memberships.get(s[:-1], {})) > 1)
            for a, b, _, _, block, direction in project(steps, lengths, memberships, args.max_match_gap_bp):
                query_bp, ref_bp = b - a, template_bp[block]
                if min(query_bp, ref_bp) <= args.min_length_ratio * max(query_bp, ref_bp):
                    continue
                writer.writerow([sample, hap, path, block, a, b, direction, colors[block]])
                covered += b - a
                count += 1
                if not args.no_plot:
                    lines[block].append([(a, y), (b, y)])
                if not args.no_plot and b - a >= length * .01:
                    directions[direction].append(((a + b) / 2, y))
            stats.writerow([path, length, covered, uncertain, length - covered - uncertain, count])
    if not args.no_plot:
        draw(args.output, names, path_lengths, lines, directions, colors)


if __name__ == '__main__':
    main()
