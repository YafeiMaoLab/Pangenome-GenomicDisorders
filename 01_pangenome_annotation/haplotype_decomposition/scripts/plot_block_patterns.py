"""Draw title-free haplotype diagrams with one colored triangle per block interval."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['pdf.fonttype'] = 42
from matplotlib.collections import PolyCollection
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter


def read_rows(path):
    with path.open(newline='') as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def write_rows(path, header, rows):
    with path.open('w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def load_patterns(results, join_gap):
    lengths = {row['path']: int(row['path_bp'])
               for row in read_rows(results / 'sample_block_coverage.tsv')}
    runs = defaultdict(list)
    colors = {}
    for row in read_rows(results / 'sample_blocks.tsv'):
        path, block, strand = row['path'], row['block_id'], row['strand']
        a, b = int(row['start_bp']), int(row['end_bp'])
        colors[block] = row['color']
        intervals = runs[path]
        if intervals and intervals[-1][2:] == (block, strand) and 0 <= a - intervals[-1][1] <= join_gap:
            intervals[-1] = (intervals[-1][0], b, block, strand)
        else:
            intervals.append((a, b, block, strand))
    groups = defaultdict(list)
    for path in lengths:
        signature = tuple((block, strand) for _, _, block, strand in runs[path])
        groups[signature].append(path)
    ordered = sorted(groups.items(), key=lambda entry: (-len(entry[1]), entry[0]))
    return lengths, runs, colors, ordered


def triangle(a, b, y, half_height, strand):
    if strand == '+':
        return [(a, y - half_height), (b, y), (a, y + half_height)]
    if strand == '-':
        return [(b, y - half_height), (a, y), (b, y + half_height)]
    return [(a, y - half_height), (b, y - half_height),
            (b, y + half_height), (a, y + half_height)]


def draw(output, mode, tracks, lengths, runs, colors, formats):
    height = max(4, min(46, 2 + len(tracks) * (.32 if mode == 'group' else .067)))
    fig, ax = plt.subplots(figsize=(14, height), layout='constrained')
    polygons = defaultdict(list)
    spans = {}
    for y, (group, path, count) in enumerate(tracks):
        if group not in spans:
            spans[group] = [y, y, count]
        spans[group][1] = y
        for a, b, block, strand in runs[path]:
            polygons[block].append(triangle(a, b, y, .43, strand))

    for block, shapes in sorted(polygons.items()):
        ax.add_collection(PolyCollection(shapes, facecolors=colors[block], edgecolors='none'))
    # Keep very small groups in the all plot and table, while skipping their
    # labels if they would be too close to the neighboring groups' labels.
    labels = [((a + b) / 2, f'{group}  n={count}')
              for group, (a, b, count) in spans.items()
              if mode == 'group' or count >= max(1, len(tracks) // 65)]
    extent = max(lengths.values())
    scale, unit = (1e6, 'Mb') if extent >= 100000 else (1000, 'kb')
    ax.set(xlim=(0, extent * 1.015), ylim=(len(tracks) - .5, -.5),
           yticks=[pos for pos, _ in labels], yticklabels=[label for _, label in labels],
           xlabel='Position')
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v / scale:g} {unit}'))
    ax.spines[['top', 'right', 'left']].set_visible(False)
    ax.tick_params(axis='y', length=0, labelsize=8)
    if polygons:
        ax.legend(handles=[Patch(facecolor=colors[b], label=b) for b in sorted(polygons)],
                  loc='lower left', bbox_to_anchor=(0, 1), ncol=min(len(polygons), 10),
                  frameon=False, fontsize=9)
    for extension in formats:
        fig.savefig(output / f'haplotypes_{mode}.{extension}', dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('results', type=Path)
    parser.add_argument('--output', type=Path, help='Default: write to results directory')
    parser.add_argument('--mode', choices=('group', 'all', 'both', 'none'), default='all')
    parser.add_argument('--plot-format', choices=('png', 'pdf', 'both'), default='both')
    parser.add_argument('--join-gap-bp', type=int, default=1000)
    args = parser.parse_args()
    formats = ('png', 'pdf') if args.plot_format == 'both' else (args.plot_format,)
    if args.join_gap_bp < 0:
        parser.error('--join-gap-bp must be nonnegative')
    output = args.output or args.results
    output.mkdir(parents=True, exist_ok=True)
    lengths, runs, colors, ordered = load_patterns(args.results, args.join_gap_bp)
    palette = ('#0072B2', '#E69F00', '#009E73', '#CC79A7',
               '#D55E00', '#56B4E9', '#665191', '#8C6D31')
    if len(colors) <= len(palette):
        colors = dict(zip(sorted(colors), palette))
    elif len(colors) <= 20:
        colors = dict(zip(sorted(colors), plt.get_cmap('tab20').colors))
    if not lengths:
        parser.error('No haplotype paths in sample_block_coverage.tsv')
    group_rows, representatives, all_paths = [], [], []
    for i, (signature, paths) in enumerate(ordered, 1):
        group = f'G{i:02d}'
        paths.sort(key=lambda path: (lengths[path], path))
        representative = paths[(len(paths) - 1) // 2]
        count = len(paths)
        representatives.append((group, representative, count))
        all_paths.extend((group, path, count) for path in paths)
        group_rows.append((group, count, representative,
                           ' '.join(block + strand for block, strand in signature)))
    write_rows(output / 'block_plot_groups.tsv',
               ['group', 'haplotypes', 'representative', 'ordered_blocks'], group_rows)
    write_rows(output / 'block_plot_group_members.tsv', ['group', 'path', 'group_size'], all_paths)
    if args.mode in ('group', 'both'):
        draw(output, 'group', representatives, lengths, runs, colors, formats)
    if args.mode in ('all', 'both'):
        draw(output, 'all', all_paths, lengths, runs, colors, formats)


if __name__ == '__main__':
    main()
