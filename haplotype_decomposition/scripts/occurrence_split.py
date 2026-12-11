"""Split representative paths using collinear self-matches of node occurrences."""

import argparse
import csv
import json
import sys
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
from numba import njit


@njit
def best_chains(pairs, positions, orientations, max_gap, reverse=False):
    scores = np.zeros(len(pairs), dtype=np.int64)
    starts = pairs.copy()
    source = positions[-1] - positions[::-1] if reverse else positions
    for k, (left, right) in enumerate(pairs):
        length = source[left + 1] - source[left]
        scores[k] = length
        for previous in range(k - 1, -1, -1):
            a, b = pairs[previous]
            dx = source[left] - source[a + 1]
            if dx > max_gap:
                break
            if a >= left or b >= right or (not reverse and left >= starts[previous, 1]):
                continue
            dy = positions[right] - positions[b + 1]
            if dx * dx + dy * dy > max_gap * max_gap:
                continue
            if not reverse and orientations[a] != orientations[left]:
                continue
            if scores[previous] + length > scores[k]:
                scores[k] = scores[previous] + length
                starts[k] = starts[previous]
    return scores, starts


def split_path(steps, lengths, max_gap, min_support):
    positions = [0]
    occurrences = defaultdict(list)
    for index, step in enumerate(steps):
        positions.append(positions[-1] + lengths[step[:-1]])
        occurrences[step].append(index)

    pairs = sorted(pair for hits in occurrences.values() for pair in combinations(hits, 2))
    reverse_pairs = sorted(
        (len(steps) - 1 - left, right)
        for step, hits in occurrences.items()
        for left in hits
        for right in occurrences.get(step[:-1] + ('-' if step.endswith('+') else '+'), ())
        if left < right
    )
    candidates = []
    for reverse, matches in ((False, pairs), (True, reverse_pairs)):
        scores, starts = best_chains(
            np.asarray(matches, dtype=np.int64).reshape(-1, 2),
            np.asarray(positions, dtype=np.int64),
            np.asarray([step.endswith('+') for step in steps]),
            max_gap,
            reverse,
        )
        for (left, right), (a, b), score in zip(matches, starts, scores):
            if score >= min_support:
                source_start, source_end = (
                    (len(steps) - 1 - left, len(steps) - a) if reverse else (a, left + 1)
                )
                candidates.append((-int(score), int(b), right + 1, int(source_start), int(source_end), reverse))

    # Select the strongest supported interval first for each later copy.
    used = []
    cuts = {0, len(steps)}
    selected = []
    for score, start, end, source_start, source_end, reverse in sorted(candidates):
        if any(start < b and a < end for a, b in used):
            continue
        used.append((start, end))
        cuts.update((start, end))
        selected.append({
            'reference_bp': [positions[source_start], positions[source_end]],
            'target_bp': [positions[start], positions[end]],
            'matched_bp': -score,
            'orientation': '-' if reverse else '+',
        })
    return positions, sorted(cuts), selected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('paths', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('gfa', type=Path)
    parser.add_argument('--max-gap', type=int, default=1000)
    parser.add_argument('--min-support', type=int, default=1000)
    args = parser.parse_args()
    csv.field_size_limit(sys.maxsize)
    with args.gfa.open() as graph:
        lengths = {row[1]: len(row[2]) for line in graph if line.startswith('S\t')
                   for row in [line.rstrip('\n').split('\t')]}
    audit = []
    with args.paths.open() as source, args.output.open('w') as destination:
        writer = csv.writer(destination, delimiter='\t', lineterminator='\n')
        for row in csv.reader(source, delimiter='\t'):
            steps = row[2].split(',')
            positions, cuts, chains = split_path(steps, lengths, args.max_gap, args.min_support)
            for a, b in zip(cuts, cuts[1:]):
                name = f'{row[1]}@{positions[a]}@{positions[b]}'
                writer.writerow([b - a, name, ','.join(steps[a:b]), '*', *row[4:8], 'dup', row[1]])
            audit.append({'path': row[1], 'cuts_bp': [positions[i] for i in cuts], 'chains': chains})
    Path('occurrence_chain_audit.json').write_text(json.dumps(audit, indent=2) + '\n')


if __name__ == '__main__':
    main()
