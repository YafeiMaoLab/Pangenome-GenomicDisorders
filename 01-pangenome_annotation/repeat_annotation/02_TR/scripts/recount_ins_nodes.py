"""Recount distinct INS TRs using sample-to-sample graph-node anchors.

TR table columns: locus_id, source_start, source_end, motif, nodes.
Optional tr_length_bp supplies the median reliable TR length for anchor searches.
Target table columns: sample, bed, fasta.
Coordinates supplied in the TR table are sample BED half-open coordinates.
"""

import argparse
import csv
import json
import math
from collections import defaultdict
from bisect import bisect_left, bisect_right
from pathlib import Path
from tempfile import TemporaryDirectory

import pysam

from ins_node_alignment import read_nodes
from integrate import canonical, representative
from recount_other_reference import count_windows


def table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


class NodeIndex(dict):
    """Retain all evidence while indexing source TR boundary candidates."""

    def __init__(self, nodes):
        super().__init__(nodes)
        self.starts = sorted((next(iter(h))[2], next(iter(h))[3], n)
                             for n, h in nodes.items() if len(h) == 1)
        self.start_values = [h[0] for h in self.starts]
        self.ends = sorted((h[1], h[2]) for h in self.starts)
        self.end_values = [h[0] for h in self.ends]
        self.prefix_end = []
        self.ambiguous = {node:hits for node,hits in nodes.items() if len(hits)>1}
        maximum = -1
        for start, end, _ in self.starts:
            maximum = max(maximum, end)
            self.prefix_end.append(maximum)

    def boundary_items(self, start, end, budget):
        selected = {node for _, node in self.ends[
            bisect_left(self.end_values, start-budget):bisect_right(self.end_values, start)]}
        selected.update(node for _, _, node in self.starts[
            bisect_left(self.start_values, end):bisect_right(self.start_values, end+budget)])
        for point in (start, end):
            index = bisect_right(self.start_values, point)-1
            while index >= 0 and self.prefix_end[index] >= point:
                lo, hi, node = self.starts[index]
                if lo <= point <= hi:
                    selected.add(node)
                index -= 1
        return ((node, self[node]) for node in selected)

    def overlap_items(self, start, end):
        selected=set()
        index=bisect_left(self.start_values,end)-1
        while index>=0 and self.prefix_end[index]>start:
            lo,hi,node=self.starts[index]
            if lo<end and hi>start:
                selected.add(node)
            index-=1
        for node,hits in self.ambiguous.items():
            if any(h[2]<end and h[3]>start for h in hits):
                selected.add(node)
        return ((node,self[node]) for node in selected)


def source_anchors(path, loci):
    """Read one source path once, including nodes without reference coordinates."""
    nodes = defaultdict(set)
    intervals = sorted((r['start']-r['budget'], r['end']+r['budget']) for r in loci)
    starts, ends = [], []
    for lo, hi in intervals:
        if ends and lo <= ends[-1]:
            ends[-1] = max(ends[-1], hi)
        else:
            starts.append(lo)
            ends.append(hi)
    with path.open() as stream:
        for number, line in enumerate(stream, 1):
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) != 9:
                raise ValueError(f'{path}:{number}: expected nine columns')
            _, _, _, chrom, start, end, sample, node, orientation = fields
            start, end = int(start), int(end)
            if start < 0 or end <= start or orientation not in ('>', '<'):
                raise ValueError(f'{path}:{number}: invalid node')
            index = bisect_right(starts, end)-1
            if index >= 0 and ends[index] >= start:
                nodes[node].add((sample, chrom, start, end, orientation))
    return NodeIndex(nodes)


def locate(locus, source, target):
    start, end, budget = locus['start'], locus['end'], locus['budget']
    left, right = [], []
    candidates = source.boundary_items(start, end, budget) if isinstance(source, NodeIndex) else source.items()
    for node, hits in candidates:
        if len(hits) != 1 or len(target.get(node, ())) != 1:
            continue
        a, b = next(iter(hits)), next(iter(target[node]))
        if a[3] - a[2] != b[3] - b[2]:
            raise ValueError(f'Shared node length differs: {node}')
        forward = a[4] == b[4]
        if a[2] <= start < a[3]:
            point = b[2]+start-a[2] if forward else b[3]-(start-a[2])
            left.append((0, b, node, point, forward))
        elif start-budget <= a[3] <= start:
            left.append((start-a[3], b, node, b[2] if forward else b[3], forward))
        if a[2] < end <= a[3]:
            point = b[2]+end-a[2] if forward else b[3]-(end-a[2])
            right.append((0, b, node, point, forward))
        elif end <= a[2] <= end+budget:
            right.append((a[2]-end, b, node, b[3] if forward else b[2], forward))
    left.sort(key=lambda hit: hit[0])
    right.sort(key=lambda hit: hit[0])
    best = math.inf
    windows = set()
    for ld, u, ln, lp, forward in left:
        for rd, v, rn, rp, other_forward in right:
            distance = ld+rd
            if distance > best:
                break
            if u[:2] != v[:2] or forward != other_forward:
                continue
            if not ((forward and lp < rp) or (not forward and rp < lp)):
                continue
            if distance < best:
                best = distance
                windows.clear()
            windows.add((u[1], min(lp, rp), max(lp, rp), ln, rn))
    if len(windows) == 1:
        return next(iter(windows)), 'anchored'
    return None, 'ambiguous_anchors' if windows else 'no_paired_anchors'


def resolve_paths(locus, source, paths):
    """Rank distinct windows by unique shared internal TR node bases."""
    windows = {}
    audit = []
    unresolved = False
    for path, nodes in paths.items():
        window, status = locate(locus, source, nodes)
        unresolved |= status == 'ambiguous_anchors'
        support = 0
        if window:
            chrom, start, end, _, _ = window
            for node in locus['nodes']:
                hits = nodes.get(node, ())
                if len(hits) == 1:
                    hit = next(iter(hits))
                    if hit[1] == chrom:
                        support += max(0, min(end, hit[3]) - max(start, hit[2]))
            identity = window[:3]
            previous = windows.get(identity)
            if previous is None or support > previous[0]:
                windows[identity] = (support, window)
        audit.append(dict(locus_id=locus['id'], bed=str(path), status=status,
                          window=window, internal_shared_bp=support))
    if unresolved:
        return None, 'ambiguous_paths', audit
    if not windows:
        return None, 'no_paired_anchors', audit
    best = max(item[0] for item in windows.values())
    winners = [item[1] for item in windows.values() if item[0] == best]
    if len(winners) != 1:
        return None, 'ambiguous_paths', audit
    return winners[0], 'anchored', audit


def run(args):
    import edlib

    raw = table(args.tr_table)
    loci = []
    for row in raw:
        start, end = int(row['source_start']), int(row['source_end'])
        if not 0 <= start < end:
            raise ValueError('INS TR requires a nonempty source sample interval')
        motifs = [canonical(m) for m in row['motif'].split(',')]
        support = {m: {row['locus_id']} for m in motifs}
        motif, _, _ = representative(support, edlib)
        length = float(row.get('tr_length_bp') or end - start)
        if not math.isfinite(length) or length <= 0:
            raise ValueError('TR length must be finite and positive')
        loci.append(dict(id=row['locus_id'], start=start, end=end, motif=motif,
                         nodes=set(row['nodes'].split(',')),
                         budget=max(20, min(200, math.ceil(length)))))
    if len({r['id'] for r in loci}) != len(loci):
        raise ValueError('TR locus IDs must be unique; preserve independent TR identities')
    source = source_anchors(args.source_bed, loci)
    targets = table(args.targets)
    by_sample = defaultdict(list)
    for target in targets:
        by_sample[target['sample']].append(target)
    args.outdir.mkdir(parents=True, exist_ok=True)
    for sample, candidates in by_sample.items():
        if len({r['fasta'] for r in candidates}) != 1:
            raise ValueError('Candidate paths must share the same sample FASTA')
        target = candidates[0]
        if Path(sample).name != sample or sample in ('', '.', '..'):
            raise ValueError('Invalid sample key')
        fasta = Path(target['fasta'])
        paths = {}
        for candidate in candidates:
            bed = Path(candidate['bed']).resolve()
            if bed not in paths:
                paths[bed] = read_nodes(bed, set(source))
            if any(hit[0] != sample for hits in paths[bed].values() for hit in hits):
                raise ValueError('Target BED sample differs from manifest')
        nodes = defaultdict(set)
        for index in paths.values():
            for node, hits in index.items():
                nodes[node].update(hits)
        path_audit = []
        rows, starts, ends, mappings = [], {}, {}, {}
        statuses = {}
        with pysam.FastaFile(str(fasta)) as fa:
            aliases = defaultdict(list)
            for contig in fa.references:
                aliases[contig.rsplit('#', 1)[-1]].append(contig)
            for locus in loci:
                window, status, evidence = resolve_paths(locus, source, paths)
                path_audit.extend(evidence)
                statuses[locus['id']] = status
                if window is None:
                    continue
                chrom, lo, hi, left, right = window
                if len(aliases[chrom]) != 1:
                    raise ValueError(f'Unknown or ambiguous FASTA contig {chrom}')
                index = len(rows)
                rows.append({0: locus['id'], '1': locus['id'], '2': 0, '3': 0,
                             '5': locus['motif'], '12': 'window', '13': 'window',
                             'chr': aliases[chrom][0], 'corres_path': index})
                starts[index], ends[index] = {'window': lo}, {'window': hi}
                mappings[locus['id']] = (index, window)
        if not getattr(args, 'count_cn', False):
            anchor_rows = []
            for locus in loci:
                result = dict(locus_id=locus['id'], sample=sample, motif=locus['motif'],
                              anchor_budget_bp=locus['budget'], status=statuses[locus['id']],
                              sample_contig='', window_start='', window_end='', left_node='', right_node='')
                if locus['id'] in mappings:
                    _, window = mappings[locus['id']]
                    chrom, lo, hi, left, right = window
                    result.update(sample_contig=chrom, window_start=lo, window_end=hi,
                                  left_node=left, right_node=right)
                anchor_rows.append(result)
            with TemporaryDirectory(dir=args.outdir) as directory:
                temporary = Path(directory)/'anchors.tsv'
                with temporary.open('w') as stream:
                    fields = ['locus_id', 'sample', 'motif', 'anchor_budget_bp', 'status',
                              'sample_contig', 'window_start', 'window_end', 'left_node', 'right_node']
                    writer = csv.DictWriter(stream, fieldnames=fields, delimiter='\t')
                    writer.writeheader()
                    writer.writerows(anchor_rows)
                temporary.replace(args.outdir/(sample+'.tsv'))
            (args.outdir/(sample+'.paths.json')).write_text(json.dumps(path_audit, indent=2))
            continue
        with TemporaryDirectory(dir=args.outdir) as directory:
            work = Path(directory)
            calls, metadata = count_windows(rows, starts, ends, fasta, args.legacy, work/'calls.END', sample)
            if len(calls) != len(rows) or len(metadata) != len(rows):
                raise ValueError('Counter returned inconsistent row counts')
            results = []
            for locus in loci:
                result = dict(locus_id=locus['id'], sample=sample, unified_motif=locus['motif'],
                              anchor_budget_bp=locus['budget'], status=statuses[locus['id']], CN='.')
                if locus['id'] in mappings:
                    index, window = mappings[locus['id']]
                    call, meta = calls[index], metadata[index]
                    if meta[0] != index:
                        raise ValueError('Counter row order changed')
                    chrom, lo, hi, left, right = window
                    matched = float(call[2]) > 0
                    overlaps = matched and int(call[5]) <= hi and int(call[6]) > lo
                    status = 'called' if overlaps else ('outside_initial_window_review' if matched else 'no_call_legacy')
                    result.update(status=status, CN=call[2] if overlaps else '.', raw_CN=call[2],
                                  sample_contig=chrom, window_start=lo, window_end=hi,
                                  left_node=left, right_node=right, legacy_called_start=call[5],
                                  legacy_called_end=call[6], forward_CN=meta[1], reverse_CN=meta[2])
                    # Record whether the expanded match itself contains source TR nodes.
                    evidence = {n for n, hits in nodes.items() if n in locus['nodes'] and any(
                        h[1] == chrom and h[2] < int(call[6]) and h[3] > int(call[5]) for h in hits)} if matched else set()
                    result['matched_source_TR_nodes'] = ','.join(sorted(evidence))
                results.append(result)
            fields = ['locus_id', 'sample', 'unified_motif', 'anchor_budget_bp', 'status', 'CN',
                      'raw_CN', 'sample_contig', 'window_start', 'window_end', 'left_node', 'right_node',
                      'legacy_called_start', 'legacy_called_end', 'forward_CN', 'reverse_CN', 'matched_source_TR_nodes']
            with (work/'result.tsv').open('w') as stream:
                writer = csv.DictWriter(stream, fieldnames=fields, delimiter='\t')
                writer.writeheader()
                writer.writerows(results)
            (work/'result.tsv').replace(args.outdir/(sample+'.tsv'))
            (args.outdir/(sample+'.paths.json')).write_text(json.dumps(path_audit, indent=2))
    (args.outdir/'inputs.json').write_text(json.dumps(vars(args), default=str, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('source-bed', 'tr-table', 'targets', 'outdir', 'legacy'):
        parser.add_argument('--'+name, type=Path, required=True)
    parser.add_argument('--count-cn', action='store_true', help='Also run extension and CN counting')
    run(parser.parse_args())
