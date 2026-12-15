"""Backfill missing Other CN for one sample using directional pairs and graph BEDs."""

import argparse
import csv
import json
import math
import sys
from bisect import bisect_left, bisect_right
from collections import defaultdict
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

import pysam

from recount_other_reference import count_windows
from tr_window_limit import exceeds_limit
from iteration_limit_policy import iteration_limit_info


def read_table(path):
    with path.open() as stream:
        yield from csv.DictReader(stream, delimiter='\t')


def covers(intervals, start, end):
    for lo, hi in sorted(intervals):
        if lo > start:
            break
        start = max(start, hi)
        if start >= end:
            return True
    return False


def bed_windows(path, loci, pairs):
    """Scan a path once, retaining only anchors near requested loci."""
    requests = sorted((start - budget, end + budget) for start, end, budget in loci.values())
    starts, ends = [], []
    for lo, hi in requests:
        if ends and lo <= ends[-1]:
            ends[-1] = max(ends[-1], hi)
        else:
            starts.append(lo)
            ends.append(hi)
    by_chrom = defaultdict(list)
    with path.open() as stream:
        for line in stream:
            ref, a, b, contig, s, e, _, node, orientation = line.rstrip('\r\n').split('\t')
            if not a or not b:
                continue
            # Graph BED ref columns are 1-based inclusive. Query columns are BED.
            lo, hi = int(float(a)) - 1, int(float(b))
            i = bisect_right(starts, hi) - 1
            if i >= 0 and ends[i] >= lo:
                by_chrom[ref].append((lo, hi, contig, int(s), int(e), node, orientation))

    result = {}
    for chrom, anchors in by_chrom.items():
        anchors = sorted(set(anchors))
        positions = [a[0] for a in anchors]
        max_span = max(a[1] - a[0] for a in anchors)
        for uid, (start, end, budget) in loci.items():
            support = pairs[uid]
            if chrom != support[0]['A_chr']:
                continue
            candidates = anchors[
                bisect_left(positions, start - budget - max_span):
                bisect_right(positions, end + budget)
            ]
            candidates = [
                a for a in candidates if any(
                    a[2] == p['B_chr'] and a[3] < int(p['B_end']) and a[4] > int(p['B_start'])
                    for p in support
                )
            ]
            from anchor_union_region import node_regions
            records=[(a[5],a[0],a[1],a[2],a[3],a[4],a[6]=='>') for a in candidates]
            regions=node_regions(records,start,end,budget)
            if len(regions)==1:result[uid]=regions[0]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('catalog', 'pair', 'bed-root', 'fasta', 'legacy', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument('--recount', type=Path)
    inputs.add_argument('--prepared', type=Path)
    parser.add_argument('--sample', required=True)
    parser.add_argument('--cohort',choices=['APG','HPRC2'])
    parser.add_argument('--fast-overlap',action='store_true')
    parser.add_argument('--fast-distance',action='store_true')
    parser.add_argument('--cache-distances',action='store_true')
    parser.add_argument('--iterative-motif',action='store_true')
    parser.add_argument('--limit', type=int)
    parser.add_argument('--reuse-calls',type=Path)
    parser.add_argument('--locus-ids',type=Path)
    args = parser.parse_args()

    loci = {r['locus_id']: r for r in read_table(args.catalog)}
    if args.prepared:
        lengths = json.loads((args.prepared / 'lengths.json').read_text())
        calls_file = args.prepared / (args.sample + '.called')
        called = set(calls_file.read_text().splitlines()) if calls_file.exists() else set()
    else:
        prepared = summarize_calls(args.recount)
        called = set(prepared['called'].get(args.sample, []))
        lengths = prepared['lengths']
    reused={}
    if args.reuse_calls:
        reused={r['locus_id']:r for r in read_table(args.reuse_calls) if r['status']=='called'}
    missing = [uid for uid in loci if uid not in called]
    selected=set(args.locus_ids.read_text().split()) if args.locus_ids else set(missing)
    missing=[uid for uid in missing if uid in selected]
    all_missing=missing[:]
    missing=[uid for uid in missing if uid not in reused][:args.limit]

    by_chrom = defaultdict(list)
    for pair in read_table(args.pair):
        if pair['sample_B'] == args.sample:
            by_chrom[pair['A_chr']].append(pair)
    beds, statuses = defaultdict(dict), {}
    budgets = {}
    for uid in missing:
        locus = loci[uid]
        start, end = int(locus['ref_start']), int(locus['ref_end'])
        length = lengths.get(uid, end - start)
        budget = max(20, min(200, math.ceil(length)))
        budgets[uid] = budget
        support = defaultdict(list)
        for pair in by_chrom[locus['ref_chrom']]:
            if int(pair['A_start']) < end and int(pair['A_end']) > start:
                support[pair['region_B']].append(pair)
        eligible = {
            path: matches for path, matches in support.items()
            if covers([(int(p['A_start']), int(p['A_end'])) for p in matches], start, end)
        }
        statuses[uid] = 'no_pair_full' if not eligible else 'no_unique_anchors'
        for path, matches in eligible.items():
            beds[path][uid] = ((start, end, budget), matches)

    windows = defaultdict(set)
    for region, requests in beds.items():
        path = args.bed_root / f'{args.sample}_{region}.bed'
        if not path.is_file():
            for uid in requests:
                statuses[uid] = 'missing_graph_bed'
            continue
        intervals = {uid: item[0] for uid, item in requests.items()}
        pairs = {uid: item[1] for uid, item in requests.items()}
        for uid, window in bed_windows(path, intervals, pairs).items():
            windows[uid].add(window)

    rows, starts, ends, mapped = [], {}, {}, []
    excluded_windows = {}
    with pysam.FastaFile(str(args.fasta)) as fasta:
        contigs = {name.rsplit('#', 1)[-1]: name for name in fasta.references}
        for uid, matches in windows.items():
            from anchor_union_region import merge_windows
            matches=merge_windows(matches)
            if len(matches) != 1 or statuses[uid] == 'missing_graph_bed':
                statuses[uid] = 'ambiguous_graph_path'
                continue
            contig, lo, hi, left, right = next(iter(matches))
            if args.cohort:
                from ins_region_masks import sample_overlap
                masked=sample_overlap(args.cohort,args.sample,contig,lo,hi)
                if masked:
                    statuses[uid]='masked_target_'+masked
                    excluded_windows[uid]=['.','','',contigs.get(contig,contig),lo,hi,left,right,'','','']
                    continue
            if exceeds_limit(lo,hi):
                statuses[uid]='window_exceeds_10kb'
                excluded_windows[uid]=['.','','',contigs.get(contig,contig),lo,hi,left,right,'','','']
                continue
            contig = contigs[contig]
            index = len(rows)
            locus = loci[uid]
            chrom = locus['ref_chrom']
            rows.append({
                0: chrom, '1': chrom, '2': locus['ref_start'], '3': locus['ref_end'],
                '5': locus['unified_motif'], '12': 'window', '13': 'window',
                'chr': contig, 'corres_path': index,
            })
            starts[index], ends[index] = {'window': lo}, {'window': hi}
            mapped.append((uid, lo, hi, left, right))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output.parent) as directory:
        work = Path(directory)
        calls, meta = count_windows(
            rows, starts, ends, args.fasta, args.legacy, work / 'sample.END', args.sample,
            fast_overlap=args.fast_overlap,fast_distance=args.fast_distance,cache_distances=args.cache_distances,iterative_motif=args.iterative_motif
        )
        results = dict(excluded_windows)
        iteration_audit={}
        for expected, (window, call, (index, forward, reverse)) in enumerate(
            zip(mapped, calls, meta, strict=True)
        ):
            if index != expected:
                raise ValueError('Sample call order changed')
            uid, lo, hi, left, right = window
            matched = float(call[2]) > 0
            accept = matched and int(call[5]) <= hi and int(call[6]) > lo
            statuses[uid] = 'called' if accept else ('match_outside_window' if matched else 'no_call_legacy')
            if matched and args.cohort:
                from ins_region_masks import sample_overlap
                masked=sample_overlap(args.cohort,args.sample,call[4],max(0,int(call[5])-1),int(call[6]))
                if masked:
                    statuses[uid]='masked_target_match_'+masked;accept=False
            iteration_info=iteration_limit_info(call[-1] if isinstance(call[-1],dict) else {},call[2])
            if iteration_info.get('hit_limit') or iteration_info.get('expanded_window_limit'):
                iteration_audit[uid]=iteration_info
                if iteration_info['invalidates_CN'] and not statuses[uid].startswith('masked_'):
                    statuses[uid]=iteration_info['limit_effect'] if iteration_info.get('expanded_window_limit') else 'iteration_limit_50';accept=False
            results[uid] = [call[2] if accept else '.', forward, reverse, call[4], lo, hi,
                            left, right, *call[5:8]]
        output = work / 'backfill.tsv'
        with output.open('w') as stream:
            writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
            writer.writerow([
                'locus_id', 'sample', 'unified_motif', 'status', 'anchor_budget_bp',
                'CN', 'forward_CN', 'reverse_CN', 'sample_contig', 'window_start',
                'window_end', 'left_node', 'right_node', 'legacy_called_start',
                'legacy_called_end', 'called_motifs',
            ])
            for uid in all_missing:
                if uid in reused:
                    writer.writerow([reused[uid].get(k,'') for k in ['locus_id','sample','unified_motif','status','anchor_budget_bp','CN','forward_CN','reverse_CN','sample_contig','window_start','window_end','left_node','right_node','legacy_called_start','legacy_called_end','called_motifs']])
                    continue
                if uid not in statuses:continue
                writer.writerow([
                    uid, args.sample, loci[uid]['unified_motif'], statuses[uid], budgets[uid],
                    *results.get(uid, ['.'] + [''] * 10),
                ])
        output.replace(args.output)
        args.output.with_suffix('.iterations.json').write_text(json.dumps(iteration_audit))


def summarize_calls(recount):
    called, spans = defaultdict(set), defaultdict(lambda: defaultdict(list))
    for record in read_table(recount):
        if record['status'] != 'called':
            continue
        uid, sample = record['locus_id'], record['sample']
        called[sample].add(uid)
        span = int(record['sample_end']) - int(record['sample_start']) + 1
        if span > 0:
            spans[uid][sample].append(span)
    return {
        'called': {sample: sorted(ids) for sample, ids in called.items()},
        'lengths': {
            uid: median([median(values) for values in by_sample.values()])
            for uid, by_sample in spans.items()
        },
    }


if __name__ == '__main__':
    if len(sys.argv) == 4 and sys.argv[1] == 'prepare':
        source, out = map(Path, sys.argv[2:])
        summary = summarize_calls(source)
        out.mkdir(parents=True, exist_ok=True)
        (out / 'lengths.json').write_text(json.dumps(summary['lengths']))
        for sample, ids in summary['called'].items():
            (out / (sample + '.called')).write_text('\n'.join(ids) + '\n')
    else:
        main()
