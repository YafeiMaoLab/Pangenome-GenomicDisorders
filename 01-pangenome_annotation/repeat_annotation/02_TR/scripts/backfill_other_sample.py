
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

from ins_region_masks import sample_overlap
from recount_other_reference import count_windows, confirmed_zero
from tr_window_limit import exceeds_limit
from anchor_union_region import ANCHOR_FIELDS, SharedIndex, node_regions
from iteration_limit_policy import iteration_limit_info, limit_status


def read_table(path):
    with path.open() as stream:
        yield from csv.DictReader(stream, delimiter='\t')


def bed_windows(path, loci, pairs):
    by_chrom = defaultdict(list)
    with path.open() as stream:
        for line in stream:
            ref, a, b, contig, s, e, _, node, orientation = line.rstrip('\r\n').split('\t')
            if a and b:
                by_chrom[ref].append((node,int(float(a))-1,int(float(b)),contig,
                                      int(s),int(e),orientation=='>'))
    result = {}
    for chrom, anchors in by_chrom.items():
        index = SharedIndex(anchors)
        for uid, (start, end) in loci.items():
            support = pairs[uid]
            if chrom != support[0]['A_chr']:
                continue
            records = [r for r in index.overlapping(start,end)
                       if any(r[3]==p['B_chr'] for p in support)]
            regions=node_regions(records,start,end,details=True)
            if regions:result.setdefault(uid,set()).update(regions)
    return result


def main():
    parser = argparse.ArgumentParser(description='Backfill missing Other CN for one sample using directional pairs and graph BEDs.')
    for name in ('catalog', 'pair', 'bed-root', 'fasta', 'legacy', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument('--recount', type=Path)
    inputs.add_argument('--prepared', type=Path)
    parser.add_argument('--sample', required=True)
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
    evidence = {}
    for uid in missing:
        locus = loci[uid]
        start, end = int(locus['ref_start']), int(locus['ref_end'])
        evidence[uid] = ('.',)*len(ANCHOR_FIELDS)
        support = defaultdict(list)
        for pair in by_chrom[locus['ref_chrom']]:
            if int(pair['A_start']) <= end and int(pair['A_end']) >= start:
                support[pair['region_B']].append(pair)
        statuses[uid] = 'no_pair_candidate' if not support else 'no_internal_anchor'
        for path, matches in support.items():
            beds[path][uid] = ((start, end), matches)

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
            windows[uid].update(window)

    rows, starts, ends, mapped = [], {}, {}, []
    excluded_windows = {}
    with pysam.FastaFile(str(args.fasta)) as fasta:
        contigs = {name.rsplit('#', 1)[-1]: name for name in fasta.references}
        for uid, window in sorted((uid,w) for uid,ws in windows.items() for w in ws):
            contig, lo, hi, left, right, core_lo, core_hi, info = window
            evidence[uid] = info
            masked=sample_overlap(args.sample,contig,lo,hi)
            if masked:
                statuses[uid]='masked_target_'+masked
                excluded_windows[uid]=['.','','',contigs.get(contig,contig),lo,hi,left,right,'','','']
                continue
            if exceeds_limit(lo,hi):
                statuses[uid]='window_exceeds_limit'
                excluded_windows[uid]=['.','','',contigs.get(contig,contig),lo,hi,left,right,'','','']
                continue
            contig = contigs[contig]
            index = len(rows)
            locus = loci[uid]
            chrom = locus['ref_chrom']
            rows.append({
                0: chrom, '1': chrom, '2': locus['ref_start'], '3': locus['ref_end'],
                '5': locus['unified_motif'], '12': 'window', '13': 'window',
                'chr': contig, 'corres_path': index, 'core': (core_lo,core_hi),
            })
            starts[index], ends[index] = {'window': lo}, {'window': hi}
            mapped.append((uid, lo, hi, left, right, info))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output.parent) as directory:
        work = Path(directory)
        calls, meta = count_windows(
            rows, starts, ends, args.fasta, args.legacy, work / 'sample.END', args.sample,
            fast_overlap=args.fast_overlap,fast_distance=args.fast_distance,cache_distances=args.cache_distances,iterative_motif=args.iterative_motif
        )
        results = dict(excluded_windows)
        iteration_audit={}
        valid=defaultdict(list)
        zeros=defaultdict(list)
        blocked=set(excluded_windows) | {u for u,s in statuses.items() if s=='missing_graph_bed'}
        for expected, (window, call, (index, forward, reverse)) in enumerate(
            zip(mapped, calls, meta, strict=True)
        ):
            if index != expected:
                raise ValueError('Sample call order changed')
            uid, lo, hi, left, right, info = window
            evidence[uid] = info
            iteration_audit.pop(uid,None)
            matched = float(call[2]) > 0
            accept = matched and int(call[5]) <= hi and int(call[6]) > lo
            statuses[uid] = 'called' if accept else ('match_outside_window' if matched else 'no_call_legacy')
            if matched:
                masked=sample_overlap(args.sample,call[4],max(0,int(call[5])-1),int(call[6]))
                if masked:
                    statuses[uid]='masked_target_match_'+masked;accept=False
            iteration_info=iteration_limit_info(call[-1] if isinstance(call[-1],dict) else {},call[2])
            if iteration_info.get('hit_limit') or iteration_info.get('expanded_window_limit'):
                iteration_audit[uid]=iteration_info
                if iteration_info['invalidates_CN'] and not statuses[uid].startswith('masked_'):
                    statuses[uid]=limit_status(iteration_info);accept=False
            results[uid] = [call[2] if accept else '.', forward, reverse, call[4], lo, hi,
                            left, right, *call[5:8]]
            if confirmed_zero(call, forward, reverse):
                zero = [0, forward, reverse, call[4], lo, hi, left, right, '', '', '']
                zeros[uid].append((call[4],lo,hi,0,(zero,info)))
            else:
                blocked.add(uid)
            if accept:
                valid[uid].append((call[4],int(call[5])-1,int(call[6]),call[2],
                                   (results[uid],iteration_audit.get(uid),info)))
        from anchor_union_region import select_call
        for uid in zeros.keys() - blocked:
            winner = select_call(zeros[uid])
            if winner is None:
                statuses[uid]='ambiguous_graph_path'
                results.pop(uid,None)
            else:
                statuses[uid]='confirmed_absent'
                results[uid],evidence[uid]=winner
        for uid, hits in valid.items():
            winner=select_call(hits)
            iteration_audit.pop(uid,None)
            if winner is None:
                statuses[uid]='ambiguous_graph_path'
                results.pop(uid,None)
                evidence[uid] = ('.',)*len(ANCHOR_FIELDS)
            else:
                statuses[uid]='called'
                results[uid],info,evidence[uid]=winner
                if info: iteration_audit[uid]=info
        output = work / 'backfill.tsv' 
        with output.open('w') as stream:
            writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
            writer.writerow([
                'locus_id', 'sample', 'unified_motif', 'status', *ANCHOR_FIELDS,
                'CN', 'forward_CN', 'reverse_CN', 'sample_contig', 'window_start',
                'window_end', 'left_node', 'right_node', 'legacy_called_start',
                'legacy_called_end', 'called_motifs',
            ])
            for uid in all_missing:
                if uid in reused:
                    writer.writerow([reused[uid].get(k,'') for k in ['locus_id','sample','unified_motif','status',*ANCHOR_FIELDS,'CN','forward_CN','reverse_CN','sample_contig','window_start','window_end','left_node','right_node','legacy_called_start','legacy_called_end','called_motifs']])
                    continue
                if uid not in statuses:continue
                writer.writerow([
                    uid, args.sample, loci[uid]['unified_motif'], statuses[uid], *evidence[uid],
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
