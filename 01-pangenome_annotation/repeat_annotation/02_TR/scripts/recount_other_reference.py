"""Recount CHM13 sequence at the integrated Other loci."""

import argparse
import csv
import json
import sys
import textwrap
from tr_window_limit import MAX_WINDOW_BP
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from functools import lru_cache

import pandas as pd
import pysam
from Bio.Seq import Seq

from recount_existing import patch_legacy
from iteration_limit_policy import iteration_limit_info


class ExpandedWindowLimit(Exception):
    pass


def count_windows(rows, starts, ends, fasta, legacy_dir, result, sample, cache_sequences=True, fast_overlap=False, fast_distance=False, cache_distances=False, iterative_motif=False, cache_window_alignments=False):
    sys.path.insert(0, str(legacy_dir))
    from vnre_fun_moti import cal_cn1, expand_motif, process_vamos

    if not rows:
        return [], []
    legacy = legacy_dir / 'process_otherpos2.py'
    source = legacy.read_text()
    counter = patch_legacy(source[source.index('def generate_motif_pos'):])
    # Hard cap is explicit evidence, never disguised as failure to find a motif.
    counter=counter.replace('for index,row in examin.iterrows():',
        'for index,row in examin.iterrows():\n    _iteration_limits=[]\n    _no_hit_stops=[]')
    counter=counter.replace('        lastcn=0', '        lastcn=0\n        cncopy=None')
    cap="""            if iternum>50:
                _iteration_limits.append(dict(motif=cnmotif,rounds=50,last_cn=lastcn,
                    best_candidate_CN=cncopy[0][0] if cncopy is not None else 0))
                break"""
    if counter.count('            if iternum>10:\n                break')!=2:
        raise ValueError('Legacy iteration cap changed')
    counter=counter.replace('            if iternum>10:\n                break',cap)
    empty="""            if len(storelist)==0:
                if iternum>=10 and cncopy is None:
                    _no_hit_stops.append(dict(motif=cnmotif,rounds=iternum,reason='no_match_first_10_rounds'))
                    break"""
    if counter.count('            if len(storelist)==0:')!=2:
        raise ValueError('Legacy empty-match branches changed')
    counter=counter.replace('            if len(storelist)==0:',empty)

    counter=counter.replace('    alldflis.append(poslis)',
        "    iteration_reports.append(dict(limit=50,hit_limit=bool(_iteration_limits),limit_phases=_iteration_limits,no_hit_rounds=10,no_hit_phase_stops=_no_hit_stops))\n    alldflis.append(poslis)")

    # Stop the entire sample/locus before fetching an oversized interval.
    marker = "    if en>maxlength:\n        en=maxlength\n"
    if counter.count(marker) != 1:
        raise ValueError("Legacy contig clipping changed")
    counter = counter.replace(marker, marker + (
        "    if en-st+1 > MAX_WINDOW_BP:\n"
        "        raise ExpandedWindowLimit(dict(start=int(st), end=int(en), "
        "window_bp=int(en-st+1), round=(iterid+1)//2, direction=trans))\n"
    ))
    start = counter.index("    ini1=0")
    stop = counter.index("    if ini2==0 and ini1==0:", start)
    counter = (counter[:start] + "    expanded_limit = None\n    try:\n"
               + textwrap.indent(counter[start:stop], "    ")
               + "    except ExpandedWindowLimit as exc:\n"
                 "        expanded_limit = exc.args[0]\n        ini1=ini2=0\n"
               + counter[stop:])
    counter = counter.replace("iteration_reports.append(dict(limit=50,",
                              "iteration_reports.append(dict(expanded_window_limit=expanded_limit,limit=50,")
    if cache_sequences:
        original = '''    T2TSeq = fa.fetch(region=row['chr']+":"+str(st)+"-"+str(en))
    ref=T2TSeq.upper()
    if trans==2: ##chan2
        ref=str(Seq(T2TSeq).reverse_complement())'''
        replacement = '''    key = (st, en, trans)
    if key not in sequence_cache:
        raw_key = (st, en, 0)
        if raw_key not in sequence_cache:
            sequence_cache[raw_key] = fa.fetch(region=row['chr']+":"+str(st)+"-"+str(en))
        raw = sequence_cache[raw_key]
        sequence_cache[key] = raw.upper() if trans == 1 else str(Seq(raw).reverse_complement())
    ref = sequence_cache[key]'''
        if counter.count(original) != 1:
            raise ValueError('Legacy sequence extraction changed')
        counter = counter.replace(original, replacement)
        counter = counter.replace(
            'for index,row in examin.iterrows():',
            'for index,row in examin.iterrows():\n    sequence_cache = {}',
        )
    namespace = {
        'pd': pd, 'pysam': pysam, 'Seq': Seq, 'json': json, 'iteration_reports':[], 'MAX_WINDOW_BP':MAX_WINDOW_BP, 'ExpandedWindowLimit':ExpandedWindowLimit,
        'defaultdict': defaultdict, 'Counter': Counter,
        'cal_cn1': cal_cn1, 'expand_motif': expand_motif,
        'process_vamos': process_vamos, 'examin': pd.DataFrame(rows),
        'dic_pos_s': starts, 'dic_pos_e': ends, 'sam': sample,
        'samN': fasta.stem,
        'args': SimpleNamespace(fapath=str(fasta.parent) + '/', o=str(result)),
    }
    if cache_window_alignments:
        from copy import deepcopy
        marker = 'alldflis=[]'
        if counter.count(marker) != 1:
            raise ValueError('Legacy result initialization changed')
        # A call depends on motif, direction, expansion index and current locus.
        # Clear at each locus; never reuse across distinct coordinates/contigs.
        wrapper = '''
_uncached_generate = generate_motif_pos
_window_cache = {}
_window_hits = 0
_window_misses = 0
def generate_motif_pos(iterid, trans, molis):
    global _window_hits, _window_misses
    key = (cnmotif, iterid, trans, tuple(molis))
    if key in _window_cache:
        _window_hits += 1
        return deepcopy(_window_cache[key])
    _window_misses += 1
    value = _uncached_generate(iterid, trans, molis)
    if len(_window_cache) < 256:
        _window_cache[key] = deepcopy(value)
    return value
'''
        counter = counter.replace(marker, wrapper + '\n' + marker)
        counter = counter.replace('for index,row in examin.iterrows():', 'for index,row in examin.iterrows():\n    _window_cache.clear()')
        namespace['deepcopy'] = deepcopy
    if iterative_motif:
        from ins_cn_fast import iterative_expander
        namespace['expand_motif'] = iterative_expander(expand_motif)
    previous_distance = None
    if fast_distance or cache_distances:
        import edlib
        previous_distance = expand_motif.__globals__['motif_sim']
        def distance(motif, submotif):
            return edlib.align(motif, submotif, mode='global', task='distance' if fast_distance else 'path')['editDistance']
        if cache_distances:
            distance = lru_cache(maxsize=8192)(distance)
        def distance_only(submotif, motif_list):
            return min(distance(motif, submotif)
                       / max(len(motif), len(submotif)) for motif in motif_list)
        expand_motif.__globals__['motif_sim'] = distance_only
    if fast_overlap:
        from ins_cn_fast import test_intersect
        previous = expand_motif.__globals__['test_intersect']
        expand_motif.__globals__['test_intersect'] = test_intersect
        try:
            exec(compile(counter, str(legacy), 'exec'), namespace)
        finally:
            expand_motif.__globals__['test_intersect'] = previous
            if previous_distance is not None:
                expand_motif.__globals__['motif_sim'] = previous_distance
    else:
        try:
            exec(compile(counter, str(legacy), 'exec'), namespace)
        finally:
            if previous_distance is not None:
                expand_motif.__globals__['motif_sim'] = previous_distance
    if cache_distances:
        print('DISTANCE_CACHE', distance.cache_info(), flush=True)
    if cache_window_alignments:
        print('WINDOW_CACHE', namespace['_window_hits'], namespace['_window_misses'], flush=True)
    metadata = json.loads(Path(str(result) + '.meta.json').read_text())
    with result.open() as stream:
        reader = csv.reader(stream, delimiter='\t')
        next(reader)
        calls=list(reader)
        reports=namespace['iteration_reports']
        if len(reports)!=len(calls):raise ValueError('Iteration audit count mismatch')
        for call,report in zip(calls,reports):call.append(iteration_limit_info(report,call[2]))
        Path(str(result)+'.iterations.json').write_text(json.dumps(reports))
        return calls, metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('catalog', 'fasta', 'legacy', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--limit', type=int)
    args = parser.parse_args()
    with args.catalog.open() as stream:
        loci = list(csv.DictReader(stream, delimiter='\t'))[:args.limit]
    with pysam.FastaFile(str(args.fasta)) as fasta:
        contigs = {name.rsplit('#', 1)[-1]: name for name in fasta.references}
        lengths = dict(zip(fasta.references, fasta.lengths))

    rows, starts, ends = [], {}, {}
    for locus in loci:
        chrom = locus['ref_chrom']
        start, end = int(locus['ref_start']), int(locus['ref_end'])
        contig = contigs[chrom]
        if not 0 <= start < end <= lengths[contig]:
            raise ValueError(f"Invalid reference window for {locus['locus_id']}")
        index = len(rows)
        rows.append({
            0: chrom, '1': chrom, '2': start, '3': end,
            '5': locus['unified_motif'], '12': 'window', '13': 'window',
            'chr': contig, 'corres_path': index,
        })
        starts[index] = {'window': start}
        ends[index] = {'window': end}

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output.parent) as directory:
        work = Path(directory)
        calls, metadata = count_windows(
            rows, starts, ends, args.fasta, args.legacy, work / 'reference.END', 'CHM13'
        )

        output = work / 'reference.tsv'
        with output.open('w') as stream:
            writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
            writer.writerow([
                'locus_id', 'unified_motif', 'ref_CN', 'forward_CN', 'reverse_CN',
                'status', 'ref_contig', 'legacy_called_start', 'legacy_called_end',
                'called_motifs',
            ])
            for expected, (locus, call, (index, forward, reverse)) in enumerate(
                zip(loci, calls, metadata, strict=True)
            ):
                if index != expected:
                    raise ValueError('Reference call order changed')
                matched = float(call[2]) > 0
                overlaps = matched and (
                    int(call[5]) <= int(locus['ref_end'])
                    and int(call[6]) >= int(locus['ref_start'])
                )
                status = 'no_call_legacy'
                if matched:
                    status = 'called' if overlaps else 'match_outside_locus'
                if call[-1]['invalidates_CN']:
                    status='iteration_window_exceeds_10kb' if call[-1].get('expanded_window_limit') else 'iteration_limit_50';overlaps=False
                writer.writerow([
                    locus['locus_id'], locus['unified_motif'], call[2] if overlaps else '.',
                    forward, reverse, status, call[4],
                    *(call[5:8] if matched else ('', '', '')),
                ])
        output.replace(args.output)


if __name__ == '__main__':
    main()
