#!/usr/bin/env python3
"""Directional source-to-target SD anchor coverage; no REF projection."""
import argparse
import csv
import json
import pickle
import re
import time
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path
import status_tools as old

POLICY = 'sd_directional_pairwise_v1'
CHECK_HEADER = ['A','B','sample','A_check','B_check','A_source_key','B_source_key',
                'A_source_bp','B_source_bp','A_covered_bp','B_covered_bp','filled_status']
EXTRA = ['record_origin','fill_A_check','fill_B_check']
old.INTEGER_RE = re.compile(r'[0-9]+(?:\.0+)?')
old.CHECK_HEADER = CHECK_HEADER


def dump(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + '.tmp')
    with temp.open('wb') as f:
        pickle.dump(value, f, protocol=pickle.HIGHEST_PROTOCOL)
    temp.replace(path)


def load(path):
    with open(path, 'rb') as f:
        return pickle.load(f)


def parse_anchor(text, native_key):
    chrom, span = text.rsplit(':', 1)
    start, end = map(old.integer, span.split('-'))
    if end <= start:
        raise ValueError('Empty/reversed anchor: ' + text)
    if '#' in chrom:
        sample, hap, contig = chrom.split('#', 2)
        key = sample + '_' + hap
    else:
        if not native_key:
            raise ValueError('Bare anchor requires native_reference_key: ' + text)
        key, contig = native_key, chrom
    if '/' in key or '\\' in key:
        raise ValueError('Unsafe source key: ' + key)
    return key, contig, start, end


def normalized_key(key):
    if '#' in key:
        sample, hap = key.rsplit('#', 1)
        return sample + '_' + hap
    return key


def prepare(args):
    spec = json.loads(Path(args.spec).read_text())
    aliases = spec.get('pair_key_aliases', {})
    for source, target in aliases.items():
        if aliases.get(target, target) != target:
            raise ValueError('Non-idempotent/cyclic pair_key_aliases: '+source+' -> '+target+' -> '+aliases[target])

    def canonical(key):
        return aliases.get(key, key)
    names = old.read_names(spec.get('cor_name_files', []))
    roots = [Path(p) for p in spec['pair_roots']]
    files = {}
    for root in roots:
        for p in sorted(root.glob('*.tsv')):
            if p.stem in files:
                raise ValueError('Ambiguous duplicate source pair file: ' + p.stem)
            files[p.stem] = str(p.resolve())
    pairs = set()
    for path in spec['statuses'].values():
        _, rows = old.read_status(path)
        pairs.update(rows)
    anchors = {}
    sources = defaultdict(list)
    for anchor in sorted({a for pair in pairs for a in pair}):
        key, chrom, start, end = parse_anchor(anchor, spec.get('native_reference_key'))
        key = canonical(key)
        anchors[anchor] = (key, chrom, start, end)
        sources[key].append(anchor)
    targets = {}
    for sample in spec['target_samples']:
        key = names.get(sample.casefold())
        if key is not None:
            key = normalized_key(key)
        else:
            m = re.fullmatch(r'(.+)_hap(\d+)', sample, re.I)
            if m:
                key = m[1] + '_' + m[2]
            else:
                choices = {k for k in set(files) | set(sources)
                           if k.rsplit('_', 1)[0].casefold() == sample.casefold()}
                # Explicit aliases also resolve reference directory names.
                choices.update(v for k, v in aliases.items()
                               if k.rsplit('_', 1)[0].casefold() == sample.casefold())
                if len(choices) != 1:
                    raise ValueError(f'Cannot resolve target {sample}: {sorted(choices)}')
                key = choices.pop()
        targets[sample] = canonical(key)
    if len(set(targets.values())) != len(targets):
        raise ValueError('Multiple targets resolve to the same pairwise key')
    bundle = dict(backfill_policy=POLICY, pairs=sorted(pairs), anchors=anchors,
                  sources=dict(sources), samples=targets, pair_files=files,
                  all_input_samples=sorted(spec['statuses']))
    dump(args.bundle, bundle)
    out = Path(args.bundle).parent.parent
    with (out/'samples.tsv').open('w', newline='') as f:
        w = csv.writer(f, delimiter='\t'); w.writerow(['sample','pair_key','status_file'])
        for s, k in sorted(targets.items()): w.writerow([s,k,spec['statuses'][s]])
    with (out/'anchor_sources.tsv').open('w', newline='') as f:
        w = csv.writer(f, delimiter='\t'); w.writerow(['anchor','source_key','contig','start','end','pair_file'])
        for a,(k,c,s,e) in anchors.items(): w.writerow([a,k,c,s,e,files.get(k,'')])
    print(f'Pairs={len(pairs)} anchors={len(anchors)} sources={len(sources)} targets={len(targets)}', flush=True)


class Index:
    def __init__(self, entries):
        self.entries = sorted(entries)
        self.ends = []
        end = -1
        for s,e,a in self.entries:
            end = max(end,e); self.ends.append(end)

    def hits(self, start, end):
        i = bisect_right(self.ends, start)
        while i < len(self.entries):
            s,e,a = self.entries[i]
            if s >= end: break
            if e > start: yield a
            i += 1


def covered_bp(intervals, start, end):
    i = max(0,bisect_right(intervals,(start,float('inf')))-1)
    total = 0
    while i < len(intervals):
        s,e = intervals[i]
        if s >= end: break
        total += max(0,min(end,e)-max(start,s))
        i += 1
    return total


def source(args):
    b = load(args.bundle)
    if b['backfill_policy'] != POLICY: raise ValueError('Wrong bundle policy')
    key = args.source
    entries = defaultdict(list)
    for a in b['sources'][key]:
        _,c,s,e = b['anchors'][a]; entries[c].append((s,e,a))
    indexes = {c:Index(v) for c,v in entries.items()}
    selected = set(b['samples'].values())
    seen = set()
    intervals = defaultdict(list)
    path = b['pair_files'].get(key)
    exists = path is not None and Path(path).is_file()
    last = time.monotonic()
    rows = 0
    if exists:
        with open(path, newline='', encoding='utf-8-sig') as f:
            r = csv.DictReader(f, delimiter='\t')
            required = {'sample_A','sample_B','region_A','region_B','A_chr','A_start','A_end','B_chr','B_start','B_end'}
            if not required.issubset(r.fieldnames or []): raise ValueError('Missing pair columns: '+path)
            for rows,row in enumerate(r,1):
                if row['sample_A'] != key: raise ValueError(f'{path}:{rows+1}: unexpected sample_A')
                target = row['sample_B']
                if target not in selected: continue
                seen.add(target)
                s,e,bs,be = [old.integer(row[c]) for c in ['A_start','A_end','B_start','B_end']]
                if e<s or be<bs: raise ValueError(f'{path}:{rows+1}: reversed interval')
                index = indexes.get(row['A_chr'])
                if e>s and be>bs and index is not None and next(index.hits(s,e),None) is not None:
                    intervals[target,row['A_chr']].append((s,e))
                if time.monotonic()-last > 30:
                    print(f'{key}: rows={rows}', flush=True); last=time.monotonic()
    out = Path(args.output); out.mkdir(parents=True,exist_ok=True)
    unions = {k:old.merged(v) for k,v in intervals.items()}
    for target in sorted(selected):
        checks = {}
        for a in b['sources'][key]:
            _,c,s,e = b['anchors'][a]
            # The same haplotype uses identical coordinates, even without a self TSV.
            if target == key:
                checks[a] = ('PAIR_FULL', e-s)
                continue
            bp = covered_bp(unions.get((target,c),[]),s,e)
            state = ('SOURCE_PAIR_FILE_MISSING' if not exists else
                     'TARGET_NO_RELATION_ROWS' if target not in seen else
                     'PAIR_FULL' if bp == e-s else 'PAIR_PARTIAL' if bp else 'PAIR_NONE')
            # Sparse results; no-overlap reason is reconstructed from metadata.
            if bp: checks[a] = (state,bp)
        dump(out/(target+'.pkl'), dict(policy=POLICY,source=key,target=target,
             exists=exists,seen=target in seen,checks=checks))
    (out/'complete.json').write_text(json.dumps(dict(policy=POLICY,source=key,
        pair_file=path,exists=exists,rows_scanned=rows,target_keys=sorted(seen)),indent=2))
    print(f'{key}: rows={rows} file_exists={exists}',flush=True)


def backfill_status(a_check, b_check):
    return 'FAIL' if a_check == b_check == 'PAIR_FULL' else '.'


def fill(args):
    b = load(args.bundle)
    if b['backfill_policy'] != POLICY: raise ValueError('Wrong bundle policy')
    target = b['samples'][args.sample]
    fields, existing = old.read_status(args.input)
    if set(fields) & set(EXTRA): raise ValueError('Already annotated input')
    rechecks = old.recheck_original_dups(args.input,existing)
    checks = {}
    for key,anchors in b['sources'].items():
        data = load(Path(args.source_dir)/key/(target+'.pkl'))
        if data['policy'] != POLICY or data['source'] != key or data['target'] != target:
            raise ValueError('Stale/mismatched source result')
        default = ('SOURCE_PAIR_FILE_MISSING' if not data['exists'] else
                   'TARGET_NO_RELATION_ROWS' if not data['seen'] else 'PAIR_NONE')
        for a in anchors: checks[a] = data['checks'].get(a,(default,0))
    for path in [args.output,args.details]: Path(path).parent.mkdir(parents=True,exist_ok=True)
    with open(args.output,'w',newline='') as f, open(args.details,'w',newline='') as d:
        w = csv.DictWriter(f,fieldnames=fields+EXTRA);w.writeheader()
        audit = csv.writer(d);audit.writerow(CHECK_HEADER)
        counts = Counter()
        for pair in b['pairs']:
            a,c = pair
            if pair in existing:
                row = dict(existing[pair],record_origin='original',fill_A_check='',fill_B_check='')
                if pair in rechecks: row['status'] = rechecks[pair]
            else:
                ac,abp = checks[a]; bc,bbp = checks[c]
                state = backfill_status(ac,bc)
                row = dict(A=a,B=c,status=state,record_origin='backfilled',fill_A_check=ac,fill_B_check=bc)
                ak,_,s,e = b['anchors'][a]; bk,_,s2,e2 = b['anchors'][c]
                audit.writerow([a,c,args.sample,ac,bc,ak,bk,e-s,e2-s2,abp,bbp,state])
            w.writerow(row);counts[row['status']]+=1
    print(args.sample,dict(counts),flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    subs = p.add_subparsers(dest='command',required=True)
    for command,fields in [('prepare',['spec','bundle']),('source',['bundle','source','output']),
                           ('fill',['bundle','sample','input','output','details','source-dir']),
                           ('summarize',['bundle','outdir'])]:
        sub = subs.add_parser(command)
        for field in fields: sub.add_argument('--'+field,required=True)
    args = p.parse_args()
    dict(prepare=prepare,source=source,fill=fill,summarize=old.summarize)[args.command](args)

if __name__ == '__main__': main()
