#!/usr/bin/env python3
import argparse
import csv
import gzip
import json
from array import array
from collections import Counter
from pathlib import Path


def op(path, mode='rt'):
    return gzip.open(path,mode,newline='') if str(path).endswith('.gz') else open(path,mode.replace('t',''),newline='')


def state(value, pair, policy):
    if value not in ('1','0','-1'):
        raise ValueError('Unexpected raw feature value: '+value)
    if policy == 'annotate_only':
        return value, 'RAW_FEATURE_WITH_PAIR_ANNOTATION'
    if policy != 'require_pair_full':
        raise ValueError('Unknown refine policy')
    if pair == 'PAIR_FULL':
        return value, 'FULL_PAIR_RAW_FEATURE'
    return '.', ('FEATURE_PASS_PAIR_CONFLICT' if value == '1' else 'PAIR_NOT_FULL_OR_UNAVAILABLE')


def source_coverage(catalogue, sample, graph_regions):
    from collections import defaultdict
    from nonref_pairwise_coverage import covered, merge, read_bed

    intervals = defaultdict(list)
    with open(graph_regions) as regions:
        for line in regions:
            if not line.strip() or line.startswith('#'):
                continue
            path = line.split()[3]
            genome, haplotype, contig, start, end = path.rsplit('@', 4)
            intervals[f'{genome}#{haplotype}#{contig}'].append((int(start), int(end)))
    merged = {contig: merge(spans) for contig, spans in intervals.items()}
    checks = {}
    for fields, start, end, parts in read_bed(catalogue):
        if parts[0] == sample:
            uid = fields[11]
            contig = parts[1]
            checks[uid] = checks.get(uid, True) and covered(merged.get(contig, []), start, end)
    return checks


def refine(source, output, policy, annotation_status=None, source_checks=None):
    counts = Counter()
    annotations = None
    extra = []
    if annotation_status:
        from annotation_backfill import STATUS_FIELDS, read
        extra = STATUS_FIELDS[1:]
        annotations = {}
        for row in read(annotation_status):
            uid = row.pop('ID')
            if uid in annotations: raise ValueError('Duplicate annotation check ID')
            annotations[uid] = row
    Path(output).parent.mkdir(parents=True,exist_ok=True)
    with op(source) as src, op(output,'wt') as dst:
        r = csv.DictReader(src,delimiter='\t')
        if not {'ID','Value','reason','pair_check'} <= set(r.fieldnames or []):
            raise ValueError('Missing raw/pairwise columns')
        w = csv.DictWriter(dst,fieldnames=r.fieldnames+['raw_value','raw_reason','refined_value','refined_reason','refine_policy']+extra,delimiter='\t')
        w.writeheader()
        for row in r:
            value, reason = state(row['Value'],row['pair_check'],policy)
            if source_checks is not None and row['source_sample'] == row['target_sample']:
                full = source_checks[row['ID']]
                value = '1' if full else '.'
                reason = 'SOURCE_C_FULL' if full else 'SOURCE_C_NOT_FULL'
            row.update(raw_value=row['Value'],raw_reason=row['reason'],refined_value=value,
                       refined_reason=reason,refine_policy=policy)
            if annotations is not None:
                if row['ID'] not in annotations: raise ValueError('Annotation/status catalogue mismatch')
                row.update(annotations.pop(row['ID']))
            w.writerow(row); counts[(value,reason)] += 1
    if annotations: raise ValueError('Extra IDs in annotation checks')
    return counts


def frequency(spec, output):
    samples = spec['targets']
    if not samples or len(samples) != len(set(samples)):
        raise ValueError('Need unique nonempty population targets')
    denominator = spec.get('denominator','called')
    if denominator not in ('called','all_targets'):
        raise ValueError('Unknown denominator')
    refs = {}
    reference = spec.get('reference_sample') or spec['chm13_sample']
    with op(spec.get('reference_status_file') or spec['chm13_status']) as f:
        r = csv.DictReader(f,delimiter='\t')
        for row in r:
            uid = row['ID']
            if uid in refs or row['Value'] not in ('1','0','-1','.'):
                raise ValueError('Duplicate/invalid reference status')
            final = {'1':'1', '0':'-1', '-1':'-1', '.':'.'}[row['Value']]
            refs[uid] = (row['Value'], row['reason'], final)
    lookup = {}; ids = []
    counts = [array('I') for _ in range(4)]
    seen = array('I')
    for number, sample in enumerate(samples,1):
        n = 0
        with op(spec['refined_files'][sample]) as f:
            r = csv.DictReader(f,delimiter='\t')
            for row in r:
                uid = row['ID']; value = row['refined_value']
                if row['target_sample'] != sample or value not in ('1','0','-1','.'):
                    raise ValueError('Invalid target/refined state')
                if number == 1:
                    if uid in lookup:
                        raise ValueError('Duplicate first target ID')
                    lookup[uid] = len(ids); ids.append(uid); seen.append(0)
                    for c in counts: c.append(0)
                if uid not in lookup:
                    raise ValueError('Target catalogue differs')
                i = lookup[uid]
                if seen[i] == number:
                    raise ValueError('Duplicate target ID')
                seen[i] = number
                counts[{'1':0,'0':1,'-1':2,'.':3}[value]][i] += 1
                n += 1
        if n != len(ids):
            raise ValueError('Target catalogue row count differs')
    if not ids or set(refs) != set(ids):
        raise ValueError('Reference and population catalogue IDs differ')
    Path(output).parent.mkdir(parents=True,exist_ok=True)
    with op(output,'wt') as f:
        w = csv.writer(f,delimiter='\t')
        w.writerow(['source_sample','source_contig','source_ID','source_unique_ID',
                    'n_target_haplotypes','n_1','n_original_0','n_original_minus1','n_missing','n_called','AF_denominator',
                    'AF','AF_called','AF_all_targets',f'{reference}_Value',f'{reference}_reason',f'{reference}_PASS',f'{reference}_final','reference_status',
                    'denominator_policy'])
        for i, uid in enumerate(ids):
            parts = uid.split('::')
            if len(parts) != 3:
                raise ValueError('Invalid source ID')
            one,zero,minus1,missing = [c[i] for c in counts]
            called = one+zero+minus1
            den = called if denominator == 'called' else len(samples)
            fmt = lambda a,b: f'{a/b:.8f}' if b else 'NA'
            rv, rr, final = refs[uid]
            status = {'1':'REF', '-1':'NONREF', '.':'UNKNOWN'}[final]
            flag = {'1':'1', '-1':'0', '.':'NA'}[final]
            w.writerow([*parts,uid,len(samples),one,zero,minus1,missing,called,den,fmt(one,den),
                        fmt(one,called),fmt(one,len(samples)),rv,rr,flag,final,status,denominator])


if __name__ == '__main__':
    p = argparse.ArgumentParser(description='Pairwise-aware states and streaming AF with reference assessed before summary.'); sub = p.add_subparsers(dest='action',required=True)
    r = sub.add_parser('refine'); r.add_argument('--input',required=True); r.add_argument('--output',required=True)
    r.add_argument('--policy',choices=['require_pair_full','annotate_only'],required=True)
    r.add_argument('--annotation-status')
    r.add_argument('--source-catalogue')
    r.add_argument('--sample')
    r.add_argument('--source-graph-regions')
    r = sub.add_parser('frequency'); r.add_argument('--spec',required=True); r.add_argument('--output',required=True)
    a = p.parse_args()
    if a.action == 'refine':
        checks = source_coverage(a.source_catalogue, a.sample, a.source_graph_regions) if a.source_catalogue else None
        refine(a.input, a.output, a.policy, a.annotation_status, checks)
    else: frequency(json.loads(Path(a.spec).read_text()),a.output)
