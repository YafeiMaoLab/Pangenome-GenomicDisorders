"""Shared SD status policy: principal contig pair, source-local coverage unions.

Four strict score thresholds are retained. Only mutually compatible pieces
from the SAME source pair/orientation may contribute to a coverage union.
"""
import argparse
import csv
import json
import re
from decimal import Decimal, InvalidOperation
from collections import defaultdict
from contextlib import ExitStack
from pathlib import Path

POLICY = 'principal_contig_source_union_v1'
FIELDS = ['A','B','status','n_rows','original_A_len','original_B_len',
          'merged_sample_A_len','merged_sample_B_len']
SCORES = ('A_sim','B_sim','reflenratio','quelenratio')


def coordinate(text):
    """Accept exact integral decimal/scientific forms, never truncate floats."""
    try:
        value=Decimal(str(text).strip())
    except InvalidOperation as exc:
        raise ValueError('Invalid coordinate: '+repr(text)) from exc
    if not value.is_finite() or value < 0 or value != value.to_integral_value():
        raise ValueError('Expected a nonnegative integer coordinate: '+repr(text))
    return int(value)


def region(text):
    chrom, coordinates = text.rsplit(':', 1)
    number=r'[+]?(?:[0-9]+(?:[.][0-9]*)?|[.][0-9]+)(?:[eE][+-]?[0-9]+)?'
    match=re.fullmatch('('+number+')-('+number+')',coordinates)
    if match is None:
        raise ValueError('Invalid region coordinates: '+text)
    start,end=map(coordinate,match.groups())
    if end <= start:
        raise ValueError('Invalid region: ' + text)
    return chrom, start, end


def interval(row, side):
    value = row[side+'_chr'], coordinate(row[side+'_start']), coordinate(row[side+'_end'])
    if value[2] <= value[1]:
        raise ValueError('Invalid SD coordinates: ' + repr(value))
    return value


def union_length(intervals):
    groups = defaultdict(list)
    for c,s,e in intervals:
        groups[c].append((s,e))
    total = 0
    for spans in groups.values():
        merged = []
        for s,e in sorted(spans):
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(e,merged[-1][1])
            else:
                merged.append([s,e])
        total += sum(e-s for s,e in merged)
    return total


def same_interval(a,b,threshold=.95):
    if a[0] != b[0]:
        return False
    bp = max(0,min(a[2],b[2])-max(a[1],b[1]))
    return bp/(a[2]-a[1]) >= threshold and bp/(b[2]-b[1]) >= threshold


def same_pair(left,right,threshold=.95):
    a,b,o = left
    x,y,p = right
    return o == p and ((same_interval(a,x,threshold) and same_interval(b,y,threshold))
                      or (same_interval(a,y,threshold) and same_interval(b,x,threshold)))


def overlap(a,b):
    return a[0] == b[0] and min(a[2],b[2]) > max(a[1],b[1])


def normalize(row):
    a,b = interval(row,'ref'), interval(row,'que')
    pa,pb = float(row['A_sim']),float(row['B_sim'])
    sa,sb = row.get('quesou','').strip(),row.get('refsou','').strip()
    if bool(sa) != bool(sb):
        raise ValueError('Both quesou and refsou are required for union coverage')
    sa,sb = (region(sa),region(sb)) if sa else (None,None)
    if row['A'] > row['B']:
        a,b,sa,sb,pa,pb = b,a,sb,sa,pb,pa
    if sa and (sa[0]!=a[0] or sb[0]!=b[0]):
        raise ValueError('Source and aligned chromosomes disagree')
    return dict(a=a,b=b,sa=sa,sb=sb,pa=pa,pb=pb,orient=row['orient'],
                passing_scores=[float(row[k]) for k in SCORES])


def compatible(rows):
    # Do not turn one-to-many/crossing evidence into one full-length copy.
    for i,r in enumerate(rows):
        for t in rows[i+1:]:
            if overlap(r['a'],t['a']) != overlap(r['b'],t['b']):
                return False
            if not overlap(r['a'],t['a']):
                da = t['a'][1]-r['a'][1]
                db = t['b'][1]-r['b'][1]
                if (da*db > 0) != (r['orient'] == '+'):
                    return False
    return True


def candidate(rows, threshold):
    sa,sb = rows[0]['sa'],rows[0]['sb']
    a = (rows[0]['a'][0],min(r['a'][1] for r in rows),max(r['a'][2] for r in rows))
    b = (rows[0]['b'][0],min(r['b'][1] for r in rows),max(r['b'][2] for r in rows))
    ratios = None
    if sa:
        def fraction(side,source):
            pieces = [(r[side][0],max(source[1],r[side][1]),min(source[2],r[side][2])) for r in rows]
            return union_length([v for v in pieces if v[2]>v[1]])/(source[2]-source[1])
        ratios = fraction('a',sa),fraction('b',sb)
    single = any(all(x > threshold for x in r['passing_scores']) for r in rows)
    safe = compatible(rows)
    merged = (len({(r['a'],r['b']) for r in rows})>1 and safe and ratios is not None
              and all(x>threshold for x in ratios)
              and all(r['pa']>threshold and r['pb']>threshold for r in rows))
    return dict(a=a,b=b,orient=rows[0]['orient'],source_A=sa,source_B=sb,
                row_count=len(rows),coverage=ratios,compatible=safe,
                passing=single or merged,basis='single' if single else 'union' if merged else 'none',
                projection_min=min(min(r['pa'],r['pb']) for r in rows),
                support_bp=union_length([r['a'] for r in rows])+union_length([r['b'] for r in rows]))


def classify(rows, threshold=.75, same_copy_overlap=.95):
    # same_copy_overlap remains accepted for existing callers. Independent
    # loci now require disjoint intervals, not a reciprocal-overlap cutoff.
    if not rows:
        raise ValueError('Cannot classify an empty pair')
    pairs={tuple(sorted((r['A'],r['B']))) for r in rows}
    if len(pairs)!=1:
        raise ValueError('Expected one A/B pair')
    normalized=[normalize(r) for r in rows]
    groups=defaultdict(list)
    for i,r in enumerate(normalized):
        # No source metadata: retain individual-row tests; never guess a union
        # denominator from the already-trimmed alignment intervals.
        key=(r['a'][0],r['b'][0],r['sa'],r['sb'],r['orient']) if r['sa'] else ('row',i)
        groups[key].append(r)
    candidates=[candidate(rs,threshold) for rs in groups.values()]
    contigs=defaultdict(list)
    for c in candidates:
        contigs[c['a'][0],c['b'][0]].append(c)
    def rank(item):
        key,values=item
        # Best candidate quality, never number of alternative contigs/rows.
        best=max((int(v['passing']),v['projection_min'],
                  min(v['coverage']) if v['coverage'] else 0.,v['support_bp']) for v in values)
        return best
    principal=sorted(contigs.items(),key=lambda item:(tuple(-x for x in rank(item)),item[0]))[0][0]
    selected=contigs[principal]
    passing=[c for c in selected if c['passing']]
    dup=False
    for i,c in enumerate(passing):
        for d in passing[i+1:]:
            # Selected ends have the same respective chromosomes. A fully
            # disjoint interval at either end indicates an independent locus.
            if not overlap(c['a'],d['a']) or not overlap(c['b'],d['b']):
                dup=True
    status='DUP' if dup else 'PASS' if passing else 'MERGED' if len(rows)>1 else 'FAIL'
    chosen_rows=[r for r in normalized if (r['a'][0],r['b'][0])==principal]
    result=dict(status=status,n_rows=str(len(rows)),
                merged_sample_A_len=str(union_length([r['a'] for r in chosen_rows])) if status=='MERGED' else '',
                merged_sample_B_len=str(union_length([r['b'] for r in chosen_rows])) if status=='MERGED' else '')
    result['audit']=dict(policy=POLICY,principal_contigs=principal,candidates=candidates,
                         ignored_contig_pairs=[k for k in sorted(contigs) if k!=principal],
                         reason='independent_passing_loci' if dup else 'passing_principal_candidate' if passing else 'no_passing_candidate',
                         threshold=threshold,overlap_parameter_retained_for_cli_compatibility=same_copy_overlap)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input');parser.add_argument('-o','--output',default='anchor_status.csv')
    parser.add_argument('--threshold',type=float,default=.75)
    parser.add_argument('--same-copy-overlap',type=float,default=.95,help='Compatibility option; independent loci now require disjoint intervals')
    parser.add_argument('--audit',help='Optional JSONL audit preserving every original record, candidates and principal contigs')
    args=parser.parse_args()
    if not 0<=args.threshold<=1 or not 0<args.same_copy_overlap<=1:
        parser.error('Invalid threshold')
    if Path(args.input).resolve()==Path(args.output).resolve():
        parser.error('Output must differ from input')
    if args.audit and Path(args.audit).resolve() in {Path(args.input).resolve(),Path(args.output).resolve()}:
        parser.error('Audit must differ from input/output')
    pairs=defaultdict(list)
    with open(args.input,newline='',encoding='utf-8-sig') as f:
        reader=csv.DictReader(f)
        required=set(SCORES)|{'A','B','ref_chr','ref_start','ref_end','que_chr','que_start','que_end','orient'}
        if not required.issubset(reader.fieldnames or []):
            parser.error('Missing columns: '+','.join(sorted(required-set(reader.fieldnames or []))))
        for row in reader:pairs[tuple(sorted((row['A'],row['B'])))].append(row)
    with ExitStack() as stack:
        f=stack.enter_context(open(args.output,'w',newline='',encoding='utf-8'))
        audit=stack.enter_context(open(args.audit,'w',encoding='utf-8')) if args.audit else None
        writer=csv.DictWriter(f,fieldnames=FIELDS);writer.writeheader()
        for (a,b),rows in pairs.items():
            d=classify(rows,args.threshold,args.same_copy_overlap)
            writer.writerow(dict(A=a,B=b,original_A_len=region(a)[2]-region(a)[1],
                                 original_B_len=region(b)[2]-region(b)[1],**{k:v for k,v in d.items() if k!='audit'}))
            if audit:audit.write(json.dumps(dict(A=a,B=b,**d['audit'],raw_rows=rows),ensure_ascii=False)+'\n')

if __name__=='__main__':main()
