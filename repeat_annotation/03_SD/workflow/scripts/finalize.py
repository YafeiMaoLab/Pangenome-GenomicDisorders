"""Portable recovery bridge, strict candidate filtering, matrices and AF.

Biological decisions use the snapshotted production classifier and region core.
"""
import csv
import gzip
import json
from pathlib import Path
from collections import defaultdict, Counter
import region_core as core
from sd_status_classifier import classify, coordinate

LABELS = ['PASS', 'FAIL', 'MERGED', 'DUP', '.', 'REGION_EXCLUDED']

def key(r):
    return tuple(sorted((r['A'], r['B'])))

def readcsv(p):
    with open(p, newline='') as f:
        rd = csv.DictReader(f)
        return rd.fieldnames, list(rd)

def writecsv(p, fields, rows):
    p = Path(p); p.parent.mkdir(parents=True, exist_ok=True)
    with p.open('w', newline='') as f:
        w = csv.DictWriter(f, fields); w.writeheader(); w.writerows(rows)

def finalize_sample(cfg, sample, out):
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    root = Path(cfg['outdir']); run = Path(cfg['run'])
    fields, states = readcsv(root/'pairwise/samples'/f'{sample}.completed.csv')
    _, proposals = readcsv_tsv(root/'refine'/sample/'final/pair_results.tsv')
    changes = {key(r): r for r in proposals if r['old_status'] in ['FAIL','MERGED'] and r['new_status'] in ['PASS','DUP']}
    states_by_key = {key(r): r for r in states}
    for k, r in changes.items():
        if states_by_key[k]['status'] != r['old_status']:
            raise ValueError('Recovery baseline mismatch: '+str(k))
        states_by_key[k]['status'] = r['new_status']
    source = run/'04_STA'/sample
    schema = (source/'header').read_text().splitlines()[0].split('\t')
    if len(schema) != 26:
        raise ValueError('Expected production 26-column SD header')
    original = defaultdict(list)
    for _, r in core.schema_rows(source/'ALL.SD.init', schema):
        if key(r) not in changes:
            original[key(r)].append(r)
    found = set()
    with gzip.open(root/'refine'/sample/'final/row_audit.json.gz', 'rt') as f:
        for record in json.load(f):
            raw = record['raw_row']; k = key(raw)
            if k not in changes or not record['filter_pass']:
                continue
            r = {name: str(raw.get(name,'')) for name in schema}
            end = record['ends']['que']
            r.update(SAT_cov=str(end['satellite_fraction']), TR_len=str(end['repeat_bp']), len=str(end['length']))
            original[k].append(r); found.add(k)
    if found != set(changes):
        raise ValueError('Recovery has no real retained SD evidence')
    (out/'header').write_text('\t'.join(schema)+'\n')
    with (out/'ALL.SD.refined.init').open('w') as f:
        w = csv.DictWriter(f, schema, delimiter='\t', lineterminator='\n')
        w.writerows(r for rows in original.values() for r in rows)
    core.REGION_ROOT = Path(cfg['region_root'])
    masks = core.Masks(cfg.get('region_cohort', cfg['cohort']))
    kept = {}; decisions = {}; audits = []
    for k, rows in original.items():
        retained = []; removed = 0; why = set()
        for members in core.groups(rows):
            c = core.candidate([n for r,n in members], .75)
            a,b = masks.check(c['a']), masks.check(c['b'])
            keep = a['keep'] and b['keep']; reasons = []
            for side, e in [('end1',a),('end2',b)]:
                if not e['fully_covered_C']: reasons.append(side+'_NOT_FULLY_COVERED_C')
                if e['overlap_AB']: reasons.append(side+'_OVERLAP_AB')
            if keep: retained.extend(r for r,n in members)
            else: removed += 1; why.update(reasons)
            audits.append(dict(A=k[0], B=k[1], candidate=c, end1=a, end2=b, keep=keep, reasons=reasons))
        kept[k] = retained; decisions[k] = (removed, sorted(why))
    mapping = defaultdict(lambda: [0,0,set()])
    no_sd = {key(r) for r in states if r['status'] != '.' and key(r) not in original}
    for rel in ['02_refSD/sam_cor/2_ALIGN','03_nonref/02_ITER/3_PAIR_PATH','03_nonref/03_DUP/3_PAIR_PATH']:
        p = run/rel/sample/'AL_sim_delnosam.txt'
        if not p.exists(): continue
        for line in p.read_text().splitlines():
            v = line.split('\t')
            if len(v) != 10: raise ValueError('Bad mapping row: '+str(p))
            k = tuple(sorted(v[:2]))
            if k not in no_sd: continue
            a=(v[2],coordinate(v[4]),coordinate(v[5])); b=(v[6],coordinate(v[8]),coordinate(v[9]))
            if a[1]>=a[2] or b[1]>=b[2]: continue
            ends = [masks.check(a),masks.check(b)]
            mapping[k][0]+=1; mapping[k][1]+=int(all(e['keep'] for e in ends))
            for side,e in zip(['end1','end2'],ends):
                if not e['fully_covered_C']: mapping[k][2].add(side+'_NOT_FULLY_COVERED_C')
                if e['overlap_AB']: mapping[k][2].add(side+'_OVERLAP_AB')
    for r in states:
        k=key(r); old=r['status']; new=old; assessment='UNCHANGED_DOT' if old=='.' else 'UNKNOWN_NO_COORDINATES'; reason=''
        if old != '.':
            if k in original:
                removed, reasons = decisions[k]; reason=','.join(reasons)
                if not kept[k]: new='REGION_EXCLUDED'; assessment='ALL_SD_CANDIDATES_EXCLUDED'
                elif removed: new=classify(kept[k],threshold=.75)['status']; assessment='PARTIAL_CANDIDATES_EXCLUDED_RECLASSIFIED'
                else: assessment='ALL_SD_CANDIDATES_RETAINED'
            elif k in mapping:
                n, passed, reasons=mapping[k]; reason=','.join(sorted(reasons))
                assessment='MAPPING_RETAINED_NO_SD' if passed else 'ALL_MAPPINGS_EXCLUDED_NO_SD'
                if not passed: new='REGION_EXCLUDED'
            if old in ['PASS','DUP'] and k not in original:
                raise ValueError('Qualified pair has no SD evidence: '+str(k))
        r.update(status=new,region_original_status=old,region_assessment=assessment,region_reason=reason,region_SD_rows=str(len(kept.get(k,[]))),refine_recovered_pair=str(k in changes))
    extra=['region_original_status','region_assessment','region_reason','region_SD_rows','refine_recovered_pair']
    writecsv(out/'completed.csv', fields+extra, states)
    with (out/'ALL.SD.init').open('w') as f:
        csv.DictWriter(f,schema,delimiter='\t',lineterminator='\n').writerows(r for rows in kept.values() for r in rows)
    with gzip.open(out/'candidate_region_audit.jsonl.gz','wt') as f:
        for a in audits: f.write(json.dumps(a)+'\n')
    pass_keys={key(r) for r in states if r['status']=='PASS'}
    coords=[]
    for a in audits:
        if a['keep'] and key(a) in pass_keys:
            c=a['candidate']; coords.append(dict(A=a['A'],B=a['B'],sample=sample,A_chr=c['a'][0],A_start=c['a'][1],A_end=c['a'][2],B_chr=c['b'][0],B_start=c['b'][1],B_end=c['b'][2],candidate_passing=int(c['passing'])))
    writecsv(out/'PASS.coordinates.csv',['A','B','sample','A_chr','A_start','A_end','B_chr','B_start','B_end','candidate_passing'],coords)
    (out/'complete.json').write_text(json.dumps(dict(complete=True,recovered_pairs=len(changes),retained_SD_rows=sum(map(len,kept.values())),states=dict(Counter(r['status'] for r in states))),indent=2)+'\n')

def readcsv_tsv(p):
    with open(p) as f:
        r=csv.DictReader(f,delimiter='\t'); return r.fieldnames,list(r)

def matrix(cfg):
    root=Path(cfg['outdir']); dest=root/'matrix'; dest.mkdir(exist_ok=True)
    # Keep changes only: the full 917-sample matrix has over 100 million cells.
    states={}
    for s in cfg['samples']:
        with (root/'pairwise/samples'/f'{s}.completed.csv').open() as f:
            baseline={key(r):r['status'] for r in csv.DictReader(f)}
        updates={}
        with (root/'samples'/s/'completed.csv').open() as f:
            for r in csv.DictReader(f):
                k=key(r)
                if k not in baseline: raise ValueError('Duplicate/unknown completed pair')
                old=baseline.pop(k); new=r['status']
                if new not in LABELS: raise ValueError('Unknown state '+new)
                if old=='.' and new!='.': raise ValueError('Original dot changed')
                if old!=new: updates[k]=(old,new)
        if baseline: raise ValueError('Missing completed cells')
        states[s]=updates
    excluded=set(cfg['reference_samples'])
    if not excluded <= set(cfg['samples']): raise ValueError('Reference columns absent from cohort')
    counts=defaultdict(Counter); pair_counts=[]; n=0
    with (root/'pairwise/all_samples.anchor_status.csv').open(newline='') as f, (dest/'SD.matrix').open('w',newline='') as g, (dest/'SD.with_AF.matrix').open('w',newline='') as af:
        rd=csv.reader(f); header=next(rd); samples=header[2:]
        if set(samples)!=set(states): raise ValueError('Cohort mismatch')
        w=csv.writer(g); aw=csv.writer(af); w.writerow(header); aw.writerow(header+['AF'])
        for row in rd:
            k=tuple(sorted(row[:2])); values=[]
            for s,old in zip(samples,row[2:]):
                change=states[s].pop(k,None)
                if change and change[0]!=old: raise ValueError('Matrix baseline mismatch')
                new=change[1] if change else old
                if old=='.' and new!='.': raise ValueError('Original dot changed')
                if new not in LABELS: raise ValueError('Unknown state '+new)
                values.append(new); counts[s][new]+=1
            cc=Counter(v for s,v in zip(samples,values) if s not in excluded)
            denominator=sum(cc[x] for x in ['PASS','FAIL','MERGED','DUP'])
            freq=format(cc['PASS']/denominator,'.12g') if denominator else '0'
            w.writerow(row[:2]+values); aw.writerow(row[:2]+values+[freq]); n+=1
            pc=Counter(values); pair_counts.append(dict(A=row[0],B=row[1],**{x:pc[x] for x in LABELS}))
    if any(states.values()): raise ValueError('Completed keys absent from base matrix')
    writecsv(dest/'status_counts.csv',['sample']+LABELS,[dict(sample=s,**{x:counts[s][x] for x in LABELS}) for s in samples])
    writecsv(dest/'pair_status_counts.csv',['A','B']+LABELS,pair_counts)
    (dest/'summary.json').write_text(json.dumps(dict(pairs=n,samples=samples,reference_samples=sorted(excluded),AF='PASS/(PASS+FAIL+MERGED+DUP)',zero_denominator_AF=0),indent=2)+'\n')
