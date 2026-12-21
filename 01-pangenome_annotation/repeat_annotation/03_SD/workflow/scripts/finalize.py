import csv
import gzip
import json
from pathlib import Path
from collections import defaultdict, Counter
import region_core as core
import sd_overlap


LABELS = {'PASS': 'present', 'FAIL': 'absent', 'MERGED': 'ambiguous',
          'DUP': 'ambiguous', '.': '.', 'REGION_EXCLUDED': '.'}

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
    with (out/'ALL.SD.refined.init').open('w') as f:
        w = csv.DictWriter(f, schema, delimiter='\t', lineterminator='\n')
        w.writerows(r for rows in original.values() for r in rows)
    mask = core.ReferenceMask(cfg)
    kept = {}
    audits = []

    def assess(pair):
        ends = [mask.check(anchor) for anchor in pair]
        reasons = [side + "_OVERLAP_MASK" for side, end in zip(("A", "B"), ends)
                   if end["overlap_mask"]]
        return ends, reasons

    for k, rows in original.items():
        (a, b), reasons = assess(k)
        if not reasons:
            kept[k] = sd_overlap.deduplicate(rows)
        for members in core.groups(rows):
            c = core.candidate([n for r,n in members], .75)
            audits.append(dict(A=k[0], B=k[1], candidate=c, end1=a, end2=b,
                               keep=not reasons, reasons=reasons))
    for r in states:
        k = key(r)
        old = r["status"]
        if old in ("PASS", "DUP") and k not in original:
            raise ValueError("Qualified pair has no SD evidence: " + str(k))
        _, reasons = assess((r["A"], r["B"])) if old != "." else ([], [])
        assessment = "UNCHANGED_DOT" if old == "." else "MASK_DISABLED"
        if reasons:
            assessment = "REFERENCE_MASK_OVERLAP"
        elif old != "." and cfg.get("mask"):
            assessment = "NO_REFERENCE_MASK_OVERLAP"
        r.update(status="REGION_EXCLUDED" if reasons else old, region_original_status=old,
                 region_assessment=assessment, region_reason=",".join(reasons),
                 region_SD_rows=str(len(kept.get(k, []))), refine_recovered_pair=str(k in changes))
    extra=['region_original_status','region_assessment','region_reason','region_SD_rows','refine_recovered_pair']
    writecsv(out/'completed.csv', fields+extra, states)
    edges = sd_overlap.links(kept, states_by_key, cfg["parameters"]["overlap_flag_min_fraction"])
    (out/'overlap.json').write_text(json.dumps(dict(edges=edges)))
    with gzip.open(out/'retained.tsv.gz','wt') as f:
        from sd_positions import missing_rows
        writer = csv.DictWriter(f, schema + ['status'], delimiter='\t', lineterminator='\n', restval='.')
        writer.writeheader()
        for k, rows in kept.items():
            status = LABELS[states_by_key[k]['status']] if k in states_by_key else '.'
            for row in rows:
                writer.writerow(dict(row, status=status))
        for row in missing_rows(run, sample, states_by_key.keys() - kept.keys()):
            writer.writerow(dict(row, status=LABELS[states_by_key[key(row)]['status']]))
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
    root=Path(cfg['outdir']); dest=root/'final_results/matrix'; dest.mkdir(parents=True,exist_ok=True)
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
    ids, counts = sd_overlap.cohort(root, cfg['samples'])
    excluded=set(cfg['reference_samples'])
    if not excluded <= set(cfg['samples']): raise ValueError('Reference columns absent from cohort')
    with (root/'pairwise/all_samples.anchor_status.csv').open(newline='') as f, (dest/'SD.with_AF.matrix').open('w',newline='') as af:
        rd=csv.reader(f); header=next(rd); samples=header[2:]
        if set(samples)!=set(states): raise ValueError('Cohort mismatch')
        aw=csv.writer(af); aw.writerow(header+['AF','overlap_flag','overlap_group'])
        for row in rd:
            k=tuple(sorted(row[:2])); values=[]
            for s,old in zip(samples,row[2:]):
                change=states[s].pop(k,None)
                if change and change[0]!=old: raise ValueError('Matrix baseline mismatch')
                new=change[1] if change else old
                if old=='.' and new!='.': raise ValueError('Original dot changed')
                if new not in LABELS: raise ValueError('Unknown state '+new)
                values.append(new)
            cc=Counter(v for s,v in zip(samples,values) if s not in excluded)
            denominator=sum(cc[x] for x in ['PASS','FAIL','MERGED','DUP'])
            freq=format(cc['PASS']/denominator,'.12g') if denominator else '0'
            aw.writerow(row[:2]+[LABELS[v] for v in values]+
                        [freq, sd_overlap.flag(counts[k], len(samples)), ids.get(k,'.')])
    if any(states.values()): raise ValueError('Completed keys absent from base matrix')
