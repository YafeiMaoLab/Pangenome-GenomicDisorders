#!/usr/bin/env python3
import argparse,csv,json,sys
from collections import defaultdict
from pathlib import Path
csv.field_size_limit(sys.maxsize)
p=argparse.ArgumentParser(); p.add_argument('original',type=Path); p.add_argument('split',type=Path); p.add_argument('report',type=Path); a=p.parse_args()
lengths={}
with (a.original.parent.parent/'GFA'/'filtered.gfa').open() as f:
    for line in f:
        if line.startswith('S\t'):
            row=line.rstrip('\n').split('\t'); lengths[row[1]]=len(row[2])
with a.original.open() as f: originals={r[1]:r[2].split(',') for r in csv.reader(f,delimiter='\t')}
parts=defaultdict(list); errors=[]
with a.split.open() as f:
    for row in csv.reader(f,delimiter='\t'):
        if len(row)<10 or not row[2]: errors.append('Malformed or empty fragment'); continue
        name=row[9] if row[8]=='dup' else row[1]
        parts[name].append(row[2].split(','))
missing=[]
for name,steps in originals.items():
    joined=[step for part in parts.get(name,[]) for step in part]
    if not joined: errors.append(f'{name}: no output fragments'); continue
    it=iter(steps)
    if not all(any(x == item for x in it) for item in joined): errors.append(f'{name}: split steps do not preserve source order'); continue
    before=sum(lengths[x[:-1]] for x in steps); after=sum(lengths[x[:-1]] for x in joined)
    missing.append({'path':name,'original_bp':before,'retained_bp':after,'omitted_bp':before-after})
for name in set(parts)-set(originals): errors.append(f'Unexpected source {name}')
a.report.write_text(json.dumps({'original_paths':len(originals),'fragment_records':sum(map(len,parts.values())),'errors':errors,'path_lengths':missing},indent=2)+'\n')
print(f'checked={len(originals)} errors={len(errors)}',flush=True)
if errors: raise SystemExit(1)
