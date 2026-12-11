#!/usr/bin/env python3
import argparse,csv,sys
from collections import defaultdict
from pathlib import Path
csv.field_size_limit(sys.maxsize)
p=argparse.ArgumentParser();p.add_argument('mode',choices=['select','expand']);p.add_argument('--original',type=Path,required=True);p.add_argument('--mapping',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--split',type=Path);a=p.parse_args()
groups=defaultdict(list)
with a.mapping.open() as f:
 for row in csv.DictReader(f,delimiter='\t'): groups[row['representative']].append(row['original_path'])
with a.original.open() as f: originals={r[1]:r for r in csv.reader(f,delimiter='\t')}
if set(x for members in groups.values() for x in members)!=set(originals): raise ValueError('Full-path mapping is incomplete')
with a.output.open('w') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n')
 if a.mode=='select':
  for rep in groups: w.writerow(originals[rep])
 else:
  if a.split is None: raise ValueError('--split required')
  with a.split.open() as src:
   for row in csv.reader(src,delimiter='\t'):
    rep=row[9] if row[8]=='dup' else row[1]
    for member in groups[rep]:
     new=row.copy()
     if row[8]=='dup':
      suffix=row[1][len(rep):]
      if not suffix.startswith('@'): raise ValueError('Bad fragment ID')
      new[1]=member+suffix;new[9]=member
     else: new[1]=member
     original=originals[member];new[5:8]=original[5:8]
     w.writerow(new)
