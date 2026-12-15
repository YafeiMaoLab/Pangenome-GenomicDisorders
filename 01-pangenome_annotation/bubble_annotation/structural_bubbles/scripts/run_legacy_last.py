"""Run original block + summary scripts in an isolated workspace (no chain change)."""
import argparse
import csv
import json
from pathlib import Path
import shutil
import subprocess

p=argparse.ArgumentParser()
for name in ('source','work','script','summary-script','python','cen','chr'):
    p.add_argument('--'+name,required=True)
p.add_argument('--f',type=int,required=True)
p.add_argument('--s',type=int,required=True)
p.add_argument('--threads',type=int,required=True)
a=p.parse_args()
source,work=Path(a.source).resolve(),Path(a.work).resolve()
work.mkdir(parents=True,exist_ok=True)
for name in ('STA.END','lar.STA'):
    shutil.copy2(source/name,work/name)
for name in ('GFA','filt_out_PATH','log'):
    target=work/name
    if not target.is_symlink():
        target.symlink_to(source/name,target_is_directory=True)
masks=[line.split() for line in Path(a.cen).read_text().splitlines() if line.strip() and line.split()[0]==a.chr]
if len(masks)!=1:
    raise ValueError('Expected one normalized centromere interval for '+a.chr)
cs,ce=map(int,masks[0][1:3]);regions={}
for name in ('STA.END','lar.STA'):
    seen=set()
    for line in (work/name).read_text().splitlines():
        z=line.split()
        if len(z)<3:
            continue
        start,end=map(int,z[1:3])
        if (start,end) in seen:
            continue
        seen.add((start,end))
        if not (start>=cs and end<=ce):
            regions[z[0]]=(start,end)
(work/'summ').mkdir(exist_ok=True)
if regions:
    subprocess.run([a.python,a.script,'--f',str(a.f),'--s',str(a.s),'--t',str(a.threads),'--chr',a.chr,'--cen',a.cen],cwd=work,check=True)
    subprocess.run([a.python,a.summary_script,'--f',str(a.f),'--s',str(a.s),'--chr',a.chr,'--cen',a.cen],cwd=work,check=True)
else:
    (work/'summ.txt').write_text('')
with (work/'summ.txt').open() as handle:
    rows=list(csv.reader(handle,delimiter='\t'))
if any(len(row)!=8 or row[0] not in regions for row in rows):
    raise ValueError('Invalid legacy summary or missing expanded coordinates')
seen={row[0] for row in rows};issues=[(rid,'missing_summary') for rid in regions if rid not in seen]
(work/'regions.tsv').write_text('region\tstart\tend\n'+''.join(f'{rid}\t{s}\t{e}\n' for rid,(s,e) in sorted(regions.items(),key=lambda z:z[1])))
(work/'issues.tsv').write_text('region\tissue\n'+''.join(f'{rid}\t{reason}\n' for rid,reason in issues))
report=dict(state='completed' if regions else 'no_input_regions',algorithm='legacy',selected_regions=len(regions),summary_rows=len(rows),issues=len(issues))
(work/'manifest.json').write_text(json.dumps(report,indent=2)+'\n')
if issues:
    raise RuntimeError('Legacy block summaries are missing; see issues.tsv')
(work/'done.OK').write_text(report['state']+'\n')
