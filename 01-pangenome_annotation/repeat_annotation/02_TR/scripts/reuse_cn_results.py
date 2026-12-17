"""Adopt completed recalculations and preserve valid old calls before retrying."""
import csv,json,gzip,shutil,subprocess,sys,tempfile
from pathlib import Path
from ins_region_masks import sample_overlap
B=Path(__file__).resolve().parent

def valid_called(r,sample):
    if r.get('status')!='called':return False
    try:
        cn=float(r['CN']);a=int(r.get('legacy_called_start',r.get('sample_start','')))-1;b=int(r.get('legacy_called_end',r.get('sample_end','')))
    except (ValueError,TypeError):return False
    return cn>0 and a>=0 and b>a and not sample_overlap(sample,r['sample_contig'],a,b)

def adopt_completed(job,out):
    report=out.with_suffix('.validation.json');audit=out.with_suffix('.iterations.json')
    if not out.exists() or not report.exists() or not audit.exists():return False
    previous=json.loads(report.read_text())
    if previous.get('status')!='validated':return False
    if previous.get('motif_settings') != job.get('motif_settings'):return False
    if max(out.stat().st_mtime_ns,audit.stat().st_mtime_ns)>report.stat().st_mtime_ns:return False
    if previous.get('reuse_policy')=='reuse_converged_v2':return True
    with tempfile.TemporaryDirectory(dir=out.parent,prefix='adopt.') as td:
        staged=Path(td)/out.name
        subprocess.run([sys.executable,str(B/'anchor_union_v3/repair_iteration_status.py'),'--input',str(out),'--old',job['old'],'--output',str(staged),'--kind',job['kind'],'--sample',job['sample'],'--preserve-old-called'],check=True,stdout=subprocess.DEVNULL)
        for src in [out,audit]:
            backup=src.with_name(src.name+'.before_reuse.gz')
            if not backup.exists():
                with src.open('rb') as ih,gzip.open(backup,'wb',compresslevel=1) as oh:shutil.copyfileobj(ih,oh)
        for suffix in ['.tsv','.iterations.json','.summary.json','.paths.jsonl']:
            p=staged.with_suffix(suffix)
            if p.exists():shutil.copyfile(p,out.with_suffix(suffix))
        r=json.load(staged.with_suffix('.validation.json').open());r['new']=str(out);r['reuse_policy']='reuse_converged_v2'
        report.write_text(json.dumps(r,indent=2)+'\n')
    return True

def seed_previous_calls(job,out):
    seed=out.with_suffix('.reuse.tsv');rows=[]
    with open(job['old']) as h:
        r=csv.DictReader(h,delimiter='\t');fields=r.fieldnames
        for z in r:
            if valid_called(z,job['sample']):rows.append(z)
    with seed.open('w') as h:
        w=csv.DictWriter(h,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)
    return seed,len(rows)
