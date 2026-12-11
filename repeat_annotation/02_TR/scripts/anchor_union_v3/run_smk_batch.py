"""Sequential samples per batch; catalog parsed once; per-sample outputs unchanged."""
import argparse,csv,json,sys,time,contextlib,subprocess,hashlib
from pathlib import Path
from collections import defaultdict,Counter
B=Path(__file__).resolve().parents[1];sys.path.insert(0,str(B));csv.field_size_limit(100000000)
p=argparse.ArgumentParser()
for k in ['manifest','output','legacy','batch_id','completion']:p.add_argument('--'+k,required=True)
p.add_argument('--node-location-version',default=None)
p.add_argument('--samples',nargs='+',required=True);p.add_argument('--kind',choices=['INS','Other'],required=True);p.add_argument('--cohort',required=True);p.add_argument('--chrom',required=True)
a=p.parse_args();assert a.chrom!='chrY'
manifest=json.load(open(a.manifest));selected=set(a.samples)
jobs=[r for r in manifest if r['kind']==a.kind and r['cohort']==a.cohort and r['chrom']==a.chrom and r['sample'] in selected]
assert len(jobs)==len(selected)
from reuse_cn_results import adopt_completed,seed_previous_calls
reports=[];reused=0;totals=Counter();pending=[]
for job in jobs:
 out=Path(a.output)/a.kind/a.cohort/a.chrom/(job['sample']+'.tsv')
 if adopt_completed(job,out):
  report=out.with_suffix('.validation.json');reports.append(str(report));totals.update(json.load(report.open())['counts']);reused+=1
  print('ADOPTED_COMPLETED',job['sample'],flush=True)
 else:pending.append(job)
all_jobs=jobs;jobs=pending
if not jobs:
 Path(a.completion).parent.mkdir(parents=True,exist_ok=True)
 Path(a.completion).write_text(json.dumps(dict(status='complete',batch=a.batch_id,samples=len(all_jobs),reused_completed_samples=reused,reports=reports,counts=dict(totals)),indent=2)+'\n')
 sys.exit(0)
import recount_ins_catalog_sample as ins
if a.node_location_version and a.node_location_version!=ins.NODE_LOCATION_VERSION:
 raise RuntimeError('Unexpected node locator implementation: '+str(ins.NODE_LOCATION_VERSION))
print('NODE_LOCATION_IMPLEMENTATION',ins.NODE_LOCATION_VERSION,ins.__file__,flush=True)
import backfill_other_sample as other
from ins_region_masks import sample_mask_paths
catalog=Path(jobs[0]['catalog'])
if a.kind=='INS':
 original=ins.table;cache=original(catalog)
 ins.table=lambda path:[r.copy() for r in cache] if Path(path)==catalog else original(path)
else:
 original=other.read_table;cache=list(original(catalog));by_sample=defaultdict(list);pair=Path(jobs[0]['pair'])
 for r in original(pair):
  if r['sample_B'] in selected:by_sample[r['sample_B']].append(r)
 current=None
 def read(path):
  path=Path(path)
  if path==catalog:yield from cache
  elif path==pair:yield from by_sample[current]
  else:yield from original(path)
 other.read_table=read
core=['recount_ins_catalog_sample.py','backfill_other_sample.py','anchor_union_region.py','recount_other_reference.py','recount_existing.py','ins_cn_experiments.py','ins_cn_fast.py','iteration_limit_policy.py','ins_region_masks.py','anchor_union_v3/validate_recount_task.py']
core_time=max((B/k).stat().st_mtime_ns for k in core)
for job in jobs:
 current=job['sample'];out=Path(a.output)/a.kind/a.cohort/a.chrom/(current+'.tsv');out.parent.mkdir(parents=True,exist_ok=True)
 report=out.with_suffix('.validation.json');audit=out.with_suffix('.iterations.json');required=[out,audit]
 if a.kind=='INS':required += [out.with_suffix('.paths.jsonl'),out.with_suffix('.summary.json')]
 inputs=[Path(job[k]) for k in ['catalog','old','fasta']]+list(sample_mask_paths(a.cohort,current))
 inputs += [Path(job['targets'])] if a.kind=='INS' else [Path(job['pair']),Path(job['prepared'])]
 # All source files are immutable, precomputed inputs. Validate on the worker,
 # rather than stat-ing every per-sample file while building a giant DAG.
 for f in inputs:
  if not f.exists():raise FileNotFoundError(f)
 start=time.monotonic()
 seed,reused_old=seed_previous_calls(job,out)
 print('REUSING_OLD_CALLED',current,reused_old,flush=True)
 args=['--reuse-calls',str(seed),'--catalog',job['catalog'],'--fasta',job['fasta'],'--sample',current,'--cohort',a.cohort,'--legacy',a.legacy,'--output',str(out)]
 if a.kind=='INS':args+=['--targets',job['targets'],'--exclude-masked-regions','--fast-overlap','--fast-distance','--cache-distances','--iterative-motif','--deduplicate-windows']
 else:args+=['--fast-overlap','--fast-distance','--cache-distances','--iterative-motif','--pair',job['pair'],'--prepared',job['prepared'],'--bed-root',job['bed_root']]
 sys.argv=[a.kind]+args
 with out.with_suffix('.run.log').open('w') as log,contextlib.redirect_stdout(log),contextlib.redirect_stderr(log):
  (ins.main if a.kind=='INS' else other.main)()
 subprocess.run([sys.executable,str(B/'anchor_union_v3/validate_recount_task.py'),'--old',job['old'],'--new',str(out),'--iterations',str(audit),'--report',str(report)],check=True)
 validated=json.load(report.open());validated['reuse_policy']='reuse_converged_v2';report.write_text(json.dumps(validated,indent=2)+'\n')
 totals.update(validated['counts'])
 reports.append(str(report));print('DONE',a.batch_id,current,round(time.monotonic()-start,2),flush=True)
Path(a.completion).parent.mkdir(parents=True,exist_ok=True)
Path(a.completion).write_text(json.dumps(dict(status='complete',batch=a.batch_id,samples=len(all_jobs),reused_completed_samples=reused,reports=reports,counts=dict(totals)),indent=2)+'\n')
