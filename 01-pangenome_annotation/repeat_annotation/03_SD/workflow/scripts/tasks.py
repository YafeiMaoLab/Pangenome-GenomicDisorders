#!/usr/bin/env python3
"""Independent screening/direct-repeat annotation. Never changes production SD or matrix."""
import argparse,csv,gzip,json,os,subprocess,sys,time
from pathlib import Path
from collections import defaultdict,Counter
DISABLED_NEAR={'A_sim','B_sim','quelenratio','reflenratio'}

def readjson(p):
 with (gzip.open(p,'rt') if str(p).endswith('.gz') else open(p)) as f:return json.load(f)
def writejson(p,x):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);tmp=p.with_name(p.name+'.tmp')
 with (gzip.open(tmp,'wt') if str(p).endswith('.gz') else tmp.open('w')) as f:json.dump(x,f)
 tmp.replace(p)
def emit(*args):print(time.strftime('%Y-%m-%dT%H:%M:%S%z'),*args,flush=True)
def table(p,fields,rows):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
 with (gzip.open(p,'wt') if str(p).endswith('.gz') else p.open('w')) as f:
  w=csv.DictWriter(f,fields,delimiter='\t',lineterminator='\n',extrasaction='ignore');w.writeheader();w.writerows(rows)
def pair(r):return tuple(sorted((r['A'],r['B'])))
def roots(cfg,cohort,sample):
 r=Path(cfg['datasets'][cohort]['run']);return [('REF',r/'02_refSD/sam_cor/2_ALIGN'/sample),('ITER',r/'03_nonref/02_ITER/3_PAIR_PATH'/sample),('DUP',r/'03_nonref/03_DUP/3_PAIR_PATH'/sample)]
def source_paths(cfg,c,s):
 m=Path(cfg['datasets'][c]['matrix']);out=[m/'samples'/(s+'.completed.csv')]
 for b,r in roots(cfg,c,s):
  for p in [r/'AL_sim_delnosam.txt',r/'t2tsdminimap/all.end.statistics']:
   if p.exists():out.append(p)
 return out

def merge(spans):
 groups=defaultdict(list);out=[]
 for c,s,e in spans:
  if e>s:groups[c].append((s,e))
 for c,rr in sorted(groups.items()):
  z=[]
  for s,e in sorted(rr):
   if z and s<=z[-1][1]:z[-1][1]=max(e,z[-1][1])
   else:z.append([s,e])
  out.extend((c,s,e) for s,e in z)
 return out

def coverage(mask,c,s,e):return sum(max(0,min(e,b)-max(s,a)) for a,b in mask.get(c,[]) if a<e and b>s)
def metrics(r,cfg,ends=None):
 spec=[('A_sim',cfg['projection_threshold'],'>'),('B_sim',cfg['projection_threshold'],'>'),('quelenratio',cfg['sd_coverage_threshold'],'>'),('reflenratio',cfg['sd_coverage_threshold'],'>'),('identity',cfg['identity_min'],'>='),('align_len',cfg['align_len_min'],'>='),('matchindel',cfg['matchindel_min'],'>=')]
 out={}
 for name,threshold,op in spec:
  value=float(r[name]);margin=value-threshold;out[name]=dict(value=value,threshold=threshold,operator=op,margin=margin,passes=margin>0 if op=='>' else margin>=0,near=(None if name in DISABLED_NEAR else abs(margin)<=cfg['near'][name]+1e-12))
 if ends:
  for side,d in ends.items():
   for name,threshold,op in [('satellite_fraction',cfg['satellite_max'],'<='),('nonrepeat_bp',cfg['nonrepeat_min_bp'],'>=')]:
    value=d[name];margin=(threshold-value) if op=='<=' else (value-threshold);out[side+'_'+name]=dict(value=value,threshold=threshold,operator=op,margin=margin,passes=margin>=0,near=(None if name in DISABLED_NEAR else abs(margin)<=cfg['near'][name]+1e-12))
 return out

def screen(cfg,cohort,sample,out):
 from sd_status_classifier import coordinate,region,classify
 out.mkdir(parents=True,exist_ok=True);matrix=Path(cfg['datasets'][cohort]['matrix'])/'samples'/(sample+'.completed.csv')
 current={pair(r):r for r in csv.DictReader(matrix.open())};selected={k:r for k,r in current.items() if r['status'] in cfg['statuses']}
 results=[];mapped=set();input_counts={};missing=[];mapping_low=0
 for branch,root in roots(cfg,cohort,sample):
  mp=root/'AL_sim_delnosam.txt';raw=root/'t2tsdminimap/all.end.statistics'
  if not mp.exists() or not raw.exists():missing.append(dict(branch=branch,mapping_exists=mp.exists(),raw_exists=raw.exists()));continue
  mappings=defaultdict(dict)
  for n,line in enumerate(mp.open(),1):
   v=line.split()
   if len(v)!=10 or v[0]=='B':continue
   k=tuple(sorted(v[:2]))
   if k not in selected:continue
   pa,pb=float(v[3]),float(v[7])
   if not (pa>cfg['projection_threshold'] and pb>cfg['projection_threshold']):mapping_low+=1;continue
   sa=(v[2],coordinate(v[4]),coordinate(v[5]));sb=(v[6],coordinate(v[8]),coordinate(v[9]));mapped.add(k)
   if sa[2]<=sa[1] or sb[2]<=sb[1]:raise ValueError('Invalid mapping source')
   m=dict(A=v[1],B=v[0],A_sim=pa,B_sim=pb,source_A=sa,source_B=sb,mapping_file=str(mp),mapping_line=n)
   nk=(sb,sa);prior=mappings[nk].get(k)
   if prior is None or min(pa,pb)>min(prior['A_sim'],prior['B_sim']):mappings[nk][k]=m
  nread=nmatched=0
  for n,r in enumerate(csv.DictReader(raw.open(),delimiter='\t'),2):
   nread+=1;nk=(region(r['refsou']),region(r['quesou']))
   for k,m in mappings.get(nk,{}).items():
    z=dict(r,A=m['A'],B=m['B'],A_sim=str(m['A_sim']),B_sim=str(m['B_sim']),pair_frequency='1',_branch=branch,_raw_file=str(raw),_raw_line=n,_mapping_file=m['mapping_file'],_mapping_line=m['mapping_line'],_old_status=selected[k]['status'],_record_origin=selected[k].get('record_origin',''),_source_class='reference' if all(a.startswith(('CHM13#0#','CHM13v2#0#')) for a in k) else 'nonreference')
    for coord in ['ref_start','ref_end','que_start','que_end']:z[coord]=str(coordinate(z[coord]))
    z['_metrics']=metrics(z,cfg);results.append(z);nmatched+=1
  input_counts[branch]=dict(raw_rows=nread,matched_rows=nmatched);emit('SCREEN_BRANCH',cohort,sample,branch,nmatched)
 groups=defaultdict(list)
 for r in results:groups[pair(r)].append(r)
 pairs=[]
 for k in sorted(mapped):
  rr=groups.get(k,[]);seq=[r for r in rr if all(r['_metrics'][name]['passes'] for name in ['identity','align_len','matchindel'])]
  before=classify(seq,threshold=cfg['sd_coverage_threshold'])['status'] if seq else 'NO_BASIC_SD'
  pairs.append(dict(A=k[0],B=k[1],old_status=selected[k]['status'],source_class='reference' if all(a.startswith(('CHM13#0#','CHM13v2#0#')) for a in k) else 'nonreference',raw_rows=len(rr),basic_SD_rows=len(seq),pre_repeat_status=before,already_qualified=selected[k]['status']=='DUP',near_thresholds_any_hit=','.join(sorted({name for row in rr for name,v in row['_metrics'].items() if v['near']}))))
 writejson(out/'candidates.json.gz',dict(cohort=cohort,sample=sample,rows=results,pairs=pairs,config=cfg))
 table(out/'candidate_pairs.tsv',['A','B','old_status','source_class','raw_rows','basic_SD_rows','pre_repeat_status','already_qualified','near_thresholds_any_hit'],pairs)
 flat=[]
 for r in results:
  z={k:v for k,v in r.items() if k!='_metrics'};z['near_thresholds']=','.join(k for k,v in r['_metrics'].items() if v['near']);z['failed_thresholds']=','.join(k for k,v in r['_metrics'].items() if not v['passes']);flat.append(z)
 fields=list(flat[0]) if flat else ['A','B','A_sim','B_sim','near_thresholds','failed_thresholds'];table(out/'candidate_rows.tsv.gz',fields,flat)
 summary=dict(cohort=cohort,sample=sample,selected_statuses=cfg['statuses'],matrix_pair_count=len(current),matrix_selected_pairs=len(selected),both_projection_gt_threshold=len(mapped),pairs_with_raw_SD=len(groups),pairs_without_raw_SD=len(mapped)-len(groups),matched_raw_rows=len(results),pre_repeat_states=dict(Counter(p['pre_repeat_status'] for p in pairs)),source_classes=dict(Counter(p['source_class'] for p in pairs)),old_status_counts=dict(Counter(p['old_status'] for p in pairs)),raw_near_threshold_counts=dict(Counter(k for r in results for k,v in r['_metrics'].items() if v['near'])),missing_branch_inputs=missing,branch_counts=input_counts,policy='Original mapping A_sim/B_sim strictly greater threshold. Raw SD rows include subthreshold sequence hits. No old transferred repeats. No production mutation.')
 writejson(out/'screen.summary.json',summary);emit('SCREEN_COMPLETE',json.dumps(summary))

def prepare(cfg,screen_dir,out):
 import pysam
 d=readjson(screen_dir/'candidates.json.gz');cohort,sample=d['cohort'],d['sample'];out.mkdir(parents=True,exist_ok=True);fa=Path(cfg['datasets'][cohort]['fasta_dir'])/(sample+'.fa');raw=d['rows']
 spans=[]
 if not raw:
  writejson(out/'manifest.json',dict(regions={},batches=[],expanded_bp=0,expanded_regions=0,fasta=str(fa)))
  emit('PREPARED_EMPTY',cohort,sample)
  return
 with pysam.FastaFile(str(fa)) as seq:
  lengths=dict(zip(seq.references,seq.lengths))
  for r in raw:
   for side in ['ref','que']:
    c=r[side+'_chr'];s,e=int(r[side+'_start']),int(r[side+'_end'])
    if c not in lengths or not 0<=s<e<=lengths[c]:raise ValueError('Invalid FASTA interval '+repr((c,s,e)))
    spans.append((c,max(0,s-cfg['flank_bp']),min(lengths[c],e+cfg['flank_bp'])))
  regions=merge(spans);groups=[];group=[];size=0
  for i,(c,s,e) in enumerate(regions):
   if group and size+(e-s)>cfg['batch_target_bp']:groups.append(group);group=[];size=0
   group.append((f'R{i:06d}',c,s,e));size+=e-s
  if group:groups.append(group)
  manifest={};batches=[]
  for i,group in enumerate(groups):
   bid=f'{i:05d}';batch=out/bid;batch.mkdir(exist_ok=True);fasta=batch/'regions.fa'
   with fasta.open('w') as f:
    for rid,c,s,e in group:
     manifest[rid]=[c,s,e];dna=seq.fetch(c,s,e).upper();assert len(dna)==e-s;f.write('>'+rid+'\n');f.write('\n'.join(dna[j:j+80] for j in range(0,len(dna),80))+'\n')
   batches.append(bid)
 writejson(out/'manifest.json',dict(regions=manifest,batches=batches,expanded_bp=sum(e-s for c,s,e in regions),expanded_regions=len(regions),fasta=str(fa)))
 emit('PREPARED',cohort,sample,len(regions),'regions',len(batches),'batches')

def annotate(cfg,fasta,out):
 out.mkdir(parents=True,exist_ok=True);tool=Path(cfg['tool_bin']);env=dict(os.environ);env['PATH']=str(tool)+':'+env.get('PATH','')
 with (out/'trf.dat').open('w') as f,(out/'trf.log').open('w') as err:
  result=subprocess.run([str(tool/'trf'),str(fasta),'2','7','7','80','10','50','500','-h','-l','20','-ngs'],cwd=out,stdout=f,stderr=err,env=env,check=True)
 with (out/'repeatmasker.log').open('w') as f:
  subprocess.run([str(tool/'RepeatMasker'),'-s','-xsmall','-e','ncbi','-species','human','-pa','1','-dir',str(out),str(fasta)],cwd=out,stdout=f,stderr=subprocess.STDOUT,env=env,check=True)
 if not (out/'regions.fa.out').exists():raise RuntimeError('RepeatMasker output missing')
 writejson(out/'complete.json',dict(complete=True,trf_exit=result.returncode,fasta=str(fasta)))

def finish(cfg,screen_dir,prepared,annotated,out):
 from sd_status_classifier import classify,normalize
 d=readjson(screen_dir/'candidates.json.gz');manifest=readjson(prepared/'manifest.json');regions=manifest['regions'];repeat=[];sat=[];rawrm=[];rawtrf=[]
 for bid in manifest['batches']:
  folder=annotated/bid
  if not readjson(folder/'complete.json')['complete']:raise RuntimeError('Incomplete batch')
  for line in (folder/'regions.fa.out').open():
   r=line.split()
   if len(r)<14 or not r[0].isdigit():continue
   rid=r[4];c,off,end=regions[rid];s,e=off+int(r[5])-1,off+int(r[6]);assert off<=s<e<=end;repeat.append((c,s,e));rawrm.append(dict(chrom=c,start=s,end=e,name=r[9],repeat_class=r[10],region_id=rid))
   if r[10]=='Satellite' or r[10].startswith('Satellite/'):sat.append((c,s,e))
  rid=None
  for line in (folder/'trf.dat').open():
   r=line.split()
   if not r:continue
   if r[0].startswith('@'):rid=r[0][1:];continue
   if not r[0].isdigit():continue
   c,off,end=regions[rid];s,e=off+int(r[0])-1,off+int(r[1]);assert off<=s<e<=end;repeat.append((c,s,e));rawtrf.append(dict(chrom=c,start=s,end=e,period=r[2],copy_number=r[3],region_id=rid))
 rm=defaultdict(list);sm=defaultdict(list)
 for c,s,e in merge(repeat):rm[c].append((s,e))
 for c,s,e in merge(sat):sm[c].append((s,e))
 out.mkdir(parents=True,exist_ok=True);table(out/'direct.repeatmasker.tsv.gz',['chrom','start','end','name','repeat_class','region_id'],rawrm);table(out/'direct.trf.tsv.gz',['chrom','start','end','period','copy_number','region_id'],rawtrf)
 audits=[];kept=defaultdict(list);failure=Counter();near=Counter()
 for r in d['rows']:
  ends={}
  for side in ['ref','que']:
   c=r[side+'_chr'];s,e=int(r[side+'_start']),int(r[side+'_end']);n=e-s;rp=coverage(rm,c,s,e);st=coverage(sm,c,s,e);ends[side]=dict(chrom=c,start=s,end=e,length=n,satellite_fraction=st/n,satellite_bp=st,repeat_bp=rp,nonrepeat_bp=n-rp)
  mm=metrics(r,cfg,ends);bad=[k for k,v in mm.items() if not v['passes'] and k not in ['A_sim','B_sim','quelenratio','reflenratio']]
  if r['ref_chr']==r['que_chr'] and max(int(r['ref_start']),int(r['que_start']))<=min(int(r['ref_end']),int(r['que_end'])):bad.append('same_contig_overlap_or_touch')
  if not bad:kept[pair(r)].append(r)
  failure.update(bad);near.update(k for k,v in mm.items() if v['near']);audits.append(dict(raw_row=r,metrics=mm,ends=ends,filter_pass=not bad,filter_failures=bad))
 by_pair=defaultdict(list)
 for row in audits:by_pair[pair(row['raw_row'])].append(row)
 pp=[];strict=[];all_kept=[];pair_audits=[]
 for p in d['pairs']:
  if 'near_thresholds_any_hit' in p:p['near_thresholds_any_hit']=','.join(x for x in p['near_thresholds_any_hit'].split(',') if x not in DISABLED_NEAR)
  k=pair(p);rr=kept.get(k,[]);new=classify(rr,threshold=cfg['sd_coverage_threshold']) if rr else None;state=new['status'] if new else 'NO_RETAINED_SD';passing=state in ['PASS','DUP'];pp.append(dict(**p,new_status=state,retained_rows=len(rr),passes_after_repeat=passing,recovery_proposed=passing and p['old_status'] not in ['PASS','DUP'],preexisting_DUP=p['old_status']=='DUP',near_thresholds_after_any_hit=','.join(sorted({name for row in by_pair[k] for name,m in row['metrics'].items() if m['near']}))));all_kept.extend(rr)
  candidate_near=[]
  if new and 'quelenratio' not in DISABLED_NEAR:
   for ci,candidate in enumerate(new['audit']['candidates']):
    if candidate['coverage']:
     for side,value in zip(['A','B'],candidate['coverage']):
      if abs(value-cfg['sd_coverage_threshold'])<=cfg['near']['quelenratio']+1e-12:candidate_near.append(f'candidate{ci}_{side}_union_coverage')
  pp[-1]['near_candidate_union_coverage']=','.join(candidate_near)
  pair_audits.append(dict(A=k[0],B=k[1],old_status=p['old_status'],new_status=state,classification=(new['audit'] if new else None),near_candidate_union_coverage=candidate_near))
  if not passing:continue
  norm=[normalize(r) for r in rr]
  for cand in new['audit']['candidates']:
   if not cand['passing'] or [cand['a'][0],cand['b'][0]]!=list(new['audit']['principal_contigs']):continue
   for r in norm:
    if r['sa']!=cand['source_A'] or r['sb']!=cand['source_B'] or r['orient']!=cand['orient'] or r['a'][0]!=cand['a'][0] or r['b'][0]!=cand['b'][0]:continue
    if cand['basis']=='single' and not all(x>cfg['sd_coverage_threshold'] for x in r['passing_scores']):continue
    for side,sk in [('a','sa'),('b','sb')]:
     c,s,e=r[side];source=r[sk]
     if source:s=max(s,source[1]);e=min(e,source[2])
     if e>s:strict.append((c,s,e))
 table(out/'pair_results.tsv',list(pp[0]) if pp else ['A','B','old_status','new_status','recovery_proposed'],pp)
 writejson(out/'row_audit.json.gz',audits)
 writejson(out/'pair_audit.json.gz',pair_audits)
 fields=[k for k in d['rows'][0] if not k.startswith('_')] if d['rows'] else ['A','B'];table(out/'retained_SD_rows.tsv.gz',fields,all_kept)
 strict=merge(strict)
 with (out/'qualified.sample_union.bed').open('w') as f:csv.writer(f,delimiter='\t',lineterminator='\n').writerows(strict)
 summary=dict(complete=True,cohort=d['cohort'],sample=d['sample'],candidate_pairs=len(pp),old_status_counts=dict(Counter(p['old_status'] for p in pp)),new_status_counts=dict(Counter(p['new_status'] for p in pp)),passing_pairs=sum(p['passes_after_repeat'] for p in pp),recovery_proposed_pairs=sum(p['recovery_proposed'] for p in pp),preexisting_DUP_pairs=sum(p['preexisting_DUP'] for p in pp),retained_SD_rows=len(all_kept),qualified_sample_union_bp=sum(e-s for c,s,e in strict),failure_counts=dict(failure),near_threshold_counts=dict(near),expanded_regions=manifest['expanded_regions'],expanded_bp=manifest['expanded_bp'])
 writejson(out/'summary.json',summary);emit('FINISHED',json.dumps(summary))

def aggregate(cfg,paths,out,phase):
 rows=[readjson(p) for p in paths];out.mkdir(parents=True,exist_ok=True);writejson(out/(phase+'.json'),rows)
 fields=sorted({k for r in rows for k,v in r.items() if not isinstance(v,(list,dict))});table(out/(phase+'.tsv'),fields,rows);emit('AGGREGATED',phase,len(rows))

def main():
 p=argparse.ArgumentParser();p.add_argument('command',choices=['screen','prepare','annotate','finish','aggregate']);p.add_argument('--config',required=True);p.add_argument('--cohort');p.add_argument('--sample');p.add_argument('--out',required=True);p.add_argument('--screen');p.add_argument('--prepared');p.add_argument('--annotated');p.add_argument('--fasta');p.add_argument('--phase',default='screen');p.add_argument('--inputs',nargs='*');a=p.parse_args();cfg=readjson(a.config);sys.path.insert(0,cfg['classifier_dir']);out=Path(a.out).resolve()
 if a.command=='screen':screen(cfg,a.cohort,a.sample,out)
 elif a.command=='prepare':prepare(cfg,Path(a.screen),out)
 elif a.command=='annotate':annotate(cfg,Path(a.fasta),out)
 elif a.command=='finish':finish(cfg,Path(a.screen),Path(a.prepared),Path(a.annotated),out)
 else:aggregate(cfg,a.inputs,out,a.phase)
if __name__=='__main__':main()
