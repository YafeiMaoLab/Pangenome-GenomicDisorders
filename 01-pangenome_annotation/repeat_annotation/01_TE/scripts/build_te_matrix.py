#!/usr/bin/env python3
import os
os.environ.setdefault('POLARS_MAX_THREADS','2')
import argparse
from collections import deque
from concurrent.futures import ThreadPoolExecutor
import gzip,hashlib,json,shutil,subprocess,time
from pathlib import Path
import numpy as np
import polars as pl

ENCODING={'1':'1','0':'-1','-1':'-1','-2':'.','NA':'.','NaN':'.','.':'.','absent_row':'.'}

def log(*a):print(time.strftime('%Y-%m-%d %H:%M:%S'),*a,flush=True)
def atomic_json(p,d):
    q=Path(str(p)+'.partial');q.write_text(json.dumps(d,indent=2)+'\n');os.replace(q,p)
def stat(p):
    s=p.stat();return {'path':str(p),'size':s.st_size,'mtime_ns':s.st_mtime_ns}
def signature(d):return hashlib.sha256(json.dumps(d,sort_keys=True).encode()).hexdigest()
def concat_members(output,header,bodies):
    tmp=Path(str(output)+'.partial')
    with tmp.open('wb') as dst:
        dst.write(header)
        for body in bodies:
            with body.open('rb') as src:shutil.copyfileobj(src,dst,8*1024*1024)
    os.replace(tmp,output)

def master_ids(kind,spec):
    if kind=='reference':
        path=Path(spec['reference_bed'])
        t=pl.read_csv(path,separator='\t',has_header=False,columns=[0,9],infer_schema_length=1000)
        t=t.rename(dict(zip(t.columns,['contig','source_ID'])))
        t=t.with_columns(pl.col('source_ID').cast(pl.Int64)).unique(maintain_order=True).sort('source_ID')
        if t['source_ID'].n_unique()!=t.height:raise ValueError('Reference ID spans multiple contigs')
        raw=t['source_ID'].to_numpy()
        public=['REF::'+c.rsplit('#',1)[-1]+'::'+str(i) for c,i in t.iter_rows()]
        meta=t.with_columns(pl.Series('ID',public),pl.lit('REF').alias('annotation_type'))
    else:
        path=Path(spec['output_dir'])/'catalogue/nonref.representatives.bed'
        t=pl.read_csv(path,separator='\t',has_header=False,columns=[0,11],infer_schema_length=1000)
        t=t.rename(dict(zip(t.columns,['contig','source_ID']))).unique(maintain_order=True)
        if t['source_ID'].n_unique()!=t.height:raise ValueError('Nonref ID spans multiple contigs')
        raw=t['source_ID'].to_numpy()
        public=['SAMPLE::'+i for i in raw]
        meta=t.with_columns(pl.Series('ID',public),pl.lit('SAMPLE').alias('annotation_type'))
    if len(set(public))!=len(public):raise ValueError('Duplicate exported IDs')
    return raw,public,meta.select('ID','annotation_type','contig','source_ID'),path

def write_body(body,matrix,ids,samples,chunk):
    tmp=Path(str(body)+'.partial')
    with tmp.open('wb') as dst:
        proc=subprocess.Popen(['pigz','-p','2','-1','-c'],stdin=subprocess.PIPE,stdout=dst)
        try:
            for start in range(0,len(ids),chunk):
                end=min(start+chunk,len(ids))
                frame=pl.DataFrame(matrix[start:end],schema=samples,orient='row')
                frame=frame.select(pl.all().cast(pl.String).replace('0','.'))
                frame.insert_column(0,pl.Series('ID',ids[start:end]))
                frame.write_csv(proc.stdin,separator='\t',include_header=False)
                if start==0 or end==len(ids) or start//chunk%50==0:
                    log(body.parent.name,body.stem,'export',end,'/',len(ids))
            proc.stdin.close()
            if proc.wait()!=0:raise RuntimeError('pigz compression failed')
        except BaseException:
            proc.kill();proc.wait();raise
    os.replace(tmp,body)

def build_kind(cohort,kind,spec,samples,out,workers,chunk):
    cache=out/'_cache'/kind;cache.mkdir(parents=True,exist_ok=True)
    raw,public,metadata,master=master_ids(kind,spec)
    log(cohort,kind,'TE rows',len(raw),'samples',len(samples))
    if kind=='reference':
        paths=[Path(spec['nonref_root'])/s/'anno.out_n' for s in samples]
        valcol='Value'
    else:
        paths=[Path(spec['output_dir'])/'refined'/s/'TE_status.refined.tsv.gz' for s in samples]
        valcol='refined_value'
    missing_paths=[str(p) for p in paths if not p.is_file()]
    if missing_paths:raise FileNotFoundError('Missing status inputs; no sample columns removed or fabricated: '+str(missing_paths))
    manifest={'cohort':cohort,'kind':kind,'id_prefix':'REF' if kind=='reference' else 'SAMPLE','samples':samples,'master':stat(master),
              'files':[stat(p) for p in paths],'encoding':ENCODING,'source_value_column':valcol}
    fingerprint=signature(manifest)
    atomic_json(out/f'{kind}.inputs.json',manifest)
    body=cache/'body.tsv.gz';done=cache/'complete.json'
    if body.exists() and done.exists() and json.loads(done.read_text()).get('fingerprint')==fingerprint:
        log(cohort,kind,'reuse completed body')
        summary=json.loads(done.read_text());return body,summary
    rowhash=hashlib.sha256('\n'.join(map(str,raw)).encode()).hexdigest()
    lookup=None
    if kind=='reference':
        lookup=np.full(int(raw.max())+1,-1,dtype=np.int32);lookup[raw]=np.arange(len(raw),dtype=np.int32)
    else:lookup={str(v):i for i,v in enumerate(raw)}

    def load(task):
        j,s,p=task;fp=stat(p);key=signature({'input':fp,'rows':rowhash,'encoding':ENCODING,'field':valcol})
        colpath=cache/f'{s}.npy';auditpath=cache/f'{s}.json'
        if colpath.exists() and auditpath.exists():
            audit=json.loads(auditpath.read_text())
            if audit.get('key')==key:
                v=np.load(colpath,allow_pickle=False)
                if v.shape!=(len(raw),):raise ValueError('Invalid cached column')
                return j,v,audit
        schema={'ID':pl.Int64 if kind=='reference' else pl.String,valcol:pl.Int8}
        d=pl.read_csv(p,separator='\t',columns=['ID',valcol],schema_overrides=schema,
                      null_values=['.','NA','NaN',''],infer_schema_length=1000)
        if d['ID'].null_count() or d['ID'].n_unique()!=d.height:raise ValueError(f'Duplicate or null ID: {p}')
        observed=d['ID'].to_numpy()
        vals=d[valcol].fill_null(-128).to_numpy()
        allowed=[-128,-2,-1,0,1] if kind=='reference' else [-128,-1,0,1]
        if not np.isin(vals,allowed).all():raise ValueError(f'Unexpected values: {p}')
        encoded=np.zeros(len(vals),dtype=np.int8)
        encoded[vals==1]=1;encoded[(vals==0)|(vals==-1)]=-1
        if np.array_equal(observed,raw):column=encoded
        else:
            if kind=='reference':
                if np.any(observed<0) or np.any(observed>=len(lookup)):raise ValueError(f'Library-external IDs: {p}')
                ix=lookup[observed]
            else:ix=np.fromiter((lookup.get(str(i),-1) for i in observed),dtype=np.int32,count=len(observed))
            if np.any(ix<0):raise ValueError(f'Library-external IDs: {p}')
            column=np.zeros(len(raw),dtype=np.int8);column[ix]=encoded
        if stat(p)!=fp:raise ValueError(f'Input modified while reading: {p}')
        audit={'key':key,'sample':s,'input':fp,'reported_rows':d.height,'absent_rows':len(raw)-d.height,
               'original_1':int(np.sum(vals==1)),'original_0':int(np.sum(vals==0)),
               'original_minus1':int(np.sum(vals==-1)),'original_missing':int(np.sum((vals==-128)|(vals==-2))),
               'matrix_1':int(np.sum(column==1)),'matrix_minus1':int(np.sum(column==-1)),
               'matrix_missing':int(np.sum(column==0))}
        if sum(audit[k] for k in ['matrix_1','matrix_minus1','matrix_missing'])!=len(raw):raise ValueError('Count mismatch')
        if audit['matrix_minus1']!=audit['original_0']+audit['original_minus1']:raise ValueError('0 to -1 recode mismatch')
        tmp=Path(str(colpath)+'.partial')
        with tmp.open('wb') as f:np.save(f,column,allow_pickle=False)
        os.replace(tmp,colpath);atomic_json(auditpath,audit)
        return j,column,audit

    matrix=np.zeros((len(raw),len(samples)),dtype=np.int8);audits=[]
    tasks=iter(enumerate(zip(samples,paths)))
    def next_task():
        item=next(tasks,None)
        return None if item is None else (item[0],item[1][0],item[1][1])
    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending=deque()
        for _ in range(workers):
            task=next_task()
            if task is not None:pending.append(pool.submit(load,task))
        while pending:
            j,v,audit=pending.popleft().result()
            matrix[:,j]=v;audits.append(audit)
            if len(audits)==1 or len(audits)%20==0 or len(audits)==len(samples):
                log(cohort,kind,'loaded',len(audits),'/',len(samples),samples[j])
            task=next_task()
            if task is not None:pending.append(pool.submit(load,task))
    flat=np.bincount((matrix.ravel()+1).astype(np.uint8),minlength=3)
    expected=[sum(a['matrix_minus1'] for a in audits),sum(a['matrix_missing'] for a in audits),sum(a['matrix_1'] for a in audits)]
    if list(map(int,flat))!=expected:raise ValueError('Matrix/sample audit mismatch')
    pl.DataFrame([{k:v for k,v in x.items() if k not in ('input','key')} for x in audits]).write_csv(out/f'{kind}.sample_counts.tsv',separator='\t')
    write_body(body,matrix,public,samples,chunk)
    summary={'fingerprint':fingerprint,'rows':len(raw),'samples':len(samples),
             'matrix_minus1':expected[0],'matrix_missing':expected[1],'matrix_1':expected[2],
             'source_value_column':valcol,'reference_pairwise_refined':False if kind=='reference' else None}
    atomic_json(done,summary)
    log(cohort,kind,'DONE',summary)
    return body,summary

DEFAULT_APG_SAMPLES='/home/jmhan/project/APG_v1/run_decom/data/del.hprc1.sam.lis'

def select_samples(cohort, targets, apg_list):
    if not targets or len(targets)!=len(set(targets)):
        raise ValueError('Invalid target sample list')
    if cohort!='APG':
        return targets,dict(policy='all_workflow_targets',selected_count=len(targets))
    path=Path(apg_list).expanduser().resolve()
    wanted=[];excluded=[]
    for number,line in enumerate(path.read_text().splitlines(),1):
        if not line.strip() or line.lstrip().startswith('#'):continue
        row=line.split()
        if len(row)<3:raise ValueError(f'Expected 3-column sam.lis: {path}:{number}')
        if row[2]=='reference' or row[1]=='GRCh38':
            excluded.append(row[1]);continue
        wanted.append(row[1])
    if not wanted or len(wanted)!=len(set(wanted)):
        raise ValueError('Empty or duplicate population samples in APG sample list')
    missing=set(wanted)-set(targets)
    if missing:raise ValueError('APG list samples absent from workflow targets: '+str(sorted(missing)))
    selected=[sample for sample in targets if sample in set(wanted)]
    return selected,dict(policy='APG_sam_list_column_filter',sample_list=stat(path),
        selected_count=len(selected),workflow_target_count=len(targets),
        excluded_reference_rows=excluded,list_samples_outside_workflow_targets=sorted(missing),removed_targets=[s for s in targets if s not in set(wanted)])

def main():
    import re
    p=argparse.ArgumentParser(description='Export reference- and sample-derived TE matrices; preserve missingness and map 0 to -1.')
    p.add_argument('--out-dir',required=True);p.add_argument('--cohorts',nargs='+',default=['APG','HPRC'])
    p.add_argument('--kinds',nargs='+',choices=['reference','nonreference'],default=['reference','nonreference'])
    p.add_argument('--spec', type=Path, help='Use inputs.resolved.json from this run; requires one cohort')
    p.add_argument('--workers',type=int,default=4);p.add_argument('--chunk-rows',type=int,default=8000)
    p.add_argument('--apg-sample-list',default=DEFAULT_APG_SAMPLES,help='APG whitelist: sample column 2; exclude references')
    p.add_argument('--check-samples-only',action='store_true',help='Write sample selection audits without reading status tables or exporting matrices')
    a=p.parse_args()
    if a.spec and len(a.cohorts) != 1:p.error('--spec requires one cohort')
    if any(not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', name) for name in a.cohorts):
        p.error('Invalid cohort label')
    if not a.spec and any(name not in ('APG', 'HPRC') for name in a.cohorts):
        p.error('Custom cohort labels require --spec')
    if a.workers<1 or a.chunk_rows<1:p.error('Positive workers/chunk-rows required')
    if not a.check_samples_only and not shutil.which('pigz'):p.error('pigz is required')
    root=Path(a.out_dir).resolve();root.mkdir(parents=True,exist_ok=True)
    for cohort in a.cohorts:
        specpath=a.spec.resolve() if a.spec else Path('/data/3/users/jmhan/project/TE')/cohort/'10_nonref_unified_iter_v1/inputs.resolved.json'
        spec=json.loads(specpath.read_text())
        samples,selection=(spec['targets'],{'policy':'current_run_targets'}) if a.spec else select_samples(cohort,spec['targets'],a.apg_sample_list)
        if not samples or len(samples)!=len(set(samples)):raise ValueError('Invalid target sample list')
        out=root/cohort;out.mkdir(exist_ok=True)
        (out/'samples.txt').write_text('\n'.join(samples)+'\n')
        shutil.copy2(specpath,out/'workflow.inputs.resolved.json')
        atomic_json(out/'sample_selection.json',selection)
        if cohort=='APG' and not a.spec:shutil.copy2(a.apg_sample_list,out/'APG.sample_whitelist.sam.lis')
        log(cohort,'selected samples',len(samples),'/',len(spec['targets']))
        if a.check_samples_only:continue
        bodies=[];summary={'cohort':cohort,'samples':len(samples),'encoding':ENCODING,'kinds':{}}
        header=gzip.compress(('ID\t'+'\t'.join(samples)+'\n').encode(),compresslevel=1,mtime=0)
        for kind in dict.fromkeys(a.kinds):
            body,stats=build_kind(cohort,kind,spec,samples,out,a.workers,a.chunk_rows)
            name=out/f'{cohort}.{kind}.matrix.tsv.gz'
            if set(a.kinds) != {'reference', 'nonreference'}:
                concat_members(name,header,[body])
            bodies.append(body);summary['kinds'][kind]=stats
        if set(a.kinds)=={'reference','nonreference'}:
            concat_members(out/f'{cohort}.all_TE.matrix.tsv.gz',header,bodies)
        summary['combined_rows']=sum(x['rows'] for x in summary['kinds'].values())
        atomic_json(out/('complete.json' if set(a.kinds)=={'reference','nonreference'} else 'complete.'+'.'.join(dict.fromkeys(a.kinds))+'.json'),summary)
        log(cohort,'ALL MATRICES COMPLETE',summary['combined_rows'],'TE rows')

if __name__=='__main__':main()
