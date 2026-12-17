"""Recount existing Other memberships with the integrated locus motif; no rescue."""
import argparse,csv,json,sys,subprocess,time,re,hashlib
from pathlib import Path
from collections import OrderedDict,Counter
from concurrent.futures import ThreadPoolExecutor,as_completed
from tr_window_limit import MAX_WINDOW_BP,legacy_guard,mapping_audit
csv.field_size_limit(sys.maxsize)
FIELDS=['1','2','3','5','7','12','13','record_id','locus_id','original_motif']
RESULT=['record_id','locus_id','sample','original_motif','unified_motif','CN','forward_CN','reverse_CN','status','sample_contig','sample_start','sample_end','called_motifs','similarity']
def log(stage,**kw):print(json.dumps(dict(stage=stage,**kw)),file=sys.stderr,flush=True)
def patch_legacy(source):
    source=source.replace('findpos_cleaned=pd.read_csv("INSOTHER.al.clean", sep=\'\\t\')','findpos_cleaned=pd.read_csv("INSOTHER.al.clean", sep=\'\\t\', dtype={"13":str,"12":str,"7":str})')
    skip='        if ini1>10:\n            break\n'
    if source.count(skip)!=1:raise ValueError('legacy direction shortcut changed')
    source=source.replace(skip,'').replace('ini1=lastcn','ini1=outcn').replace('ini2=lastcn','ini2=outcn')
    loop="for cnmotif in [row['5']]:"
    if source.count(loop)!=2:raise ValueError('legacy motif loops changed')
    source=source.replace(loop,"for cnmotif in cyclic_phases(row['5']):")
    for direction in (1,2):
        source=source.replace(f"generate_motif_pos(initid,{direction},[row['5']])",f'generate_motif_pos(initid,{direction},[cnmotif])')
    source=re.sub(r'^[ \t]*print\((examin|row|key)\)[ \t]*$','',source,flags=re.M)
    source=source.replace('    alldflis.append(poslis)',"    record_meta.append((int(index),ini1,ini2))\n    alldflis.append(poslis)\n    if len(alldflis)%100==0:print('COUNT_PROGRESS',sam,len(alldflis),len(examin),flush=True)")
    prefix="""record_meta=[]
def cyclic_phases(m):
    return sorted({m[i:]+m[:i] for i in range(len(m))})
"""
    suffix="\nwith open(args.o+'.meta.json','w') as _f:json.dump(record_meta,_f)\n"
    return prefix+source+suffix
def main():
    p=argparse.ArgumentParser()
    for k in ('members','catalog','preproc','legacy','fasta-dir','chrom','ref-chrom','aliases','outdir'):p.add_argument('--'+k,required=True)
    p.add_argument('--workers',type=int,default=20);p.add_argument('--python',default=sys.executable)
    a=p.parse_args();start=time.monotonic();out=Path(a.outdir);work=out/'work';work.mkdir(parents=True,exist_ok=True)
    aliases=Path(a.aliases).read_text().split();allowed=set(aliases)
    with open(a.catalog) as f:motifs={r['locus_id']:r['unified_motif'] for r in csv.DictReader(f,delimiter='\t')}
    handles=OrderedDict();seen=set();counts=Counter()
    log('partition_start',workers=a.workers,loci=len(motifs))
    try:
        with open(a.members) as f:
            for r in csv.DictReader(f,delimiter='\t'):
                sample=r['sample']
                if sample not in allowed:raise ValueError('Unexpected sample '+sample)
                if sample not in handles:
                    if len(handles)>=64:handles.popitem(last=False)[1][0].close()
                    d=work/sample;d.mkdir(exist_ok=True);fp=(d/'INSOTHER.al.clean').open('a' if sample in seen else 'w')
                    w=csv.writer(fp,delimiter='\t',lineterminator='\n')
                    if sample not in seen:w.writerow(FIELDS);seen.add(sample)
                    handles[sample]=(fp,w)
                handles.move_to_end(sample)
                handles[sample][1].writerow([r['ref_chrom'],r['ref_start'],r['ref_end'],motifs[r['locus_id']],r['sample_path'],r['keynode'],r['nodes'],r['record_id'],r['locus_id'],r['original_motif']]);counts[sample]+=1
    finally:
        for fp,w in handles.values():fp.close()
    original_source=patch_legacy((Path(a.legacy)/'process_otherpos2.py').read_text())
    source=legacy_guard(original_source)
    patched=out/'process_otherpos2.unified.py';patched.write_text(source)
    audit_script=out/'audit_initial_windows.py';audit_script.write_text(mapping_audit(original_source))
    code_signature=hashlib.sha256(source.encode()+Path(__file__).read_bytes()+(Path(a.legacy)/'vnre_fun_moti.py').read_bytes()).hexdigest()
    compatible=Path(__file__).with_name('recount_existing.pre_100kb.py')
    old_code_signature=hashlib.sha256(original_source.encode()+compatible.read_bytes()+(Path(a.legacy)/'vnre_fun_moti.py').read_bytes()).hexdigest()
    names={z[1]:z[0] for line in (Path(a.preproc)/'cor_name.bed').read_text().splitlines() if (z:=line.split())}
    log('partition_finished',samples=len(seen),records=sum(counts.values()),elapsed_seconds=round(time.monotonic()-start,2))
    def run_sample(sample):
        target=out/(sample+'.recount.tsv');end=out/(sample+'.END')
        donefile=out/(sample+'.done.json');digest=hashlib.sha256(code_signature.encode());old_digest=hashlib.sha256(old_code_signature.encode())
        if counts[sample]:
            input_bytes=(work/sample/'INSOTHER.al.clean').read_bytes();digest.update(input_bytes);old_digest.update(input_bytes)
            for path in [Path(a.preproc)/'Wpath'/names[sample]/f'{sample}_{a.chrom}.W',Path(a.preproc)/'seg_db/data.mdb',Path(a.fasta_dir)/(names[sample]+'.fa')]:
                st=path.stat();identity=f'{path}:{st.st_size}:{st.st_mtime_ns}'.encode();digest.update(identity);old_digest.update(identity)
        identity=f'{sample}:{a.chrom}:{a.ref_chrom}:{a.preproc}:{a.fasta_dir}'.encode();digest.update(identity);old_digest.update(identity)
        signature=digest.hexdigest()
        if donefile.exists() and target.exists() and end.exists():
            previous=json.loads(donefile.read_text())
            if previous['signature']==signature:
                log('sample_reused',sample=sample)
                return sample,previous['counts']
            if previous['signature']==old_digest.hexdigest():
                audit_output=out/(sample+'.initial_window_audit')
                if counts[sample]:
                    with (out/(sample+'.window_audit.log')).open('w') as lf:
                        subprocess.run([a.python,'-B',str(audit_script),'--s',sample,'--o',str(audit_output),'--script',a.legacy,'--w',a.preproc.rstrip('/')+'/','--fapath',a.fasta_dir.rstrip('/')+'/','--CHR',a.chrom,'--CHRp',a.ref_chrom],cwd=work/sample,stdout=lf,stderr=subprocess.STDOUT,check=True)
                    exclusions=json.loads(Path(str(audit_output)+'.window_exclusions.json').read_text())
                else:exclusions={}
                if not exclusions:
                    temporary=Path(str(donefile)+'.tmp');temporary.write_text(json.dumps({'signature':signature,'counts':previous['counts'],'window_limit_bp':MAX_WINDOW_BP,'reused_after_mapping_audit':True}));temporary.replace(donefile)
                    log('sample_reused_after_window_audit',sample=sample)
                    return sample,previous['counts']
        inputs=[];endrows=[];meta=[];exclusions={}
        if counts[sample]:
            d=work/sample
            with (d/'INSOTHER.al.clean').open() as f:inputs=list(csv.DictReader(f,delimiter='\t'))
            (d/'INSOTHER.al.sam').write_text('7\n'+''.join(x+'\n' for x in sorted({r['7'] for r in inputs})))
            tmp=str(end)+'.tmp'
            Path(tmp+'.meta.json').unlink(missing_ok=True)
            with (out/(sample+'.log')).open('w') as lf:
                subprocess.run([a.python,'-B',str(patched),'--s',sample,'--o',tmp,'--script',a.legacy,'--w',a.preproc.rstrip('/')+'/','--fapath',a.fasta_dir.rstrip('/')+'/','--CHR',a.chrom,'--CHRp',a.ref_chrom],cwd=d,stdout=lf,stderr=subprocess.STDOUT,check=True)
            with open(tmp) as f:
                rd=csv.reader(f,delimiter='\t');next(rd,None);endrows=list(rd)
            mp=Path(tmp+'.meta.json')
            if mp.exists():meta=json.loads(mp.read_text())
            exclusions=json.loads(Path(tmp+'.window_exclusions.json').read_text())
            if len(meta)!=len(endrows):raise ValueError('END/metadata row mismatch: '+sample)
            Path(tmp).replace(end)
        else:end.write_text('')
        indexed={int(m[0]):(z,m) for z,m in zip(endrows,meta)}
        states=Counter()
        with Path(str(target)+'.tmp').open('w') as f:
            w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(RESULT)
            for i,r in enumerate(inputs):
                prefix=[r['record_id'],r['locus_id'],sample,r['original_motif'],r['5']]
                if str(i) in exclusions:
                    window=exclusions[str(i)]
                    w.writerow(prefix+['NA','','','window_exceeds_limit',window['contig'],window['start'],window['end'],'','']);states['window_exceeds_limit']+=1;continue
                if i not in indexed:
                    w.writerow(prefix+['NA','','','unmapped_existing_nodes','','','','','']);states['unmapped_existing_nodes']+=1;continue
                z,m=indexed[i]
                if len(z)!=13:raise ValueError('Invalid END row: '+sample)
                status='called' if float(z[2])>0 else 'no_call_legacy'
                w.writerow(prefix+[z[2] if float(z[2])>0 else 'NA',m[1],m[2],status,z[4],z[5],z[6],z[7],z[8]]);states[status]+=1
        Path(str(target)+'.tmp').replace(target)
        temporary=Path(str(donefile)+'.tmp');temporary.write_text(json.dumps({'signature':signature,'counts':dict(states)}));temporary.replace(donefile)
        return sample,dict(states)
    totals=Counter();failures={};done=0
    # Threads only supervise subprocesses: at most workers actual counting processes.
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        futures={pool.submit(run_sample,s):s for s in aliases}
        for f in as_completed(futures):
            s=futures[f]
            try:sample,states=f.result();totals.update(states);done+=1;log('sample_finished',sample=sample,completed=done,total=len(aliases),counts=states,elapsed_seconds=round(time.monotonic()-start,2))
            except Exception as e:failures[s]=repr(e);log('sample_failed',sample=s,error=repr(e))
    if failures:
        (out/'failures.json').write_text(json.dumps(failures,indent=2));raise RuntimeError('Some samples failed; see failures.json and sample logs')
    merged=out/'recount.tsv'
    with Path(str(merged)+'.tmp').open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(RESULT)
        for s in aliases:
            with (out/(s+'.recount.tsv')).open() as sf:
                next(sf,None)
                for line in sf:f.write(line)
    Path(str(merged)+'.tmp').replace(merged)
    report={'samples':len(aliases),'input_records':sum(counts.values()),'result_counts':dict(totals),'workers':a.workers,'elapsed_seconds':time.monotonic()-start,'scope':'existing Other only; original node spans; unified locus motif with all phases and both strands'}
    (out/'summary.json').write_text(json.dumps(report,indent=2));log('finished',**report)
if __name__=='__main__':main()
