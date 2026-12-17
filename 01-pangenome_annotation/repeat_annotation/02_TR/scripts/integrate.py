"""Integrate existing Other by exact reference interval."""
import argparse,bisect,csv,json,sys,multiprocessing,time
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
from legacy.tr_motif import MOTIF, keep_tr, REVIEW_DISTANCE
from datetime import datetime
from zoneinfo import ZoneInfo
csv.field_size_limit(sys.maxsize)
def progress(stage,**fields):
    print(json.dumps({'time':datetime.now(ZoneInfo('Asia/Shanghai')).isoformat(timespec='seconds'), 'stage':stage,**fields},ensure_ascii=False),file=sys.stderr,flush=True)
@lru_cache(maxsize=100000)
def canonical(s):
    s=s.upper()
    if not s or set(s)-set('ACGT'):raise ValueError('invalid motif')
    for k in range(1,len(s)+1):
        if len(s)%k==0 and s[:k]*(len(s)//k)==s:s=s[:k];break
    rc=s.translate(str.maketrans('ACGT','TGCA'))[::-1]
    return min(t[i:]+t[:i] for t in (s,rc) for i in range(len(t)))
def distance(x,y,edlib):
    if x==y:return 0.0
    best=max(len(x),len(y))
    for fixed,other in ((x,y),(y,x)):
        rc=other.translate(str.maketrans('ACGT','TGCA'))[::-1]
        forms={t[i:]+t[:i] for t in (other,rc) for i in range(len(t))}
        for shifted in forms:
            d=edlib.align(fixed,shifted,mode='NW',task='distance',k=best)['editDistance']
            if d>=0:best=min(best,d)
    return best/max(len(x),len(y))
def representative(support,edlib):
    motifs=sorted(support);dist={}
    for i,x in enumerate(motifs):
        for y in motifs[i+1:]:dist[x,y]=distance(x,y,edlib)
    def d(x,y):return 0.0 if x==y else dist[tuple(sorted((x,y)))]
    weights={m:len(support[m]) for m in motifs};total=sum(weights.values())
    costs={m:sum(weights[n]*d(m,n) for n in motifs)/total for m in motifs}
    chosen=min(motifs,key=lambda m:(round(costs[m],12),-weights[m],len(m),m))
    return chosen,costs,{m:d(chosen,m) for m in motifs}
def process_locus(task):
    """One pool task contains exactly one locus and its sample motif set."""
    import edlib
    key,support=task
    chosen,cost,dist=representative(support,edlib)
    return key,chosen,cost,dist
def main():
    p=argparse.ArgumentParser()
    for k in ('input','annotation','chrom','outdir'):p.add_argument('--'+k,required=True)
    p.add_argument('--workers',type=int,default=20)
    p.add_argument('--kind',choices=('other','ins'),default='other')
    a=p.parse_args();out=Path(a.outdir);out.mkdir(parents=True,exist_ok=True)
    if a.workers<1:p.error('--workers must be positive')
    started=time.monotonic();last_log=started
    progress('start',chrom=a.chrom,workers=a.workers,input=a.input)
    intervals=[]
    with open(a.annotation) as f:
        for line in f:
            if not line.strip() or line.startswith('#'):continue
            z=line.split('\t',6)
            if z[0].split('#')[-1]==a.chrom and float(z[5])>1:intervals.append((int(z[1]),int(z[2])))
    merged=[]
    for s,e in sorted(intervals):
        if merged and s<=merged[-1][1]:merged[-1]=(merged[-1][0],max(e,merged[-1][1]))
        else:merged.append((s,e))
    ends=[e for s,e in merged];groups=defaultdict(lambda:defaultdict(set));raw=defaultdict(Counter);stats=Counter()
    progress('annotation_ready',merged_intervals=len(merged),elapsed_seconds=round(time.monotonic()-started,2))
    with open(a.input) as f,(out/'members.tsv.tmp').open('w') as mf,(out/'excluded.tsv.tmp').open('w') as ef:
        w=csv.writer(mf,delimiter='\t');w.writerow(['record_id','locus_id','sample','ref_chrom','ref_start','ref_end','original_motif','canonical_motif','sample_path','keynode','nodes','trf_score'])
        ew=csv.writer(ef,delimiter='\t');ew.writerow(['record_id','reason'])
        for n,z in enumerate(csv.DictReader(f,delimiter='\t'),1):
            stats['input_records']+=1;reason=''
            now=time.monotonic()
            if now-last_log>=10:
                progress('reading_other',records_seen=n,retained=stats['retained_records'],loci=len(groups),filters=dict(stats),elapsed_seconds=round(now-started,2))
                last_log=now
            if a.kind=='ins':
                if z['3']!='INS':reason='not_INS'
                else:
                    try:s=int(float(z['2']));e=s
                    except (ValueError,OverflowError):reason='invalid_ref_coordinates'
                    if not reason and s<0:reason='invalid_ref_coordinates'
            elif z['3']=='INS':reason='INS'
            else:
                try:s,e=int(float(z['2'])),int(float(z['3']))
                except (ValueError,OverflowError):reason='invalid_ref_coordinates'
                if not reason and (e<=s or s<0):reason='invalid_ref_interval'
                if not reason:
                    i=bisect.bisect_right(ends,s)
                    if i<len(merged) and merged[i][0]<e:reason='ref_TR_annotation_overlap'
            if not reason:
                try:m=canonical(z['5'])
                except ValueError:reason='invalid_motif'
            if not reason and a.kind == 'other' and not keep_tr(m, e-s):
                reason = 'outside_tr_length_limits'
            if reason:stats[reason]+=1;ew.writerow([n,reason]);continue
            locus=f'{a.chrom}:{s}-{e}'
            if a.kind=='ins':locus=f'INS:{locus}'
            sample='_'.join(z['7'].split('@')[:2])
            groups[s,e][m].add(sample);raw[s,e][z['5']]+=1
            w.writerow([n,locus,sample,a.chrom,s,e,z['5'],m,z['7'],z['12'],z['13'],z.get('trf_score','.') ]);stats['retained_records']+=1
    progress('grouping_complete',loci=len(groups),counts=dict(stats),elapsed_seconds=round(time.monotonic()-started,2))
    with (out/'catalog.tsv.tmp').open('w') as cf,(out/'motifs.tsv.tmp').open('w') as tf:
        cw=csv.writer(cf,delimiter='\t');cw.writerow(['locus_id','ref_chrom','ref_start','ref_end','unified_motif','sample_count','motif_count','original_motif_counts','status'])
        tw=csv.writer(tf,delimiter='\t');tw.writerow(['locus_id','canonical_motif','sample_support','weighted_mean_distance','distance_to_unified_motif','samples'])
        ordered_keys=sorted(groups)
        next_key=ordered_keys[0] if ordered_keys else None
        tasks=((key,dict(groups[key])) for key in ordered_keys)
        # Spawn keeps workers from inheriting the full chromosome accumulator.
        pool=multiprocessing.get_context('spawn').Pool(a.workers) if groups and a.workers>1 else None
        try:
            results=pool.imap(process_locus,tasks,chunksize=1) if pool else map(process_locus,tasks)
            progress('motif_comparison_start',total_loci=len(groups),workers=a.workers)
            completed=0;last_log=time.monotonic()
            while completed<len(groups):
                try:
                    result=results.next(timeout=10) if pool else next(results)
                except multiprocessing.TimeoutError:
                    progress('motif_comparison_wait',completed=completed,total_loci=len(groups),next_ref_interval=next_key,elapsed_seconds=round(time.monotonic()-started,2))
                    continue
                (s,e),chosen,cost,dist=result
                support=groups[s,e];locus=f'{a.chrom}:{s}-{e}'
                if a.kind=='ins':locus=f'INS:{locus}'
                samples=set().union(*support.values());status='heterogeneous_review' if max(dist.values())>REVIEW_DISTANCE else 'ok'
                stats['loci']+=1;stats[status]+=1
                cw.writerow([locus,a.chrom,s,e,chosen,len(samples),len(support),json.dumps(raw[s,e],sort_keys=True),status])
                for m in sorted(support):tw.writerow([locus,m,len(support[m]),cost[m],dist[m],','.join(sorted(support[m]))])
                completed+=1
                now=time.monotonic()
                if completed==len(groups) or completed%100==0 or now-last_log>=10:
                    progress('motif_comparison_progress',completed=completed,total_loci=len(groups),last_locus=locus,motif_count=len(support),elapsed_seconds=round(now-started,2))
                    last_log=now
                next_key=ordered_keys[completed] if completed<len(ordered_keys) else None
        except BaseException:
            if pool:pool.terminate()
            raise
        finally:
            if pool:pool.close();pool.join()
    for name in ('catalog.tsv','motifs.tsv','members.tsv','excluded.tsv'):(out/(name+'.tmp')).replace(out/name)
    (out/'summary.json').write_text(json.dumps({'chrom':a.chrom,'workers':a.workers,'task_unit':'one ref locus','group_key':'exact existing ref chromosome/start/end; no graph remapping','annotation':a.annotation,'annotation_filter':'ConsensusSize>1' if a.kind=='other' else 'not applied to insertion point','kind':a.kind,'counts':dict(stats)},indent=2))
    progress('finished',counts=dict(stats),elapsed_seconds=round(time.monotonic()-started,2),output=str(out))
if __name__=='__main__':main()
