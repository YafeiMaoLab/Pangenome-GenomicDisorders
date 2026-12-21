#!/usr/bin/env python3
import argparse
from bisect import bisect_right
from collections import Counter, OrderedDict, defaultdict
import csv
import gzip
import json
import logging
from pathlib import Path
import sys
import time

limit=sys.maxsize
while True:
    try:csv.field_size_limit(limit);break
    except OverflowError:limit//=10
POLICY='directional-pair-candidate-coverage-v1'
FIELDS=['source_unique_ID','pair_check','source_fragment_count','covered_fragment_count',
        'source_union_bp','covered_union_bp','coverage_fraction','full_candidate_count',
        'overlapping_candidate_count','target_candidate_evidence_json']


def integer(text):
    try:return int(text)
    except ValueError:
        a,d,b=text.partition('.')
        if d and b and set(b)=={'0'}:return int(a)
        raise ValueError('Not an integer coordinate: '+text)


def merge(intervals):
    result=[]
    for s,e in sorted(set(intervals)):
        if e<=s:continue
        if result and s<=result[-1][1]:result[-1]=(result[-1][0],max(e,result[-1][1]))
        else:result.append((s,e))
    return result


def covered(intervals,start,end):
    i=bisect_right(intervals,(start,float('inf')))-1
    return end>start and i>=0 and intervals[i][0]<=start and intervals[i][1]>=end


def overlap_bp(a,b):
    i=j=total=0
    while i<len(a) and j<len(b):
        total+=max(0,min(a[i][1],b[j][1])-max(a[i][0],b[j][0]))
        if a[i][1]<b[j][1]:i+=1
        else:j+=1
    return total


class Index:
    def __init__(self,entries):
        self.entries=sorted(entries)
        self.maxends=[];end=-1
        for s,e,k in self.entries:
            end=max(end,e);self.maxends.append(end)

    def hits(self,start,end):
        i=bisect_right(self.maxends,start)
        while i<len(self.entries):
            s,e,key=self.entries[i]
            if s>=end:break
            if e>start:yield key
            i+=1


def read_bed(path):
    with open(path) as f:
        for n,line in enumerate(f,1):
            if not line.strip() or line.startswith('#'):continue
            fields=line.split()
            if len(fields)!=12:raise ValueError(f'{path}:{n}: expected 12 columns')
            s,e=integer(fields[1]),integer(fields[2])
            if s<0 or e<s:raise ValueError(f'{path}:{n}: invalid BED interval')
            parts=fields[11].split('::')
            if len(parts)!=3 or parts[1]!=fields[0]:raise ValueError('Expected sample::contig::ID')
            yield fields,s,e,parts


def write_json(path,data):
    with open(path,'w') as f:json.dump(data,f,indent=2)


def resolve_targets(spec):
    aliases={}
    for path in spec['cor_name_files']:
        with open(path) as f:
            for line in f:
                if not line.strip() or line.startswith('#'):continue
                fields=line.split()
                if len(fields)<2:raise ValueError('Invalid cor_name record')
                sample,key=fields[:2]
                if '#' in key:
                    samplepart,hap=key.rsplit('#',1);key=samplepart+'_'+hap
                folded=sample.casefold()
                if folded in aliases and aliases[folded]!=key:raise ValueError('Conflicting cor_name: '+sample)
                aliases[folded]=key
    result={}
    stems={p.stem for p in Path(spec['pair_root']).glob('*.tsv')}
    for sample in spec['targets']:
        key=aliases.get(sample.casefold())
        if key is None:
            import re
            match=re.fullmatch(r'(.+)_hap(\d+)',sample,flags=re.I)
            if match:key=match[1]+'_'+match[2]
            else:
                options=[x for x in stems if x.rsplit('_',1)[0].casefold()==sample.casefold()]
                if len(options)!=1:raise ValueError('Cannot resolve target sample key: '+sample)
                key=options[0]
        if key in result.values():raise ValueError('Multiple target samples resolve to '+key)
        result[sample]=key
    return result


def split_catalogue(args):
    spec=json.loads(Path(args.spec).read_text())
    out=Path(args.output);out.mkdir(parents=True,exist_ok=False)
    shards=out/'sources';shards.mkdir()
    handles=OrderedDict();prefixes={};counts=Counter();started=last=time.monotonic()
    source_set=set(spec['sources'])
    for sample in spec['sources']:
        if '/' in sample or '\\' in sample:raise ValueError('Unsafe sample name')
        (shards/(sample+'.bed')).touch()
    try:
        for n,(fields,s,e,parts) in enumerate(read_bed(spec['catalogue']),1):
            sample=parts[0]
            if sample not in source_set:raise ValueError('Catalogue sample absent from sample_order.used.txt: '+sample)
            chromparts=fields[0].split('#',2)
            if len(chromparts)!=3:raise ValueError('Expected sample#hap#contig chromosome')
            key=chromparts[0]+'_'+chromparts[1]
            if sample in prefixes and prefixes[sample]!=key:raise ValueError('Multiple A sample keys for '+sample)
            prefixes[sample]=key
            if sample in handles:f=handles.pop(sample)
            else:f=open(shards/(sample+'.bed'),'a')
            handles[sample]=f;f.write('\t'.join(fields)+'\n');counts[sample]+=1
            if len(handles)>32:handles.popitem(last=False)[1].close()
            if n%10000==0 and time.monotonic()-last>=30:
                logging.info('Split catalogue rows=%d elapsed=%.0fs',n,time.monotonic()-started);last=time.monotonic()
    finally:
        for f in handles.values():f.close()
    manifest=dict(policy=POLICY,spec=spec,source_keys=prefixes,source_fragment_rows=dict(counts),target_keys=resolve_targets(spec))
    write_json(out/'manifest.json',manifest)
    logging.info('Catalogue split complete source samples=%d fragment rows=%d',len(prefixes),sum(counts.values()))


def check_source(args):
    split=Path(args.split)
    manifest=json.loads((split/'manifest.json').read_text())
    spec=manifest['spec'];targets=manifest['target_keys']
    reverse={v:k for k,v in targets.items()}
    out=Path(args.output);out.mkdir(parents=True,exist_ok=False);(out/'targets').mkdir()
    tes=defaultdict(list);te_chr={};bychr=defaultdict(list)
    for fields,s,e,parts in read_bed(split/'sources'/(args.sample+'.bed')):
        uid=fields[11];tes[uid].append((s,e));te_chr[uid]=fields[0].split('#',2)[2]
        if e>s:bychr[te_chr[uid]].append((s,e,uid))
    with gzip.open(out/'source_TE_meta.tsv.gz','wt',newline='') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['ID','source_fragment_count','source_union_bp','invalid_length'])
        for uid,fragments in tes.items():
            w.writerow([uid,len(fragments),sum(e-s for s,e in merge(fragments)),int(any(e<=s for s,e in fragments))])
    indexes={chrom:Index(entries) for chrom,entries in bychr.items()}
    expected=manifest['source_keys'].get(args.sample)
    pair=Path(spec['pair_root'])/(str(expected)+'.tsv')
    group_rows=defaultdict(set);b_bounds={};b_seen=Counter();stats=Counter()
    started=last=time.monotonic()
    if tes and pair.is_file():
        with open(pair,newline='',encoding='utf-8-sig') as f:
            reader=csv.DictReader(f,delimiter='\t')
            required={'sample_A','region_A','sample_B','region_B','A_chr','A_start','A_end','B_chr','B_start','B_end'}
            if not required.issubset(reader.fieldnames or []):raise ValueError('Missing pair table columns: '+str(pair))
            for n,row in enumerate(reader,1):
                stats['rows_scanned']+=1
                if n%10000==0 and time.monotonic()-last>=30:
                    logging.info('source=%s pair rows=%d relevant=%d elapsed=%.0fs',args.sample,n,stats['relevant_rows'],time.monotonic()-started)
                    last=time.monotonic()
                if row['sample_A']!=expected:raise ValueError(f'{pair}:{n+1}: unexpected sample_A={row["sample_A"]}, expected {expected}')
                b=row['sample_B'];b_seen[b]+=1
                if b not in reverse:continue
                index=indexes.get(row['A_chr'])
                if index is None:continue
                s,e=integer(row['A_start']),integer(row['A_end'])
                bs,be=integer(row['B_start']),integer(row['B_end'])
                if min(s,e,bs,be)<0 or e<s or be<bs:raise ValueError(f'{pair}:{n+1}: invalid pair coordinates')
                if e==s:stats['empty_A_intervals']+=1;continue
                if next(index.hits(s,e),None) is None:continue
                g=(b,row['A_chr'],row['B_chr'],row['region_B'])
                group_rows[g].add((s,e))
                old=b_bounds.get(g,(bs,be));b_bounds[g]=(min(old[0],bs),max(old[1],be))
                stats['relevant_rows']+=1
                now=time.monotonic()
                if now-last>=30:
                    logging.info('source=%s pair rows=%d relevant=%d elapsed=%.0fs',args.sample,n,stats['relevant_rows'],now-started)
                    last=now
    else:
        logging.warning('source=%s pair file missing or no retained source TEs: %s',args.sample,pair)
    groups={k:merge(v) for k,v in group_rows.items()}
    del group_rows
    grouped=defaultdict(list);all_intervals=defaultdict(list)
    for g,intervals in groups.items():
        b,chrom,bc,reg=g
        grouped[b,chrom].append((intervals[0][0],intervals[-1][1],g))
        all_intervals[b,chrom].extend(intervals)
    group_indexes={k:Index(v) for k,v in grouped.items()}
    unions={k:merge(v) for k,v in all_intervals.items()}
    counts=Counter();written=0
    for target,b in targets.items():
        if not b_seen[b]:continue
        with gzip.open(out/'targets'/(target+'.tsv.gz'),'wt',newline='') as f:
            w=csv.writer(f,delimiter='\t');w.writerow(FIELDS)
            for uid,fragments in tes.items():
                chrom=te_chr[uid];idx=group_indexes.get((b,chrom))
                if idx is None:continue
                candidates=set()
                for s,e in fragments:
                    if e>s:candidates.update(idx.hits(s,e))
                merged_fragments=merge(fragments)
                source_bp=sum(e-s for s,e in merged_fragments)
                union=unions[b,chrom]
                bp=overlap_bp(merged_fragments,union)
                if not bp:continue
                count=sum(covered(union,s,e) for s,e in fragments)
                invalid=any(e<=s for s,e in fragments)
                evidence=[];full=0;overlapping=0
                for g in sorted(candidates):
                    covered_bp=overlap_bp(merged_fragments,groups[g])
                    if not covered_bp:continue
                    overlapping+=1
                    complete=not invalid and all(covered(groups[g],s,e) for s,e in fragments)
                    full+=complete
                    if args.evidence_limit>0:
                        bs,be=b_bounds[g]
                        evidence.append(dict(B_chr=g[2],region_B=g[3],B_start=bs,B_end=be,
                            A_covered_bp=covered_bp,covers_complete_TE=complete))
                        evidence.sort(key=lambda x:(not x['covers_complete_TE'],-x['A_covered_bp'],x['B_chr'],x['region_B']))
                        del evidence[args.evidence_limit:]
                if invalid:state='SOURCE_INVALID_LENGTH'
                elif count==len(fragments):state='PAIR_FULL'
                else:state='PAIR_PARTIAL'
                w.writerow([uid,state,len(fragments),count,source_bp,bp,
                    f'{bp/source_bp:.8f}' if source_bp else 'NA',full,overlapping,
                    json.dumps(evidence,separators=(',',':'))])
                counts[state]+=1;written+=1
        logging.info('source=%s completed target=%s sparse records=%d elapsed=%.0fs',args.sample,target,written,time.monotonic()-started)
    write_json(out/'complete.json',dict(policy=POLICY,source_sample=args.sample,source_key=expected,
        source_TE_count=len(tes),pair_file=str(pair),pair_file_exists=bool(expected and pair.is_file()),
        targets_with_any_relation=dict(b_seen),stats=dict(stats),sparse_states=dict(counts)))


def annotate(args):
    manifest=json.loads((Path(args.split)/'manifest.json').read_text());targetkey=manifest['target_keys'][args.sample]
    states={};reports={};metadata={}
    started=time.monotonic()
    for source in manifest['spec']['sources']:
        folder=Path(args.sources)/source
        report=json.loads((folder/'complete.json').read_text())
        if report['policy']!=POLICY:raise ValueError('Wrong source cache policy')
        reports[source]=report
        with gzip.open(folder/'source_TE_meta.tsv.gz','rt',newline='') as f:
            for row in csv.DictReader(f,delimiter='\t'):
                uid=row['ID']
                if uid in metadata:raise ValueError('Duplicate source metadata ID: '+uid)
                metadata[uid]=(row['source_fragment_count'],row['source_union_bp'],row['invalid_length'])
        shard=folder/'targets'/(args.sample+'.tsv.gz')
        if shard.is_file():
            with gzip.open(shard,'rt',newline='') as f:
                for row in csv.DictReader(f,delimiter='\t'):
                    uid=row.pop('source_unique_ID')
                    if uid in states:raise ValueError('Duplicate pair cache ID: '+uid)
                    states[uid]=row
    out=Path(args.output);out.mkdir(parents=True,exist_ok=False)
    counts=Counter();seen=set();last=time.monotonic()
    columns=['source_sample','source_contig','source_ID','target_sample','ID','Value','reason']+FIELDS[1:]+['pair_target_key']
    with gzip.open(args.status,'rt',newline='') as src,gzip.open(out/'TE_status.pairwise.tsv.gz','wt',newline='') as dst:
        header=src.readline().rstrip('\r\n').split('\t')
        required=['ID','Value','reason','target_sample']
        if not set(required).issubset(header):raise ValueError('Missing finalized feature status columns')
        positions={k:header.index(k) for k in required};end=max(positions.values())+1
        w=csv.DictWriter(dst,fieldnames=columns,delimiter='\t');w.writeheader()
        for n,line in enumerate(src,1):
            if not line.strip():continue
            fields=line.rstrip('\r\n').split('\t',end)
            if len(fields)<end:raise ValueError(f'Malformed status row {n+1}')
            uid=fields[positions['ID']];parts=uid.split('::')
            if len(parts)!=3 or uid in seen:raise ValueError('Malformed/duplicate source ID: '+uid)
            seen.add(uid);source,contig,original=parts
            if source not in reports:raise ValueError('Source not in catalogue manifest: '+source)
            if uid not in metadata:raise ValueError('Feature ID absent from source catalogue: '+uid)
            if fields[positions['target_sample']]!=args.sample:raise ValueError('Target status mismatch')
            evidence=states.get(uid)
            if evidence is None:
                report=reports[source]
                if metadata[uid][2]=='1':state='SOURCE_INVALID_LENGTH'
                elif not report['pair_file_exists']:state='SOURCE_PAIR_FILE_MISSING'
                elif not report['targets_with_any_relation'].get(targetkey):state='TARGET_NO_RELATION_ROWS'
                else:state='PAIR_NONE'
                evidence={k:'NA' for k in FIELDS[1:]}
                evidence.update(pair_check=state,covered_union_bp='0',coverage_fraction='0',
                    covered_fragment_count='0',full_candidate_count='0',overlapping_candidate_count='0',
                    target_candidate_evidence_json='[]',source_fragment_count=metadata[uid][0],source_union_bp=metadata[uid][1])
            row=dict(source_sample=source,source_contig=contig,source_ID=original,target_sample=args.sample,
                ID=uid,Value=fields[positions['Value']],reason=fields[positions['reason']],pair_target_key=targetkey,**evidence)
            w.writerow(row);counts[row['Value'],row['reason'],row['pair_check']]+=1
            if n%10000==0 and time.monotonic()-last>=30:
                logging.info('target=%s rows=%d elapsed=%.0fs',args.sample,n,time.monotonic()-started);last=time.monotonic()
    extras=set(states)-seen
    expected=sum(r['source_TE_count'] for r in reports.values())
    if extras or len(seen)!=expected:raise ValueError('Feature status and source catalogue ID sets/counts differ')
    with open(out/'summary.tsv','w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['Value','reason','pair_check','TE_count'])
        for key,count in sorted(counts.items()):w.writerow([*key,count])
    write_json(out/'complete.json',dict(policy=POLICY,target_sample=args.sample,target_key=targetkey,source_TE_count=len(seen)))


def main():
    p=argparse.ArgumentParser(description='Batch source TE coverage using directional A -> B region-pair tables.\n\nCoverage is coverage by candidate A intervals, not a basewise alignment or\nproof of target biological absence. Existing feature states are unchanged.\n');sub=p.add_subparsers(dest='action',required=True)
    s=sub.add_parser('split');s.add_argument('--spec',required=True);s.add_argument('--output',required=True)
    s=sub.add_parser('source');s.add_argument('--split',required=True);s.add_argument('--sample',required=True);s.add_argument('--output',required=True);s.add_argument('--evidence-limit',type=int,default=10)
    s=sub.add_parser('annotate')
    for name in ('split','sources','sample','status','output'):s.add_argument('--'+name,required=True)
    a=p.parse_args();logging.basicConfig(level=logging.INFO,format='%(asctime)s %(levelname)s %(message)s')
    if a.action=='split':split_catalogue(a)
    elif a.action=='source':check_source(a)
    else:annotate(a)


if __name__=='__main__':main()
