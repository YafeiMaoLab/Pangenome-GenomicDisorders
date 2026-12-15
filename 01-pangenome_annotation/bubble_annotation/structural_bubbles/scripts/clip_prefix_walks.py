"""Build coordinate-preserving W fragments for a reference-prefix graph example.

S/L/H records must already be extracted from the matching original graph. Walks
are split at excluded nodes; no new edges, node IDs, or artificial joins are made.
"""
import argparse
import csv
import json
import multiprocessing as mp
from pathlib import Path
import re
import shutil
import time
import numpy as np

TOKEN=re.compile(r'[><](\d+)')
LENGTHS=FLAGS=EDGES=OPTIONS=None


def initialize(lengths,flags,options):
    global LENGTHS,FLAGS,EDGES,OPTIONS
    LENGTHS=np.load(lengths,mmap_mode='r');FLAGS=np.load(flags,mmap_mode='r');EDGES=np.load(options['edges'],mmap_mode='r');OPTIONS=options


def clip_one(task):
    index,row=task
    path=Path(OPTIONS['parts'])/f'{index:04d}.W'
    stats=dict(sample=row['sample'],input_records=0,fragments=0,bases=0,reference_end=None)
    with Path(row['w_path']).open() as source,path.open('w') as out:
        for line in source:
            z=line.rstrip('\n').split('\t')
            if len(z)<7 or z[0]!='W':continue
            if (z[1],z[2])!=(row['genome'],row['haplotype']):
                raise ValueError('Source W genome/haplotype does not match sample manifest: '+row['sample'])
            stats['input_records']+=1
            walk=z[6]
            encoded=np.frombuffer(walk.encode('ascii'),dtype=np.uint8)
            boundaries=np.flatnonzero((encoded==ord('>')) | (encoded==ord('<')))
            ids=np.fromstring(walk.translate(str.maketrans('><','  ')),dtype=np.uint32,sep=' ')
            if len(ids)!=len(boundaries):raise ValueError('Invalid GFA walk encoding: '+row['sample'])
            if not len(ids):continue
            sizes=LENGTHS[ids]
            if np.any(sizes==0):raise ValueError('W nodes missing source lengths: '+row['sample'])
            ends=np.cumsum(sizes,dtype=np.uint64)
            original_start=int(z[4]);original_end=int(z[5])
            if int(ends[-1])!=original_end-original_start:
                raise ValueError('Original W span differs from sequence lengths: '+row['sample']+' '+z[3])
            mask=np.array(FLAGS[ids],dtype=np.bool_)
            if row['role']=='reference':
                if z[3]!=OPTIONS['chrom']:continue
                if original_start!=0:raise ValueError('Reference prefix must start at coordinate zero')
                count=int(np.searchsorted(ends,OPTIONS['end'],side='left'))+1
                if count>len(ids):raise ValueError('Requested prefix extends beyond reference walk')
                if not np.all(mask[:count]):raise ValueError('Subgraph omitted reference prefix nodes')
                mask[count:]=False
                stats['reference_end']=int(ends[count-1])
            adjacency=mask[:-1] & mask[1:]
            oriented=ids.astype(np.uint64)*2+(encoded[boundaries]==ord('<'))
            left=oriented[:-1][adjacency];right=oriented[1:][adjacency]
            keys=np.minimum((left<<np.uint64(32))|right,((right^np.uint64(1))<<np.uint64(32))|(left^np.uint64(1)))
            if len(keys):
                locations=np.searchsorted(EDGES,keys)
                valid=locations<len(EDGES)
                valid[valid] &= EDGES[locations[valid]]==keys[valid]
                if not np.all(valid):raise ValueError('Retained W adjacency absent from selected original L records: '+row['sample'])
            starts=np.flatnonzero(mask & np.concatenate(([True],~mask[:-1])))
            stops=np.flatnonzero(mask & np.concatenate((~mask[1:],[True])))+1
            if not len(starts):continue
            for a,b in zip(starts,stops):
                a,b=int(a),int(b)
                begin=original_start+(int(ends[a-1]) if a else 0)
                end=original_start+int(ends[b-1])
                fragment=walk[int(boundaries[a]):int(boundaries[b]) if b<len(ids) else len(walk)]
                fields=['W',z[1],z[2],z[3],str(begin),str(end),fragment]
                # Other W tags may describe the untrimmed record, so retain only
                # standard W fields with correctly recalculated fragment bounds.
                out.write('\t'.join(fields)+'\n')
                stats['fragments']+=1;stats['bases']+=end-begin
    return stats


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for field in ['graph-records','node-lengths','source-samples','output','work-dir','chrom']:
        p.add_argument('--'+field,required=True)
    p.add_argument('--end',type=int,required=True);p.add_argument('--processes',type=int,default=4)
    a=p.parse_args();work=Path(a.work_dir);work.mkdir(parents=True,exist_ok=True)
    lengths=np.load(a.node_lengths,mmap_mode='r');flags=np.zeros(len(lengths),dtype=np.bool_)
    segments=links=0;edge_keys=[]
    with Path(a.graph_records).open() as source:
        for line in source:
            if line.startswith('S\t'):
                z=line.rstrip('\r\n').split('\t',3);node=int(z[1]);flags[node]=True;segments+=1
                if int(lengths[node])!=len(z[2]):raise ValueError('Source S sequence length and subgraph differ')
            elif line.startswith('L\t'):
                z=line.split('\t');u=2*int(z[1])+(z[2]=='-');v=2*int(z[3])+(z[4]=='-')
                edge_keys.append(min((u<<32)|v,((v^1)<<32)|(u^1)));links+=1
    flag_file=work/'selected_nodes.npy';np.save(flag_file,flags)
    edge_file=work/'selected_edges.npy';np.save(edge_file,np.unique(np.array(edge_keys,dtype=np.uint64)))
    with Path(a.source_samples).open() as h:rows=list(csv.DictReader(h,delimiter='\t'))
    options=dict(parts=str(work),chrom=a.chrom,end=a.end,edges=str(edge_file))
    tasks=list(enumerate(rows));stats=[];started=time.monotonic()
    with mp.get_context('fork').Pool(a.processes,initializer=initialize,initargs=(a.node_lengths,str(flag_file),options)) as pool:
        for result in pool.imap_unordered(clip_one,tasks,chunksize=1):
            stats.append(result)
            if len(stats)%20==0 or len(stats)==len(rows):
                print(f'walk samples {len(stats)}/{len(rows)}; elapsed={time.monotonic()-started:.1f}s',flush=True)
    by_name={r['sample']:r for r in stats}
    missing=[r['sample'] for r in stats if not r['fragments']]
    ref=[r for r in rows if r['role']=='reference']
    if len(ref)!=1 or by_name[ref[0]['sample']]['fragments']!=1:
        raise ValueError('Expected one complete reference prefix walk')
    output=Path(a.output);output.parent.mkdir(parents=True,exist_ok=True)
    temporary=output.with_suffix(output.suffix+'.tmp')
    with temporary.open('wb') as out,Path(a.graph_records).open('rb') as graph:
        shutil.copyfileobj(graph,out,4*1024*1024)
        for index,row in tasks:
            with (work/f'{index:04d}.W').open('rb') as h:shutil.copyfileobj(h,out,4*1024*1024)
    temporary.replace(output)
    report=dict(chromosome=a.chrom,requested_start_0based=0,requested_end=a.end,
        reference_end=by_name[ref[0]['sample']]['reference_end'],segments=segments,links=links,
        samples=len(rows),walk_fragments=sum(r['fragments'] for r in stats),
        no_local_walk_samples=missing,source_graph_records=str(Path(a.graph_records).resolve()),
        policy='Original S/L records and node IDs retained; W split at absent nodes; original query coordinates retained; reference is a contiguous prefix starting at zero; terminal reference node retained whole.',
        sample_stats=[by_name[r['sample']] for r in rows])
    (output.parent/'graph_manifest.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='sample_stats'},indent=2),flush=True)

if __name__=='__main__':main()
