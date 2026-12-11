#!/usr/bin/env python3
"""Deduplicate path records, compare within first-node groups, merge components."""
import argparse, csv, collections, concurrent.futures, itertools, json, multiprocessing, re
from pathlib import Path
import sys
csv.field_size_limit(sys.maxsize)

NODE = re.compile(r'^(\d+)[+-]$')

def init_worker(records, lengths, limit):
    global RECORDS, LENGTHS, LIMIT
    RECORDS, LENGTHS, LIMIT = records, lengths, limit

def compare_batch(batch):
    edges = []
    for i,j in batch:
        a,b = RECORDS[i], RECORDS[j]
        common = a[1] & b[1]
        union_length = sum(LENGTHS[n] * max(a[2][n], b[2][n]) for n in a[1] | b[1])
        shared_length = sum(LENGTHS[n] * min(a[2][n], b[2][n]) for n in common)
        if not union_length or shared_length / union_length <= .97:
            continue
        def longest_unique(path, other):
            current = 0
            for n in path:
                if n not in other:
                    current += LENGTHS[n]
                    if current >= LIMIT: return True
                else: current = 0
            return False
        if not longest_unique(a[0], b[1]) and not longest_unique(b[0], a[1]):
            edges.append((i,j))
    return edges

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--paths',type=Path,required=True)
    p.add_argument('--gfa',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--threads',type=int,default=5)
    p.add_argument('--limit',type=int,default=1000)
    p.add_argument('--dup', action='store_true')
    args=p.parse_args()
    lengths={}
    with args.gfa.open() as f:
        for line in f:
            if line.startswith('S\t'):
                c=line.rstrip('\n').split('\t'); lengths[c[1]]=len(c[2])
    with args.paths.open() as f:
        rows=list(csv.reader(f,delimiter='\t'))
    if any(len(r)<8 or not r[2] for r in rows): raise ValueError('Malformed or empty path record')
    names=[r[1] for r in rows]
    if len(set(names)) != len(names): raise ValueError('Duplicate path record IDs')
    by_path={}
    for row in rows: by_path.setdefault(row[2],[]).append(row)
    unique=list(by_path.values()); records=[]; groups=collections.defaultdict(list)
    for idx, members in enumerate(unique):
        steps=members[0][2].split(','); parsed=[NODE.fullmatch(s) for s in steps]
        if not all(parsed): raise ValueError('Invalid node in '+members[0][1])
        nodes=[m.group(1) for m in parsed]
        if set(nodes)-lengths.keys(): raise ValueError('Unknown node')
        counts=collections.Counter(nodes)
        features=[n for n in nodes if not args.dup or counts[n]==1]
        records.append((features,set(features),collections.Counter(features)))
        groups[nodes[0]].append(idx)
    parent=list(range(len(unique)))
    def find(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]]; i=parent[i]
        return i
    def join(i,j):
        a,b=find(i),find(j)
        if a!=b: parent[max(a,b)]=min(a,b)
    def batches():
        batch=[]
        for ids in groups.values():
            for pair in itertools.combinations(ids,2):
                batch.append(pair)
                if len(batch)>=512:
                    yield batch; batch=[]
        if batch: yield batch
    total=sum(len(g)*(len(g)-1)//2 for g in groups.values())
    print(f'input={len(rows)} unique={len(unique)} pairs={total}',flush=True)
    completed=0
    ctx=multiprocessing.get_context('fork')
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.threads,mp_context=ctx,initializer=init_worker,initargs=(records,lengths,args.limit)) as pool:
        for edges in pool.map(compare_batch,batches(),chunksize=1):
            for i,j in edges: join(i,j)
            completed+=1
            if completed%100==0: print(f'completed_batches={completed}',flush=True)
    components=collections.defaultdict(list)
    for i in range(len(unique)): components[find(i)].append(i)
    args.out.mkdir(parents=True,exist_ok=True)
    with (args.out/'representatives.tsv').open('w') as f, (args.out/'pair.tsv').open('w') as pair, (args.out/'mapping.tsv').open('w') as mapping:
        fw=csv.writer(f,delimiter='\t',lineterminator='\n'); pw=csv.writer(pair,delimiter='\t',lineterminator='\n'); mw=csv.writer(mapping,delimiter='\t',lineterminator='\n')
        mw.writerow(['representative','original_record','original_path','kind','start','end'])
        for indices in components.values():
            representative=unique[indices[0]][0]; fw.writerow(representative[:6])
            for i in indices:
                for row in unique[i]:
                    pw.writerow([0,0,representative[1],row[1]])
                    original=row[9] if len(row)>9 and row[9]!='*' else row[1]
                    parts=row[1].rsplit('@',2)
                    start,end=(parts[-2],parts[-1]) if len(row)>9 and row[8]=='dup' and len(parts)==3 else ('','')
                    mw.writerow([representative[1],row[1],original,row[8] if len(row)>8 else 'syn',start,end])
    (args.out/'cluster_stats.json').write_text(json.dumps({'input_records':len(rows),'unique_paths':len(unique),'pairs_compared':total,'representatives':len(components)},indent=2)+'\n')
    print(f'representatives={len(components)}',flush=True)
if __name__=='__main__': main()
