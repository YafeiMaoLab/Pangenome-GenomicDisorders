#!/usr/bin/env python3
import argparse, collections, json
from pathlib import Path
p=argparse.ArgumentParser(); p.add_argument('--gfa',type=Path,required=True); p.add_argument('--paths',type=Path,required=True); p.add_argument('--out',type=Path,required=True); p.add_argument('--threshold',type=int,default=6); a=p.parse_args()
counts=collections.Counter()
with a.paths.open() as f:
    for line in f:
        steps=line.rstrip('\n').split('\t')[2].split(',')
        for x,y in zip(steps,steps[1:]): counts[tuple(sorted((x[:-1],y[:-1])))]+=1
stats=collections.Counter(); observed=set(); removed=set()
with a.gfa.open() as source, a.out.open('w') as out:
    for line in source:
        if line.startswith('L\t'):
            x=line.rstrip('\n').split('\t'); edge=tuple(sorted((x[1],x[3])))
            observed.add(edge)
            if counts[edge] <= a.threshold:
                stats['links_removed']+=1; removed.add(edge); continue
            stats['links_retained']+=1
        if line.startswith(('S\t','L\t')): out.write(line)
stats['path_edge_pairs_absent_from_input']=len(set(counts)-observed)
stats['observed_path_edge_pairs_removed']=len(set(counts)&removed)
stats['path_edge_traversals_removed']=sum(counts[e] for e in removed)
(a.out.parent/'graph_filter_stats.json').write_text(json.dumps(stats,indent=2)+'\n')
print(json.dumps(stats),flush=True)
