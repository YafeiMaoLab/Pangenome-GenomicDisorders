"""Node-supported initial regions; unrelated paths remain distinct."""
from collections import defaultdict

def merge_windows(windows):
    groups=defaultdict(list)
    for w in windows:groups[w[0]].append(w)
    out=[]
    for chrom,rows in groups.items():
        current=None
        for w in sorted(rows,key=lambda w:(w[1],w[2],str(w[3:]))):
            if current and w[1]<=current[2]:
                current=(chrom,current[1],max(current[2],w[2]),current[3],w[4])
            else:
                if current:out.append(current)
                current=w
        if current:out.append(current)
    return out

def node_regions(records,start,end,budget,max_gap=100000):
    # records: node, source_start/end, target_contig,start/end, same_direction.
    # Keep ALL internal support; outer support starts at the nearest available
    # node on each side in the target, within the source-side search budget.
    groups=defaultdict(list)
    for r in set(records):groups[r[3],r[6]].append(r)
    windows_by_direction=defaultdict(list)
    for (chrom,forward),rows in groups.items():
        inside=[r for r in rows if r[1]<end and r[2]>start]
        left=[r for r in rows if start-budget<=r[2]<=start]
        right=[r for r in rows if end<=r[1]<=end+budget]
        chosen=inside[:]
        if left:
            distance=min(start-r[2] for r in left);chosen.extend(r for r in left if start-r[2]==distance)
        if right:
            distance=min(r[1]-end for r in right);chosen.extend(r for r in right if r[1]-end==distance)
        # Without interior support, require both sides.
        if not inside and not(left and right):continue
        # Split distant occurrences. A repeated/inverted source order within a
        # cluster is not silently collapsed into a spurious interval.
        clusters=[];cluster_end=None
        inside_set=set(inside);left_set=set(left);right_set=set(right)
        for r in sorted(set(chosen),key=lambda r:(r[4],r[5],r[1],r[0])):
            if cluster_end is None or r[4]-cluster_end>max_gap:
                clusters.append([]);cluster_end=r[5]
            else:cluster_end=max(cluster_end,r[5])
            clusters[-1].append(r)
        for cluster in clusters:
            ci=[r for r in cluster if r in inside_set]
            if not ci and not(any(r in left_set for r in cluster) and any(r in right_set for r in cluster)):continue
            ordered=sorted(cluster,key=lambda r:(r[4],r[5],r[1]))
            src=[r[1] for r in ordered]
            if any((b<a if forward else b>a) for a,b in zip(src,src[1:])):continue
            lo=min(r[4] for r in cluster);hi=max(r[5] for r in cluster)
            windows_by_direction[forward].append((chrom,lo,hi,ordered[0][0],ordered[-1][0]))
    return [w for rows in windows_by_direction.values() for w in merge_windows(rows)]

def ins_region(locus,source,paths):
    records=[];audit=[]
    for path,target in paths.items():
        for node,hits in source.items():
            # A source node occurring more than once cannot assign a unique
            # source phase. Target repeats are retained as separate hits.
            if len(hits)!=1:continue
            a=next(iter(hits))
            for b in target.get(node,()):
                if a[3]-a[2]!=b[3]-b[2]:raise ValueError('Shared node length differs')
                records.append((node,a[2],a[3],b[1],b[2],b[3],a[4]==b[4]))
    windows=node_regions(records,locus['start'],locus['end'],locus['budget'])
    for w in windows:audit.append(dict(locus_id=locus['id'],status='node_union_candidate',window=w,internal_shared_bp=0))
    if len(windows)==1:return windows[0],'anchored',audit
    return None,'ambiguous_paths' if windows else 'no_paired_anchors',audit
