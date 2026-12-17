"""Node-supported initial regions; unrelated paths remain distinct."""
from collections import defaultdict
from bisect import bisect_left, bisect_right

def select_call(hits):
    """Use the maximum CN only within one mutually overlapping target.

    Entries are (contig, BED start, BED end, CN, payload). Disjoint hits
    cannot resolve each other by copy number alone.
    """
    if not hits or len({h[0] for h in hits}) != 1:
        return None
    if max(h[1] for h in hits) >= min(h[2] for h in hits):
        return None
    return min(hits, key=lambda h: (-float(h[3]), h[1], h[2]))[4]


# Distances and node labels follow source coordinates, even on reverse paths.
ANCHOR_FIELDS = ('anchor_mode','source_left_node','source_right_node',
                 'left_distance_bp','right_distance_bp')
DIRECT = ('direct','.','.','.','.')


class SharedIndex:
    """Shared nodes intersecting the source TR on one path."""
    def __init__(self, records):
        self.groups = []
        groups = defaultdict(list)
        for r in records:
            groups[r[3],r[6]].append(r)
        for group in groups.values():
            group.sort(key=lambda r:r[1])
            # A unique source graph node has one non-overlapping interval.
            self.groups.append((group,[r[1] for r in group],[r[2] for r in group]))

    def overlapping(self, start, end):
        for group, starts, ends in self.groups:
            i = bisect_right(ends,start)
            j = bisect_left(starts,end)
            yield from group[i:j]


def node_regions(records, start, end, *, max_gap=100000, details=False):
    """Project only bases shared inside the half-open source TR interval."""
    groups = defaultdict(list)
    for r in set(records):
        if r[1] < end and r[2] > start:
            groups[r[3], r[6]].append(r)
    windows = set()
    for (chrom, forward), records in groups.items():
        clusters = []
        for r in sorted(records, key=lambda a: (a[4], a[5], a[1], a[0])):
            if clusters:
                prev = clusters[-1][-1]
                ordered = r[1] > prev[1] if forward else r[1] < prev[1]
            if not clusters or not ordered or r[4] - prev[5] > max_gap:
                clusters.append([])
            clusters[-1].append(r)
        for group in clusters:
            spans = []
            for node, a, b, _, lo, hi, _ in group:
                cut_l, cut_r = max(0, start-a), max(0, b-end)
                if not forward:
                    cut_l, cut_r = cut_r, cut_l
                if lo + cut_l < hi - cut_r:
                    spans.append((lo + cut_l, hi - cut_r, node))
            if not spans:
                continue
            lo = min(x for x, _, _ in spans)
            hi = max(y for _, y, _ in spans)
            ln, rn = spans[0][2], spans[-1][2]
            left, right = (ln, rn) if forward else (rn, ln)
            extra = (("internal", left, right, ".", "."),) if details else ()
            windows.add((chrom, lo, hi, ln, rn, lo, hi) + extra)
    return sorted(windows)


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
    windows=node_regions(records,locus['start'],locus['end'],details=True)
    for w in windows:audit.append(dict(locus_id=locus['id'],status='node_union_candidate',window=w[:7],anchors=dict(zip(ANCHOR_FIELDS,w[7])),core_start=w[5],core_end=w[6]))
    return windows, 'anchored' if windows else 'no_internal_anchor', audit
