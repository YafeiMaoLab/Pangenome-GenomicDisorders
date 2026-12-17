"""Region masks used to exclude acrocentric and satellite/cen INS evidence."""

from bisect import bisect_right
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import json
import os


class Regions:
    def __init__(self, path):
        self.path=Path(path)
        intervals=defaultdict(list)
        with self.path.open() as stream:
            for line in stream:
                if not line.strip() or line.startswith('#'):
                    continue
                chrom,start,end=line.split()[:3]
                start,end=int(float(start)),int(float(end))
                if start<0 or end<=start:
                    raise ValueError('Invalid mask interval in '+str(path))
                intervals[chrom.rsplit('#',1)[-1]].append((start,end))
        self.index={}
        for chrom,rows in intervals.items():
            merged=[]
            for start,end in sorted(rows):
                if merged and start<=merged[-1][1]:
                    merged[-1]=(merged[-1][0],max(end,merged[-1][1]))
                else:
                    merged.append((start,end))
            self.index[chrom]=([s for s,_ in merged],[e for _,e in merged])

    def overlaps(self, chrom, start, end):
        starts,ends=self.index.get(chrom.rsplit('#',1)[-1],([],[]))
        i=bisect_right(ends,start)
        return i<len(starts) and starts[i]<end

    def contains_point(self, chrom, position):
        starts,ends=self.index.get(chrom.rsplit('#',1)[-1],([],[]))
        i=bisect_right(starts,position)-1
        return i>=0 and position<ends[i]


def reference_mask():
    if os.environ.get('PANVNTR_REFERENCE_MASK'):
        return Path(os.environ['PANVNTR_REFERENCE_MASK']).resolve()
    # Historical dataset paths, disabled.
    # project: APG_v1 or HPRC_v2
    # return Path('/home/jmhan/project')/project/'run_decom/data/REF_data/chm13v2.0.refine.sat.bed'
    return Path(os.devnull)


@lru_cache(maxsize=1)
def configured_masks(path):
    with path.open() as f:
        return json.load(f)


def sample_mask_paths(sample):
    if os.environ.get("PANVNTR_SAMPLE_MASKS"):
        path = Path(os.environ["PANVNTR_SAMPLE_MASKS"]).resolve()
        acro, cen = configured_masks(path)[sample]
        return path.parent / acro, path.parent / cen
    # Historical dataset paths, disabled.
    # root=Path('/data/3/users/jmhan/SD_bed_mapping_tools')
    # acro=root/'acrocentric_nodes_and_chrY_regions_20261113'/'<APG or HPRC>'/'results/samples'/sample/'A.acrocentric_nodes.bed'
    # sat=root/'<sat_nodes_and_chrY_regions_20261110 or HPRC_sat_nodes_and_chrY_regions_20261111>'/'results/samples'/sample/'A.satellite_nodes.bed'
    # return acro,sat
    return Path(os.devnull), Path(os.devnull)


@lru_cache(maxsize=2)
def sample_masks(sample):
    return tuple(Regions(p) for p in sample_mask_paths(sample))


def sample_overlap(sample,chrom,start,end):
    acro,sat=sample_masks(sample)
    if acro.overlaps(chrom,start,end):
        return 'acrocentric'
    if sat.overlaps(chrom,start,end):
        return 'satellite_cen'
    return ''
