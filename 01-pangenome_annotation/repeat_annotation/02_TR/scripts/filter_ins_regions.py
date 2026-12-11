"""Exclude masked INS parents and precise source TR overlaps, preserving audits."""

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from ins_region_masks import Regions, reference_mask, sample_overlap, sample_mask_paths

csv.field_size_limit(sys.maxsize)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cohort',choices=['APG','HPRC2'],required=True)
    for name in ('input','prepared','output'):
        parser.add_argument('--'+name,type=Path,required=True)
    args=parser.parse_args()
    ref=Regions(reference_mask(args.cohort))
    args.output.parent.mkdir(parents=True,exist_ok=True)
    counts=Counter()
    parent_map={}
    parent_sample=None
    masks_used={str(ref.path)}
    with TemporaryDirectory(dir=args.output.parent) as directory:
        work=Path(directory)
        with args.input.open() as source, (work/'retained.tsv').open('w') as retained, (work/'audit.tsv').open('w') as audit:
            reader=csv.DictReader(source,delimiter='\t')
            fields=reader.fieldnames
            if not fields:
                raise ValueError('Input table lacks header')
            writer=csv.DictWriter(retained,fieldnames=fields,delimiter='\t')
            writer.writeheader()
            aw=csv.DictWriter(audit,fieldnames=['record_id','sample','action','reason','removed_parent_INS_ids'],delimiter='\t')
            aw.writeheader()
            for row in reader:
                counts['input_hits']+=1
                parents=[p for p in row['ins_ids'].split(',') if p]
                if not parents:
                    raise ValueError('Missing reference insertion provenance for '+row['record_id'])
                excluded=[]
                for parent in parents:
                    _,cohort,chrom,position=parent.split('::')
                    if cohort!=args.cohort:
                        raise ValueError('Parent cohort mismatch')
                    if ref.contains_point(chrom,int(position)):
                        excluded.append(parent)
                reason=''
                if len(excluded)==len(parents):
                    reason='reference_sat_refine_anchor'
                else:
                    if row.get('node_segments'):
                        segments=json.loads(row['node_segments'])
                        chroms={segment[1] for segment in segments}
                    else:
                        region=Path(row['bed']).stem.removeprefix(row['sample']+'_').split('@')
                        if len(region)!=5:
                            raise ValueError('Cannot recover source contig from older input')
                        chroms={region[2]}
                    if len(chroms)!=1:
                        raise ValueError('Ambiguous source contig')
                    reason=sample_overlap(args.cohort,row['sample'],next(iter(chroms)),int(row['source_start']),int(row['source_end']))
                    masks_used.update(map(str,sample_mask_paths(args.cohort,row['sample'])))
                if reason:
                    counts['excluded_'+reason]+=1
                    aw.writerow(dict(record_id=row['record_id'],sample=row['sample'],action='excluded',reason=reason,removed_parent_INS_ids=','.join(excluded)))
                    continue
                if excluded:
                    if parent_sample!=row['sample']:
                        with (args.prepared/'records'/(row['sample']+'.tsv')).open() as stream:
                            parent_map={r['record_id']:r['ins_id'] for r in csv.DictReader(stream,delimiter='\t')}
                        parent_sample=row['sample']
                    remaining=set(parents)-set(excluded)
                    row['ins_ids']=','.join(sorted(remaining))
                    ids=row['original_record_ids'].split(',')
                    if any(identity not in parent_map for identity in ids):
                        raise ValueError('Original provenance record missing')
                    row['original_record_ids']=','.join(identity for identity in ids if parent_map[identity] in remaining)
                    if not row['original_record_ids']:
                        raise ValueError('Retained hit lost all unmasked original provenance')
                    counts['retained_with_masked_parents_removed']+=1
                    aw.writerow(dict(record_id=row['record_id'],sample=row['sample'],action='retained',reason='removed_masked_parent_provenance',removed_parent_INS_ids=','.join(excluded)))
                writer.writerow(row)
                counts['retained_hits']+=1
        (work/'retained.tsv').replace(args.output)
        (work/'audit.tsv').replace(args.output.with_suffix('.audit.tsv'))
    provenance=[dict(path=p,bytes=Path(p).stat().st_size,mtime_ns=Path(p).stat().st_mtime_ns) for p in sorted(masks_used)]
    summary=dict(cohort=args.cohort,counts=dict(counts),mask_files=provenance,
        rule='Exclude reference INS anchor in sat.refine, or any positive source TR overlap with acrocentric/satellite masks; no clipping.')
    args.output.with_suffix('.summary.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps(dict(cohort=args.cohort,counts=dict(counts))),flush=True)


if __name__=='__main__':
    main()
