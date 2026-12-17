"""Recount a complete localized INS catalog for one target sample.

Source node/anchor evidence is embedded in the catalog. Each candidate target BED
is read once for the union of required nodes across all loci and source paths.
"""

import argparse
import csv
import json
import math
import time
import faulthandler
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

import pysam

from ins_node_alignment import read_nodes
from recount_ins_nodes import NodeIndex, table
from anchor_union_region import ANCHOR_FIELDS, DIRECT, ins_region as resolve_paths
from recount_other_reference import count_windows, confirmed_zero
from ins_region_masks import sample_overlap
from iteration_limit_policy import iteration_limit_info, limit_status
from tr_window_limit import exceeds_limit

NODE_LOCATION_VERSION="internal_only_v1"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('catalog','targets','fasta','legacy','output'):
        parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--sample',required=True)
    parser.add_argument('--locate-only',action='store_true')
    parser.add_argument('--reuse-calls',type=Path)
    parser.add_argument('--locus-ids',type=Path)
    parser.add_argument('--exclude-masked-regions',action='store_true')
    parser.add_argument('--fast-overlap',action='store_true')
    parser.add_argument('--fast-distance',action='store_true')
    parser.add_argument('--cache-distances',action='store_true')
    parser.add_argument('--iterative-motif',action='store_true')
    parser.add_argument('--node-cache-dir',type=Path)
    parser.add_argument('--checkpoint-dir',type=Path)
    parser.add_argument('--batch-size',type=int,default=100)
    parser.add_argument('--cache-window-alignments',action='store_true')
    parser.add_argument('--scratch-dir',type=Path)
    parser.add_argument('--deduplicate-windows',action='store_true')
    args=parser.parse_args()
    if args.batch_size < 1:
        parser.error('--batch-size must be positive')
    clock=time.monotonic()
    def progress(stage, **details):
        print(json.dumps(dict(stage=stage,elapsed_seconds=round(time.monotonic()-clock,2),**details)),flush=True)
    # Capture actual fatal signals; avoid a background timed stack dumper.
    faulthandler.enable()
    progress('loading_catalog',node_location_version=NODE_LOCATION_VERSION)
    loci=table(args.catalog)
    progress('catalog_loaded',loci=len(loci))
    if args.locus_ids:
        selected=set(args.locus_ids.read_text().split());loci=[l for l in loci if l['locus_id'] in selected]
    all_loci=loci[:]
    reused={}
    if args.reuse_calls:
        reused={r['locus_id']:r for r in table(args.reuse_calls) if r['status']=='called'}
        allowed_ids={l['locus_id'] for l in loci}
        reused={k:v for k,v in reused.items() if k in allowed_ids}
        loci=[l for l in loci if l['locus_id'] not in reused]
    progress('reuse_filter_done',pending_loci=len(loci),reused_called=len(reused))
    candidates=table(args.targets)
    if any(r['sample']!=args.sample for r in candidates):
        raise ValueError('Candidate file includes another sample')
    resolved_paths={}
    def resolved(path):
        key=str(path)
        if key not in resolved_paths:resolved_paths[key]=Path(key).resolve()
        return resolved_paths[key]
    by_source=defaultdict(set)
    for row in candidates:
        by_source[str(resolved(row['source_bed']))].add(resolved(row['bed']))
    progress('candidate_paths_grouped',source_paths=len(by_source),resolved_paths=len(resolved_paths))
    sources={}
    wanted_by_path=defaultdict(set)
    for locus in loci:
        if not locus.get('source_anchor_nodes'):
            raise ValueError('Catalog lacks serialized source anchor evidence')
        if str(resolved(locus['source_bed'])) not in by_source and locus['source_sample']!=args.sample:
            locus.pop('source_anchor_nodes')
            continue
        source={n:((tuple(hits[0]),) if len(hits)==1 else {tuple(h) for h in hits}) for n,hits in json.loads(locus['source_anchor_nodes']).items()}
        # The node-union locator only reads this mapping; it needs neither
        # NodeIndex sorting nor the old boundary-only candidate index.
        sources[locus['locus_id']]=source
        needed=set(source)
        needed.update(locus['nodes'].split(','))
        for path in by_source[str(resolved(locus['source_bed']))]:
            wanted_by_path[path].update(needed)
        # Serialized evidence remains in the catalog, not duplicated in RAM.
        locus.pop('source_anchor_nodes')
    source=None
    progress('source_nodes_prepared',source_loci=len(sources),candidate_BEDs=len(wanted_by_path))
    if args.node_cache_dir:
        from ins_cn_experiments import indexed_nodes
        paths={path:indexed_nodes(path,wanted_by_path[path],args.node_cache_dir) for path in sorted(wanted_by_path)}
    else:
        paths={path:read_nodes(path,wanted_by_path[path]) for path in sorted(wanted_by_path)}
    wanted_by_path.clear()
    progress('nodes_loaded',loci=len(loci),candidate_BEDs=len(paths))
    if any(h[0]!=args.sample for index in paths.values() for hits in index.values() for h in hits):
        raise ValueError('Target BED sample differs from target sample')
    args.output.parent.mkdir(parents=True,exist_ok=True)
    if args.scratch_dir:
        args.scratch_dir.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=args.scratch_dir or args.output.parent) as directory:
        work=Path(directory)
        rows,starts,ends,mapped=[],{},{},{}
        preliminary=dict(reused)
        with pysam.FastaFile(str(args.fasta)) as fasta:
            aliases=defaultdict(list)
            for contig in fasta.references:
                aliases[contig.rsplit('#',1)[-1]].append(contig)
        with (work/'paths.jsonl').open('w') as audit:
            for locus in loci:
                uid=locus['locus_id']
                result=dict(locus_id=uid,sample=args.sample,unified_motif=locus['motif'],CN='.',raw_CN='.')
                relevant=by_source[str(resolved(locus['source_bed']))]
                if not relevant and locus['source_sample']!=args.sample:
                    result['status']='no_pair_candidate'
                    preliminary[uid]=result
                    continue
                spec=dict(id=uid,start=int(locus['source_start']),end=int(locus['source_end']),
                          nodes=set(locus['nodes'].split(',')))
                if locus['source_sample']==args.sample:
                    contigs={h[1] for hits in sources[uid].values() for h in hits if h[0]==args.sample}
                    if len(contigs)!=1:raise ValueError('Ambiguous source contig')
                    windows=[(next(iter(contigs)),spec['start'],spec['end'],'source_coordinate','source_coordinate',spec['start'],spec['end'],DIRECT)]
                    status,evidence='anchored',[]
                else:
                    windows,status,evidence=resolve_paths(spec,sources[uid],{p:paths[p] for p in sorted(relevant)})
                for item in evidence:
                    audit.write(json.dumps(item)+'\n')
                result.update(status=status)
                for window in windows:
                    chrom,lo,hi,left,right,core_lo,core_hi,info=window
                    result.update(zip(ANCHOR_FIELDS,info))
                    if exceeds_limit(lo,hi):
                        result.update(status='window_exceeds_limit',sample_contig=chrom,window_start=lo,window_end=hi,left_node=left,right_node=right)
                        preliminary[uid]=result
                        continue
                    if args.exclude_masked_regions:
                        masked=sample_overlap(args.sample,chrom,lo,hi)
                        if masked:
                            result.update(status='masked_target_'+masked,sample_contig=chrom,
                                          window_start=lo,window_end=hi,left_node=left,right_node=right)
                            preliminary[uid]=result
                            continue
                    if len(aliases[chrom])!=1:
                        raise ValueError('Unknown or ambiguous contig '+chrom)
                    index=len(rows)
                    rows.append({0:uid,'1':uid,'2':0,'3':0,'5':locus['motif'],
                                 '12':'window','13':'window','chr':aliases[chrom][0],'corres_path':index,'core':(core_lo,core_hi)})
                    starts[index],ends[index]={'window':lo},{'window':hi}
                    mapped[index]=(uid,window,spec,locus)
                    result.update(sample_contig=chrom,window_start=lo,window_end=hi,left_node=left,right_node=right)
                preliminary[uid]=result
        progress('counting_CN',windows=len(rows),max_window_bp=max((ends[i]['window']-starts[i]['window'] for i in starts),default=0))
        if args.locate_only:
            args.output.write_text(json.dumps(dict(calls=preliminary,reused_called=len(reused),counting_windows=len(rows)),sort_keys=True))
            progress('location_only_complete',windows=len(rows))
            return
        options=dict(fast_overlap=args.fast_overlap,fast_distance=args.fast_distance,cache_distances=args.cache_distances,iterative_motif=args.iterative_motif,cache_window_alignments=args.cache_window_alignments)
        if args.deduplicate_windows:
            from ins_cn_experiments import deduplicated_count
            calls,metadata=deduplicated_count(count_windows,rows,starts,ends,args.fasta,args.legacy,work/'calls.END',args.sample,args.checkpoint_dir,args.batch_size,**options)
        elif args.checkpoint_dir:
            from ins_cn_experiments import batched_count
            calls,metadata=batched_count(count_windows,rows,starts,ends,args.fasta,args.legacy,work/'calls.END',args.sample,args.checkpoint_dir,args.batch_size,**options)
        else:
            calls,metadata=count_windows(rows,starts,ends,args.fasta,args.legacy,work/'calls.END',args.sample,**options)
        progress('CN_counted')
        if len(calls)!=len(rows) or len(metadata)!=len(rows):
            raise ValueError('Counter row mismatch')
        iteration_audit={}
        valid=defaultdict(list)
        zeros=defaultdict(list)
        blocked={uid for uid,r in preliminary.items() if r['status'].startswith(('masked_', 'window_exceeds'))}
        for index,(uid,window,spec,locus) in mapped.items():
            iteration_audit.pop(uid,None)
            call,meta=calls[index],metadata[index]
            if meta[0]!=index:
                raise ValueError('Counter order mismatch')
            chrom,lo,hi,left,right,_,_,info=window
            preliminary[uid].update(zip(ANCHOR_FIELDS,info))
            matched=float(call[2])>0
            overlaps=matched and int(call[5])<=hi and int(call[6])>lo
            status='called' if overlaps else ('outside_initial_window_review' if matched else 'no_call_legacy')
            if matched and args.exclude_masked_regions:
                masked=sample_overlap(args.sample,chrom,max(0,int(call[5])-1),int(call[6]))
                if masked:
                    status='masked_target_match_'+masked
                    overlaps=False
            iteration_info=iteration_limit_info(call[-1] if isinstance(call[-1],dict) else {},call[2])
            if iteration_info.get('hit_limit') or iteration_info.get('expanded_window_limit'):
                iteration_audit[uid]=iteration_info
                if iteration_info['invalidates_CN'] and not status.startswith('masked_'):
                    status=limit_status(iteration_info);overlaps=False
            supported=set()
            if matched:
                for path in by_source[str(resolved(locus['source_bed']))]:
                    for node in spec['nodes']:
                        if any(h[1]==chrom and h[2]<int(call[6]) and h[3]>int(call[5]) for h in paths[path].get(node,())):
                            supported.add(node)
            preliminary[uid].update(sample_contig=chrom,window_start=lo,window_end=hi,
                left_node=left,right_node=right,status=status,CN=call[2] if overlaps else '.',raw_CN=call[2],
                legacy_called_start=call[5],legacy_called_end=call[6],forward_CN=meta[1],reverse_CN=meta[2],
                matched_source_TR_nodes=','.join(sorted(supported)))
            if confirmed_zero(call, meta[1], meta[2]):
                row = preliminary[uid].copy()
                row.update(status='confirmed_absent', CN=0, legacy_called_start='', legacy_called_end='')
                zeros[uid].append((chrom,lo,hi,0,row))
            else:
                blocked.add(uid)
            if overlaps:
                valid[uid].append((chrom,int(call[5])-1,int(call[6]),call[2],
                                   (preliminary[uid].copy(),iteration_audit.get(uid))))
        from anchor_union_region import select_call
        for uid in zeros.keys() - blocked:
            winner = select_call(zeros[uid])
            if winner is None:
                preliminary[uid].update(status='ambiguous_paths', CN='.')
            else:
                preliminary[uid] = winner
        for uid,hits in valid.items():
            winner=select_call(hits)
            iteration_audit.pop(uid,None)
            if winner is None:
                previous=preliminary[uid]
                preliminary[uid]={k:previous[k] for k in ('locus_id','sample','unified_motif')}
                preliminary[uid].update(status='ambiguous_paths',CN='.',raw_CN='.')
            else:
                preliminary[uid],info=winner
                if info: iteration_audit[uid]=info
        args.output.with_suffix('.iterations.json').write_text(json.dumps(iteration_audit))
        fields=['locus_id','sample','unified_motif','status','CN','raw_CN',*ANCHOR_FIELDS,
                'sample_contig','window_start','window_end','left_node','right_node',
                'legacy_called_start','legacy_called_end','forward_CN','reverse_CN','matched_source_TR_nodes']
        with (work/'result.tsv').open('w') as stream:
            writer=csv.DictWriter(stream,fieldnames=fields,delimiter='\t')
            writer.writeheader()
            writer.writerows(preliminary[l['locus_id']] for l in all_loci)
        # Scratch may be on another filesystem; stage locally then rename.
        import shutil
        for source,target in [(work/'result.tsv',args.output),(work/'paths.jsonl',args.output.with_suffix('.paths.jsonl'))]:
            temporary=target.with_name(target.name+'.writing')
            shutil.copyfile(source,temporary)
            temporary.replace(target)
        args.output.with_suffix('.summary.json').write_text(json.dumps(dict(sample=args.sample,
            loci=len(all_loci),reused_called=len(reused),candidate_BEDs_read=len(paths),status_counts=dict(Counter(r['status'] for r in preliminary.values()))),indent=2))
    progress('complete')


if __name__=='__main__':
    main()
