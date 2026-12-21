#!/usr/bin/env python3
import argparse
import os
from fractions import Fraction
import csv
import json
import logging
import subprocess
import tempfile
import time
from collections import Counter, defaultdict
from pathlib import Path


def integer(x):
    try:
        return int(x)
    except ValueError:
        base,dot,fraction=x.partition('.')
        if dot and fraction and set(fraction)=={'0'}: return int(base)
        raise ValueError('Nonintegral coordinate: '+x)


def bed_rows(path):
    with open(path) as f:
        for n,line in enumerate(f,1):
            if not line.strip() or line.startswith('#'): continue
            row=line.split()
            if len(row)!=12: raise ValueError(f'{path}:{n}: expected 12 columns')
            s,e=integer(row[1]),integer(row[2])
            if s<0 or e<s: raise ValueError(f'{path}:{n}: invalid BED interval')
            yield n,row,s,e


def union_bp(intervals):
    total = end = 0
    for left, right in sorted(intervals):
        total += max(0, right - max(end, left))
        end = max(end, right)
    return total


def main():
    p=argparse.ArgumentParser(description='Exclude complete (contig, column12 ID) groups when one REF TE meets both configured thresholds for coverage of their union.\nNo strand/name/score restriction. anno.out_n is not a presence filter.\n')
    for name in ('sample','prefix','bed','ref','alsim','out-dir'):
        p.add_argument('--'+name,required=True)
    a=p.parse_args()
    min_bp = int(os.getenv('TE_NONREF_MIN_OVERLAP_BP', '5'))
    coverage = Fraction(os.getenv('TE_NONREF_MIN_COVERAGE', '0.10'))
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(levelname)s %(message)s')
    started=time.monotonic()
    for path in (a.bed,a.ref,a.alsim):
        if not Path(path).is_file(): raise FileNotFoundError(path)
    out=Path(a.out_dir);out.mkdir(parents=True,exist_ok=False)
    refids=defaultdict(set)
    with open(a.ref) as f:
        for n,line in enumerate(f,1):
            if not line.strip() or line.startswith('#'): continue
            row=line.split()
            if len(row)<10: raise ValueError(f'REF BED line {n}: expected >=10 columns')
            refids[f'{row[0]}:{integer(row[1])}-{integer(row[2])}'].add(row[9])
    fragments=defaultdict(list)
    all_groups=set();clean_rows=short_rows=0
    for n,row,s,e in bed_rows(a.bed):
        if not row[0].startswith(a.prefix): raise ValueError('Clean BED has foreign sample: '+row[0])
        fragments[row[0],row[11]].append((s,e))
        all_groups.add((row[0],row[11]));clean_rows+=1;short_rows+=(e-s<=1)
        if clean_rows%500000==0:
            logging.info('Clean rows=%d contig-ID groups=%d elapsed=%.0fs',clean_rows,len(all_groups),time.monotonic()-started)
    lengths = {key: union_bp(parts) for key, parts in fragments.items()}
    del fragments
    intersections = defaultdict(list)
    stats=Counter();links={}
    with tempfile.TemporaryDirectory(prefix='mapped_',dir=out) as td:
        mapped=Path(td)/'mapped.bed'
        size=Path(a.alsim).stat().st_size;processed_bytes=0
        phase_start=last=time.monotonic()
        with open(mapped,'w') as dst,open(a.alsim,'rb') as src:
            for line_no,raw in enumerate(src,1):
                processed_bytes+=len(raw)
                if not raw.strip() or raw.startswith(b'#'): continue
                row=raw.decode().split();stats['alsim_rows']+=1
                if len(row)<9: raise ValueError(f'alsim line {line_no}: expected >=9 columns')
                if row[5] in ('-1','NA','NaN') or 'UNKNOW' in row[7].upper():
                    stats['invalid_or_unknown_mapping_rows']+=1;continue
                ids=refids.get(row[0])
                if not ids:
                    stats['unmatched_reference_segment_keys']+=1;continue
                s,e=integer(row[1]),integer(row[2])
                if s<0 or e<=s:
                    stats['nonpositive_or_invalid_mapping_rows']+=1;continue
                chrom=row[5] if row[5].startswith(a.prefix) else a.prefix+row[5]
                for rid in ids:
                    dst.write(f'{chrom}\t{s}\t{e}\t{rid}\n');stats['mapped_intervals']+=1
                now=time.monotonic()
                if now-last>=30:
                    fraction=processed_bytes/size if size else 0;elapsed=now-phase_start
                    eta=elapsed*(1-fraction)/fraction if fraction else 0
                    logging.info('Map rows=%d bytes=%.1f%% phase_elapsed=%.0fs phase_ETA=%.0fs',stats['alsim_rows'],100*fraction,elapsed,eta)
                    last=now
        logging.info('REF mapping complete: %s',dict(stats))
        if stats['alsim_rows'] and not stats['mapped_intervals']:
            logging.warning('No valid REF anchors: nonref means no detected association, not confirmed absence')
        if stats['mapped_intervals']:
            cmd=['bedtools','intersect','-a',str(Path(a.bed).resolve()),'-b',str(mapped),'-wa','-wb']
            with open(out/'bedtools.stderr.log','w') as err:
                proc=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=err,text=True)
                last=time.monotonic()
                try:
                    for line in proc.stdout:
                        row=line.split()
                        if len(row)!=16: raise ValueError('Expected 16 intersect columns')
                        left = max(integer(row[1]), integer(row[13]))
                        right = min(integer(row[2]), integer(row[14]))
                        stats['intersect_records']+=1
                        if right > left:
                            key = (row[0], row[11], row[15])
                            intersections[key].append((left, right))
                            if key not in links or right-left > links[key][0]:
                                links[key]=(right-left,row[1],row[2],row[13],row[14])
                        now=time.monotonic()
                        if now-last>=30:
                            logging.info('Intersect records=%d REF associations=%d elapsed=%.0fs ETA=unknown',stats['intersect_records'],len(links),now-started)
                            last=now
                    if proc.wait()!=0: raise RuntimeError('bedtools failed; see bedtools.stderr.log')
                finally:
                    proc.stdout.close()
                    if proc.poll() is None: proc.kill();proc.wait()
    for key, parts in intersections.items():
        overlap = union_bp(parts)
        length = lengths[key[:2]]
        if overlap < min_bp or coverage.denominator * overlap < coverage.numerator * length:
            del links[key]
        else:
            links[key] += (overlap, length, f'{overlap / length:.8f}')
    del intersections
    related={(chrom,sid) for chrom,sid,rid in links};keep=all_groups-related
    with open(out/'ref_related_ids.tsv','w',newline='') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['sample','contig','sample_te_id','ref_id','maximum_fragment_overlap_bp',
                    'sample_fragment_start','sample_fragment_end','mapped_start','mapped_end',
                    'overlap_union_bp','sample_union_bp','sample_coverage'])
        for (chrom,sid,rid),evidence in sorted(links.items()):w.writerow([a.sample,chrom,sid,rid,*evidence])
    with open(out/'nonref.ID','w',newline='') as f:
        csv.writer(f,delimiter='\t').writerows(sorted(keep))
    with open(out/'nonref_groups.tsv','w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['sample','contig','sample_te_id','group_unique_ID'])
        for chrom,sid in sorted(keep):w.writerow([a.sample,chrom,sid,f'{a.sample}::{chrom}::{sid}'])
    candidate_rows=excluded_rows=0
    with open(out/'nonref_candidate.bed','w') as dst,open(out/'ref_related.bed','w') as excluded:
        for n,row,s,e in bed_rows(a.bed):
            line='\t'.join(row)+'\n'
            if (row[0],row[11]) in keep:dst.write(line);candidate_rows+=1
            else:excluded.write(line);excluded_rows+=1
    report=dict(sample=a.sample,clean_fragment_rows=clean_rows,clean_contig_ID_groups=len(all_groups),
                reference_related_groups=len(related),nonref_candidate_groups=len(keep),
                nonref_candidate_fragment_rows=candidate_rows,reference_related_fragment_rows=excluded_rows,
                short_clean_fragments_le1bp=short_rows,ref_association_pairs=len(links),
                **dict(stats),elapsed_seconds=round(time.monotonic()-started,2),
                grouping='contig + column12 ID',
                definition=f'one REF ID covers >={min_bp} bp and >={float(coverage):g} of sample TE union (half-open BED)',
                anno_policy='anno.out_n not used as a presence filter',
                id_policy='BED column12 preserved; nonref.ID has contig and ID columns')
    with open(out/'nonref.summary.json','w') as f:json.dump(report,f,indent=2)
    logging.info('DONE %s',report)


if __name__=='__main__':main()
