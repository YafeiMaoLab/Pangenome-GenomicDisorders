#!/usr/bin/env python3
import argparse
import csv
import logging
import shutil
import subprocess
import time
from collections import defaultdict
from pathlib import Path


def integer(s):
    try:
        return int(s)
    except ValueError:
        base, dot, fraction = s.partition('.')
        if dot and fraction and set(fraction) == {'0'}:
            return int(base)
        raise ValueError('Invalid coordinate: ' + s)


def key(chrom, start, end):
    return f'{chrom}:{integer(start)}-{integer(end)}'


def pair_key(value):
    fields=value.strip().split('@')
    if len(fields)>=3:
        chroms=[x for x in fields[:-2] if '#' in x]
        if len(chroms)==1:
            return key(chroms[0],fields[-2],fields[-1])
    chrom,sep,coords=value.strip().rpartition(':')
    if sep:
        start,end=coords.split('-',1)
        return key(chrom,start,end)
    raise ValueError('Unrecognized region: '+value)


def main():
    p=argparse.ArgumentParser(description='Step 2: filter one target iter, backfill retained nonref, run feature and ALL links.\nRequires the accompanying nonref_feature_all.r, R packages and bedtools.\nNo database. Each target uses the SAME deduplicated source nonref catalogue.\n')
    p.add_argument('--source-bed',required=True,help='Step1 nonref.representatives.bed (namespaced IDs)')
    p.add_argument('--pair',required=True,help='Step1 pair.for_representatives.csv')
    p.add_argument('--iter',required=True,dest='iter_file',help='Original target 8-column iter')
    p.add_argument('--target-bed',required=True,help='Target RM_TE_clean.bed')
    p.add_argument('--target-nonref',required=True,help='Target ORIGINAL nonref_candidate.bed')
    p.add_argument('--target-sample',required=True)
    p.add_argument('--out-dir',required=True)
    p.add_argument('--r-script',default=str(Path(__file__).with_name('nonref_feature_all.r')))
    p.add_argument('--prepare-only',action='store_true',help='Stop after filtering/backfill; R is a separate Snakemake job')
    a=p.parse_args()
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(levelname)s %(message)s')
    start_job=time.monotonic()
    for path in (a.source_bed,a.pair,a.iter_file,a.target_bed,a.target_nonref,a.r_script):
        if not Path(path).is_file(): raise FileNotFoundError(path)
    for program in (() if a.prepare_only else ('Rscript','bedtools')):
        if not shutil.which(program): raise ValueError(program+' is required')
    out=Path(a.out_dir).resolve()
    out.mkdir(parents=True,exist_ok=False)
    regions=set()
    identities={}
    source=Path(a.source_bed).resolve()
    with open(source) as f, open(out/'source.check.tsv','w',newline='') as dst:
        writer=csv.writer(dst,delimiter='\t')
        writer.writerow(['chr','start','end','in_raw_path'])
        for n,line in enumerate(f,1):
            if not line.strip() or line.startswith('#'): continue
            fields=line.split()
            if len(fields)!=12: raise ValueError(f'Source BED line {n}: expected 12 columns')
            parts=fields[11].split('::')
            if len(parts)!=3 or not all(parts) or parts[1]!=fields[0]:
                raise ValueError('Catalogue ID must be sample::contig::ID, matching column 1')
            identities[fields[11]]=tuple(parts)
            region=key(*fields[:3])
            if region not in regions:
                regions.add(region)
                writer.writerow([fields[0],integer(fields[1]),integer(fields[2]),'YES'])
    parents=defaultdict(set)
    representatives=set()
    with open(a.pair,encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f)
        if not {'Representative','Redundant_Node'}.issubset(reader.fieldnames or []):
            raise ValueError('Invalid pair CSV header')
        for row in reader:
            redundant=pair_key(row['Redundant_Node'])
            if redundant in regions:
                representative=pair_key(row['Representative'])
                parents[redundant].add(representative)
                representatives.add(representative)
    logging.info('Source TE IDs=%d regions=%d related representatives=%d',
                 len(identities),len(regions),len(representatives))
    direct=set()
    rep_rows=defaultdict(list)
    filtered=out/'target.filtered.iter.END'
    expanded=out/'target.backfilled.iter.END'
    count=kept=0
    total_bytes=Path(a.iter_file).stat().st_size
    read_bytes=0
    phase_start=last=time.monotonic()
    with open(a.iter_file,'rb') as src,open(filtered,'wb') as dst:
        for raw in src:
            read_bytes+=len(raw)
            fields=raw.decode().split()
            if not fields: continue
            if len(fields)!=8:
                if len(fields)==4 and '@' in fields[0]:
                    logging.warning('Skip non-mapping block at byte %d',read_bytes)
                    continue
                raise ValueError(f'{a.iter_file}: byte {read_bytes}: expected 8 iter columns, got {len(fields)}; record={fields[:4]}')
            region=pair_key(fields[3])
            count+=1
            if region in regions or region in representatives:
                dst.write(raw if raw.endswith(b'\n') else raw+b'\n')
                kept+=1
                if region in regions: direct.add(region)
                if region in representatives: rep_rows[region].append(fields)
            now=time.monotonic()
            if now-last>=30:
                fraction=read_bytes/total_bytes if total_bytes else 0
                elapsed=now-phase_start
                eta=elapsed*(1-fraction)/fraction if fraction else 0
                logging.info('Filter rows=%d kept=%d bytes=%.1f%% elapsed=%.0fs phase_ETA=%.0fs',
                             count,kept,100*fraction,elapsed,eta)
                last=now
    logging.info('Filter complete rows=%d -> %d',count,kept)
    shutil.copyfile(filtered,expanded)
    backfilled=set()
    added=0
    with open(expanded,'a') as dst,open(out/'backfill.audit.tsv','w',newline='') as af:
        audit=csv.writer(af,delimiter='\t')
        audit.writerow(['source_region','representative_region','status','new_rows'])
        for region in sorted(regions):
            if region in direct:
                audit.writerow([region,'','DIRECT',0]); continue
            seen=set()
            for representative in sorted(parents.get(region,())):
                new_count=0
                for old in rep_rows.get(representative,()):
                    new=old.copy(); new[3]=region
                    signature=tuple(new)
                    if signature not in seen:
                        dst.write('\t'.join(new)+'\n')
                        seen.add(signature); new_count+=1; added+=1
                        backfilled.add(region)
                audit.writerow([region,representative,
                                'VIA_REPRESENTATIVE' if new_count else 'NO_NEW_MAPPING',new_count])
            if not parents.get(region): audit.writerow([region,'','NO_PAIR_NO_DIRECT',0])
    logging.info('Backfill regions=%d added rows=%d',len(backfilled),added)
    if a.prepare_only:
        with open(out/'filter_summary.tsv','w',newline='') as f:
            writer=csv.writer(f,delimiter='\t'); writer.writerow(['metric','value'])
            writer.writerows([['original_iter_rows',count],['filtered_iter_rows',kept],
                ['direct_source_regions',len(direct)],['backfilled_source_regions',len(backfilled)],
                ['added_iter_rows',added],['source_TE_IDs',len(identities)]])
        logging.info('PREPARE DONE elapsed=%.0fs output=%s',time.monotonic()-start_job,out)
        return
    cmd=['Rscript',str(Path(a.r_script).resolve()),str(source),str(out/'source.check.tsv'),
         str(expanded),str(Path(a.target_bed).resolve()),str(out/'feature')]
    logging.info('Run feature: configured thresholds, all-anchor actual annotation links')
    with open(out/'feature.log','w') as log:
        status=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT).returncode
    if status: raise RuntimeError('R feature failed; see '+str(out/'feature.log'))
    finalize=Path(__file__).with_name('finalize_target.py')
    import sys
    subprocess.run([sys.executable,str(finalize),'--feature-dir',str(out/'feature'),
        '--source-bed',str(source),'--target-nonref',a.target_nonref,
        '--target-sample',a.target_sample,'--out-dir',str(out/'results')],check=True)
    logging.info('DONE elapsed=%.0fs output=%s',time.monotonic()-start_job,out)


if __name__=='__main__':
    main()
