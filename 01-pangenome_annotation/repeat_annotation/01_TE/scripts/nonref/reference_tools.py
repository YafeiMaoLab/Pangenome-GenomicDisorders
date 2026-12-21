#!/usr/bin/env python3
import argparse
import csv
import gzip
import logging
from pathlib import Path


def convert(source, output):
    count=0
    with open(source) as src, open(output,'x') as dst:
        for n,line in enumerate(src,1):
            if not line.strip() or line.startswith('#'):continue
            fields=line.split()
            if len(fields) not in (10,12):
                raise ValueError(f'{source}:{n}: expected 10 or 12 columns')
            start,end=int(fields[1]),int(fields[2])
            if start<0 or end<start:raise ValueError(f'Invalid coordinates at {n}')
            if len(fields)==10:fields += ['REF',fields[9]]
            dst.write('\t'.join(fields)+'\n');count+=1
    if not count:raise ValueError('Reference TE BED is empty')
    logging.info('Reference BED records=%d; original IDs and coordinates retained',count)


def finalize(source, sample, output):
    with open(source,newline='') as src,gzip.open(output,'xt',newline='') as dst:
        r=csv.DictReader(src,delimiter='\t')
        if not {'ID','Value','reason'}.issubset(r.fieldnames or []):
            raise ValueError('Missing feature status columns')
        w=csv.DictWriter(dst,fieldnames=['target_sample']+r.fieldnames,delimiter='\t')
        w.writeheader()
        for n,row in enumerate(r,1):
            row['target_sample']=sample;w.writerow(row)
            if n%100000==0:logging.info('Finalize status rows=%d',n)


def main():
    p=argparse.ArgumentParser(description='Prepare reference TE BED and finalize per-sample feature results.')
    p.add_argument('action',choices=['convert','finalize'])
    p.add_argument('--input',required=True)
    p.add_argument('--output',required=True)
    p.add_argument('--sample')
    a=p.parse_args()
    if a.action == "finalize" and not a.sample:
        p.error("--sample is required for finalize")
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(levelname)s %(message)s')
    Path(a.output).parent.mkdir(parents=True,exist_ok=True)
    if a.action=='convert':convert(a.input,a.output)
    else:finalize(a.input,a.sample,a.output)


if __name__=='__main__':main()
