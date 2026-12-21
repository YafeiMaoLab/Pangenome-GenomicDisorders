#!/usr/bin/env python3
import argparse
import os
import subprocess

parser=argparse.ArgumentParser()
parser.add_argument("-i","--input",required=True)
parser.add_argument("-r","--ref",required=True)
parser.add_argument("-q","--query",required=True)
parser.add_argument("-o","--output",required=True)
args=parser.parse_args()

def load_fai(fasta):
    fai=fasta+".fai"
    if not os.path.exists(fai):
        subprocess.run(["samtools","faidx",fasta],check=True)
    with open(fai) as f:
        return {x.split("\t")[0] for x in f if x.strip()}

def resolve_contig(contig,sample,ids):
    if contig in ids:
        return contig
    if sample.endswith("_1") or sample.endswith("_2"):
        new_contig=sample[:-2]+"#"+sample[-1]+"#"+contig
        if new_contig in ids:
            return new_contig
    return None

def faidx(fasta,region):
    x=subprocess.check_output(["samtools","faidx",fasta,region],text=True)
    return "".join(x.splitlines()[1:]).upper()

def get_seq(fasta,chrom,start,end):
    if end<=start:
        return ""
    sequence=faidx(fasta,f"{chrom}:{start+1}-{end}")
    if len(sequence)!=end-start:
        raise ValueError(f"Truncated FASTA interval {chrom}:{start}-{end} in {fasta}")
    return sequence

query_ids=load_fai(args.query)
load_fai(args.ref)

written=0
skipped=0

with open(args.output,"w") as out:
    out.write("##fileformat=VCFv4.2\n")
    out.write("##source=SDR2vcf\n")
    out.write('##INFO=<ID=QUERY,Number=1,Type=String,Description="Original query interval">\n')
    out.write('##INFO=<ID=QID,Number=1,Type=String,Description="Resolved query FASTA sequence ID">\n')
    out.write('##INFO=<ID=QCOV,Number=1,Type=Float,Description="Query coverage">\n')
    out.write('##INFO=<ID=DUPCOV,Number=1,Type=Float,Description="Duplication coverage">\n')
    out.write('##INFO=<ID=CONF,Number=1,Type=String,Description="SDR confidence">\n')
    out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    with open(args.input) as f:
        header=next(f)
        for n,line in enumerate(f,1):
            if not line.strip():
                continue
            x=line.rstrip().split()
            chrom=x[0]
            rs=int(x[1])
            re=int(x[2])
            contig=x[3]
            qs=int(x[4])
            qe=int(x[5])
            qcov=x[6]
            dupcov=x[7]
            sample=x[8]
            anno=x[9]
            query_contig=resolve_contig(contig,sample,query_ids)
            if query_contig is None:
                print("SKIP contig not found:",sample,contig)
                skipped+=1
                continue
            if rs<=0:
                print("SKIP no left anchor:",chrom,rs,re)
                skipped+=1
                continue
            anchor=get_seq(args.ref,chrom,rs-1,rs)
            ref_seq=get_seq(args.ref,chrom,rs,re)
            query_seq=get_seq(args.query,query_contig,qs,qe)
            ref=anchor+ref_seq
            alt=anchor+query_seq
            if not anchor or not ref or not alt:
                print("SKIP empty allele:",sample,chrom,rs,re)
                skipped+=1
                continue
            sid=f"{sample}_SDR{n}"
            info=f"QUERY={contig}:{qs}-{qe};QID={query_contig};QCOV={qcov};DUPCOV={dupcov};CONF={anno}"
            out.write(f"{chrom}\t{rs}\t{sid}\t{ref}\t{alt}\t.\tPASS\t{info}\n")
            written+=1

print("Written:",written)
print("Skipped:",skipped)
print("Output:",args.output)