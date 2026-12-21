import csv
import gzip
import heapq
import json
import shutil
import sys
from pathlib import Path
import pysam

source, matrix, detail, reference, out = map(Path, sys.argv[1:])
out.mkdir(exist_ok=True, parents=True)
with pysam.VariantFile(str(source/'merged.vcf.gz')) as v:
    samples = list(v.header.samples)
    rank = {c:i for i,c in enumerate(v.header.contigs)}
extra = """##ALT=<ID=DUP,Description="Duplication supported by realigned graph copies">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Structural variant type">
##INFO=<ID=END,Number=1,Type=Integer,Description="Last duplicated reference base (1-based inclusive)">
##INFO=<ID=DUPSPAN,Number=1,Type=Integer,Description="Length of merged reference interval in bp">
##FORMAT=<ID=NCOPY,Number=1,Type=Integer,Description="Distinct query copies supporting PanDUP, not absolute copy number">
"""
def dup_records():
    with open(matrix) as f, open(detail) as g, pysam.FastaFile(str(reference)) as fa:
        rows = csv.reader(f, delimiter='\t')
        panel = next(rows)[8:]
        if panel == [""]:
            panel = []
        if not set(panel).issubset(samples):
            raise ValueError('PanDUP sample IDs differ from cohort')
        details = csv.DictReader(g, delimiter='\t')
        for row in rows:
            chrom, start, end, uid = row[:4]
            start, end = int(start), int(end)
            if not 0 <= start < end <= fa.get_reference_length(chrom):
                raise ValueError(uid+' invalid reference interval')
            pos = max(1, start)
            ref = fa.fetch(chrom,pos-1,pos).upper()
            calls = {}
            for name, gt in zip(panel, row[8:], strict=True):
                d = next(details)
                if (d['pan_dup_id'],d['sample'],d['GT']) != (uid,name,gt):
                    raise ValueError('Matrix/detail mismatch for '+uid)
                calls[name] = gt+':'+d['NCOPY']
            ac, an = row[8:].count('1'), len(panel)-row[8:].count('.')
            if not ac or [ac,an] != list(map(int,row[5:7])):
                raise ValueError('Inconsistent allele counts for '+uid)
            info = (f'SVTYPE=DUP;END={end};DUPSPAN={end-start};AC={ac};AN={an};'
                    f'AF={ac/an:.9g};AF_TOTAL={ac/len(samples):.9g};NSAMPLES={len(samples)}')
            fields = [chrom,str(pos),uid,ref,'<DUP>','.','PASS',info,'GT:NCOPY']
            yield '\t'.join(fields+[calls.get(s,'.:.') for s in samples])+'\n'
        if next(details,None) is not None:
            raise ValueError('Extra PanDUP details')

def order(line):
    chrom, pos, _ = line.split('\t',2)
    return rank[chrom],int(pos)

dups = sorted(dup_records(),key=order)
target = out/'merged.vcf.gz'
count = 0
with gzip.open(source/'merged.vcf.gz','rt') as src, pysam.BGZFile(str(target),'w') as dest:
    for line in src:
        if line.startswith('#CHROM'):
            dest.write(extra.encode())
        dest.write(line.encode())
        if line.startswith('#CHROM'):
            break
    for line in heapq.merge(src,dups,key=order):
        dest.write(line.encode())
        count += 1
pysam.tabix_index(str(target),preset='vcf',force=True)
stats = json.loads((source/'summary.json').read_text())
if count != stats['output_clusters'] + len(dups):
    raise ValueError('Final VCF count mismatch')
stats.update(dup_records=len(dups),output_records=count)
(out/'summary.json').write_text(json.dumps(stats,indent=2)+'\n')
shutil.copyfile(target,out/'merged.frequency_pass.vcf.gz')
(out/'COMPLETE').write_text('SDR and PanDUP merge completed.\n')
