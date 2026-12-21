import csv
import json
import sys
from pathlib import Path

snapshot, fasta, table, mapping, *inputs = sys.argv[1:]
cfg = json.loads(Path(snapshot).read_text())
samples = {r['sample']: r for r in cfg['samples'] if r['role'] == 'sample'}
chroms = {r['chrom'] for r in cfg['chromosomes']} & {f'chr{i}' for i in range(1,23)}
with open(table,'w') as dest, open(mapping,'w') as names:
    writer = csv.writer(dest, delimiter='\t', lineterminator='\n')
    for name, path in zip(samples, inputs, strict=True):
        sample = samples[name]
        key = sample.get('w_name', name)
        print(name, name, sep='\t', file=names)
        with open(Path(fasta)/(name+'.fa.fai')) as index:
            contigs = {line.split('\t')[0] for line in index}
        with open(path) as src:
            for row in csv.reader(src, delimiter='\t'):
                if not row or row[0]=='dup_id':
                    continue
                if len(row)!=14 or row[2] not in {key,name}:
                    raise ValueError(f'Invalid DUP row in {path}: {row[:3]}')
                if row[3] not in chroms:
                    continue
                row[2] = name
                if row[7] not in contigs:
                    prefix = str(sample.get('genome',''))+'#'+str(sample.get('haplotype',''))+'#'
                    if prefix+row[7] in contigs:
                        row[7] = prefix+row[7]
                writer.writerow(row)
