"""Extract fresh DUP candidates and project RepeatMasker calls to assembly coordinates."""
import argparse
import csv
from pathlib import Path
import subprocess

def extract(args):
    prefix = args.key.rsplit('_', 1)
    with open(args.fasta + '.fai') as f:
        lengths = {r[0]: int(r[1]) for line in f if (r := line.split())}
    regions = set()
    with open(args.candidates) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if row['sample'] != args.key:
                raise ValueError(f"Unexpected sample key {row['sample']!r} in {args.candidates}")
            raw = row['query_chr']
            contig = raw if raw in lengths else '#'.join([*prefix, raw])
            start, end = int(row['query_start']), int(row['query_end'])
            if contig not in lengths or not 0 <= start < end <= lengths[contig]:
                raise ValueError(f'Invalid DUP interval: {contig}:{start}-{end}')
            regions.add((contig, start, end))
    queries = {}
    with open(args.mapping, 'w') as f:
        print('id','contig','start0','end0',sep='\t',file=f)
        for i,(contig,start,end) in enumerate(sorted(regions),1):
            ident = f'dup{i}'
            queries[f'{contig}:{start+1}-{end}'] = ident, end-start
            print(ident,contig,start,end,sep='\t',file=f)
    with open(args.output,'w') as dst:
        if not queries:
            return
        region_list = Path(args.mapping).with_suffix('.faidx_regions')
        region_list.write_text('\n'.join(queries)+'\n')
        try:
            with subprocess.Popen([args.samtools,'faidx','-r',str(region_list),args.fasta],
                                  stdout=subprocess.PIPE,text=True) as proc:
                lengths_seen = {}
                current = None
                for line in proc.stdout:
                    if line.startswith('>'):
                        current = line[1:].strip()
                        if current not in queries or current in lengths_seen:
                            raise ValueError(f'Unexpected FASTA header: {current}')
                        lengths_seen[current] = 0
                        dst.write('>'+queries[current][0]+'\n')
                    else:
                        lengths_seen[current] += len(line.strip())
                        dst.write(line)
                if proc.wait() or lengths_seen != {key: value[1] for key,value in queries.items()}:
                    raise ValueError('FASTA extraction failed or returned unexpected lengths')
        finally:
            region_list.unlink(missing_ok=True)

def convert(args):
    with open(args.mapping) as f:
        regions = {a['id']:a for a in csv.DictReader(f,delimiter='\t')}
    classes = {'Retroposon','LTR','DNA','SINE','LINE'}
    with open(args.rm) as f, open(args.output,'w') as dst:
        for line in f:
            a=line.split()
            if not a or not a[0].isdigit():
                continue
            region=regions[a[4]]
            local_start,local_end=int(a[5])-1,int(a[6])
            start,end=int(region['start0']),int(region['end0'])
            if not 0 <= local_start < local_end <= end-start:
                raise ValueError(f'RepeatMasker coordinates exceed {a[4]}')
            repeat_class,_,family=a[10].partition('/')
            if repeat_class in classes:
                print(region['contig'],start+local_start,start+local_end,a[9],
                      local_end-local_start,'-' if a[8]=='C' else '+',repeat_class,
                      family or 'unknown',a[1],a[4]+':'+a[14],sep='\t',file=dst)

parser=argparse.ArgumentParser()
commands=parser.add_subparsers(dest='command',required=True)
for name,func,fields in [
    ('extract',extract,('candidates','fasta','key','mapping','samtools','output')),
    ('convert',convert,('rm','mapping','output')),
]:
    command=commands.add_parser(name)
    for field in fields:
        command.add_argument('--'+field,required=True)
    command.set_defaults(func=func)
args=parser.parse_args()
args.func(args)
