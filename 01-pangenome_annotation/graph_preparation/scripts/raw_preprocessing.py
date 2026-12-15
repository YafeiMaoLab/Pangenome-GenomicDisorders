"""I/O adapters around the original graph-walk preprocessing algorithms."""
import argparse
from collections import OrderedDict
import csv
import json
from pathlib import Path
import subprocess


def extract(cfg):
    pre=Path(cfg['output_dir'])/'preprocess/01_preproc'
    walks=pre/'Wpath';walks.mkdir(parents=True,exist_ok=True)
    selected={(r['genome'],r['haplotype']):r for r in cfg['samples']}
    paths={key:walks/(r['w_name']+'.W') for key,r in selected.items()}
    for path in paths.values():path.write_text('')
    counts={key:0 for key in selected};handles=OrderedDict();lengths={};segments=0
    ref=(cfg['reference']['name'],cfg['reference']['haplotype'])
    try:
        with Path(cfg['raw_inputs']['graph_gfa']).open() as source,(pre/'reg.json').open('w') as nodes:
            nodes.write('{\n');first=True
            for line in source:
                if line.startswith('S\t'):
                    z=line.rstrip('\n').split('\t',3)
                    if len(z)<3 or not z[1].isdigit() or z[2]=='*':
                        raise ValueError('Raw GFA requires numeric S IDs and explicit segment sequences')
                    if not first:nodes.write(',\n')
                    nodes.write(json.dumps(z[1])+':'+json.dumps(z[2]));first=False;segments+=1
                elif line.startswith('W\t'):
                    z=line.rstrip('\n').split('\t',7)
                    if len(z)<7:raise ValueError('Malformed GFA W record')
                    key=(z[1],z[2])
                    if key not in selected:continue
                    if key not in handles:
                        if len(handles)>=64:
                            _,old=handles.popitem(last=False);old.close()
                        handles[key]=paths[key].open('a')
                    handles.move_to_end(key);handles[key].write(line if line.endswith('\n') else line+'\n');counts[key]+=1
                    if key==ref:
                        if z[3] in lengths or z[4]!='0' or not z[5].isdigit():
                            raise ValueError('Original gene_reg interface requires one complete reference W (start=0, numeric end) per contig: '+z[3])
                        lengths[z[3]]=int(z[5])
            nodes.write('\n}\n')
    finally:
        for handle in handles.values():handle.close()
    missing=[selected[key]['sample'] for key,n in counts.items() if not n]
    if missing:raise ValueError('No matching GFA W genome/haplotype for: '+', '.join(missing))
    chroms=[r['chrom'] for r in cfg['chromosomes']]
    if set(chroms)-set(lengths):raise ValueError('Reference W missing selected contigs: '+', '.join(sorted(set(chroms)-set(lengths))))
    prefix=ref[0]+'#'+ref[1]+'#'
    (pre/'reference.lengths.tsv').write_text(''.join(f'{prefix+c}\t{lengths[c]}\n' for c in chroms))
    (pre/'graph_extract.json').write_text(json.dumps(dict(segments=segments,walks={selected[k]['sample']:v for k,v in counts.items()},reference_contigs=lengths),indent=2)+'\n')


def reference_csv(cfg):
    import pandas as pd
    pre=Path(cfg['output_dir'])/'preprocess/01_preproc'
    data=pd.read_csv(pre/'reg.posCHM.txt',sep='\t',header=None)
    with (pre/'reg.json').open() as handle:nodes=json.load(handle)
    data[3]=data[3].astype(str);data['fa']=data[3].map(nodes)
    data.columns=['chr','start_position','end_position','node','ori','fa']
    data.to_csv(pre/'reg.posCHM.csv',sep='\t',index=False)


def regions(cfg,sample):
    pre=Path(cfg['output_dir'])/'preprocess/01_preproc'
    row=next(r for r in cfg['samples'] if r['sample']==sample)
    source=pre/'conti_path'/(row['w_name']+'_REFcor.pos')
    folder=pre/'Wpath'/sample;folder.mkdir(parents=True,exist_ok=True)
    with source.open() as data,(folder/'temp').open('w') as output:
        reader=csv.reader(data,delimiter='\t');next(reader,None)
        for z in reader:
            if len(z)!=12:raise ValueError('Expected 12-column original REFcor.pos: '+str(source))
            c='#'.join(z[10].split('@')[:3])
            output.write('\t'.join([c,z[8],z[9],z[11]])+'\n')
    prefix=cfg['reference']['name']+'#'+cfg['reference']['haplotype']+'#'
    content=(folder/'temp').read_text().splitlines()
    for c in cfg['chromosomes']:
        path=folder/(c['chrom']+'.chrpsam')
        path.write_text(''.join(line+'\n' for line in content if line.split('\t')[0]==prefix+c['chrom']))


def windows(cfg,output):
    pre=Path(cfg['output_dir'])/'preprocess/01_preproc'
    source=cfg['raw_inputs'].get('regions_bed')
    if source:
        prefix=cfg['reference']['name']+'#'+cfg['reference']['haplotype']+'#'
        selected={r['chrom'] for r in cfg['chromosomes']};normalized=pre/'regions.normalized.bed'
        with Path(source).open() as data,normalized.open('w') as handle:
            for line in data:
                if not line.strip() or line.startswith('#'):continue
                z=line.split();c=z[0][len(prefix):] if z[0].startswith(prefix) else z[0]
                if c in selected:handle.write(f'{prefix+c}\t{int(z[1])}\t{int(z[2])}\n')
        cmd=['bedtools','makewindows','-b',str(normalized)]
    else:cmd=['bedtools','makewindows','-g',str(pre/'reference.lengths.tsv')]
    cmd+=['-w',str(cfg['parameters']['window_size']),'-s',str(cfg['parameters']['window_step'])]
    # Exactly the original bedtools makewindows + awk start+1 convention.
    with Path(output).open('w') as handle:
        process=subprocess.Popen(cmd,stdout=subprocess.PIPE,text=True)
        for line in process.stdout:
            c,a,b=line.split()[:3];handle.write(f'{c}\t{int(a)+1}\t{b}\n')
        if process.wait():raise RuntimeError('bedtools makewindows failed')


def split_reference(cfg,chrom,output):
    source=Path(cfg['output_dir'])/'preprocess/01_preproc/reg.posCHM.txt'
    Path(output).parent.mkdir(parents=True,exist_ok=True)
    with source.open() as data,Path(output).open('w') as out:
        for line in data:
            if line.split('\t',1)[0]==chrom:out.write(line)
    if not Path(output).stat().st_size:raise ValueError('No reference node coordinates for '+chrom)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stage',choices=['extract','reference-csv','regions','windows','split-reference']);p.add_argument('--config',required=True);p.add_argument('--sample');p.add_argument('--chrom');p.add_argument('--output');a=p.parse_args()
    cfg=json.loads(Path(a.config).read_text())
    if a.stage=='extract':extract(cfg)
    elif a.stage=='reference-csv':reference_csv(cfg)
    elif a.stage=='regions':regions(cfg,a.sample)
    elif a.stage=='windows':windows(cfg,a.output)
    else:split_reference(cfg,a.chrom,a.output)

if __name__=='__main__':main()
