
import argparse
import csv
from collections import defaultdict
from pathlib import Path

from recount_ins_nodes import table


def main():
    parser = argparse.ArgumentParser(description='Collect directional Pair candidate graph paths for localized INS TR loci.')
    for name in ('catalog', 'samples', 'pair-root', 'bed-root', 'output'):
        parser.add_argument('--'+name, type=Path, required=True)
    parser.add_argument('--partition-dir', type=Path)
    args = parser.parse_args()
    fastas = {}
    for row in table(args.samples):
        if row['sample'] in fastas and fastas[row['sample']] != row['fasta']:
            raise ValueError('Conflicting sample FASTA')
        fastas[row['sample']] = row['fasta']
    sources = defaultdict(list)
    for row in table(args.catalog):
        sources[row['source_bed']].append(row)
    candidates = []
    by_sample = defaultdict(dict)
    for bed,loci in sources.items():
        sample=loci[0]['source_sample']
        region=Path(bed).name.removeprefix(sample+'_').removesuffix('.bed')
        by_sample[sample][region]=(bed,loci)
    for sample,regions in by_sample.items():
        paths = set()
        if sample in fastas:
            paths.update((sample,bed,bed) for bed,_ in regions.values())
        pair=args.pair_root/(sample+'.tsv')
        with pair.open() as stream:
            for row in csv.DictReader(stream,delimiter='\t'):
                if row['sample_A']!=sample or row['region_A'] not in regions or row['sample_B'] not in fastas:
                    continue
                bed,loci=regions[row['region_A']]
                if not any(int(row['A_start'])<int(l['source_end']) and int(row['A_end'])>int(l['source_start']) for l in loci):
                    continue
                path=args.bed_root/(row['sample_B']+'_'+row['region_B']+'.bed')
                paths.add((row['sample_B'],str(path),bed))
        for target,path,bed in sorted(paths):
            candidates.append(dict(sample=target,bed=path,fasta=fastas[target],source_bed=bed))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('w') as stream:
        writer = csv.DictWriter(stream, fieldnames=['sample','bed','fasta','source_bed'], delimiter='\t')
        writer.writeheader()
        writer.writerows(candidates)
    if args.partition_dir:
        args.partition_dir.mkdir(parents=True,exist_ok=True)
        grouped=defaultdict(list)
        for row in candidates:
            grouped[row['sample']].append(row)
        for sample in fastas:
            with (args.partition_dir/(sample+'.tsv')).open('w') as stream:
                writer=csv.DictWriter(stream,fieldnames=['sample','bed','fasta','source_bed'],delimiter='\t')
                writer.writeheader()
                writer.writerows(grouped[sample])


if __name__ == '__main__':
    main()
