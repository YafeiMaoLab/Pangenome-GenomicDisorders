
import argparse
import csv
import hashlib
import fcntl
import json
import subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

import pysam
from repeat_counting.tr_motif import keep_trf_hit, TRF_ARGS

from build_ins_node_catalog import load_records
from integrate import canonical
from recount_ins_nodes import source_anchors


def write_table(path, fields, rows):
    temporary = path.with_name(path.name+'.tmp')
    with temporary.open('w') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)



def cached_trf(sequence, args, raw_file, marker, identity):
    if raw_file.exists() and marker.exists() and json.loads(marker.read_text()) == identity:
        return raw_file.read_text()

    def calculate():
        with TemporaryDirectory(dir=args.outdir) as directory:
            work = Path(directory)
            (work/'region.fa').write_text('>region\n'+sequence+'\n')
            command = [args.trf, str((work/'region.fa').resolve()), *identity['parameters']]
            return subprocess.run(command, cwd=work, capture_output=True, text=True, check=True).stdout

    if args.cache_dir:
        args.cache_dir.mkdir(parents=True,exist_ok=True)
        key = hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest()
        cached = args.cache_dir/(key+'.txt')
        with (args.cache_dir/(key+'.lock')).open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            if cached.exists():
                stdout = cached.read_text()
            else:
                stdout = calculate()
                temporary = cached.with_suffix('.tmp')
                temporary.write_text(stdout)
                temporary.replace(cached)
    else:
        stdout = calculate()
    temporary = raw_file.with_suffix('.tmp')
    temporary.write_text(stdout)
    temporary.replace(raw_file)
    marker.write_text(json.dumps(identity))
    return stdout


def process_region(task, args, fastas, anchor_indexes):
    region_number, ((sample, bed, start, end), candidates) = task
    hits, audit = [], []
    region = 'INS_REGION::'+hashlib.sha256(json.dumps([sample,bed,start,end]).encode()).hexdigest()
    with pysam.FastaFile(fastas[sample]) as fasta:
        aliases = [c for c in fasta.references if c.rsplit('#', 1)[-1] == candidates[0]['contig']]
        if len(aliases) != 1:
            raise ValueError('Ambiguous contig alias')
        sequence = fasta.fetch(aliases[0], start, end).upper()
    raw_file = args.outdir/(region.replace(':', '_')+'.trf.txt')
    marker = raw_file.with_suffix('.signature.json')
    identity = dict(sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest(),
                    trf=str(Path(args.trf).resolve()), trf_mtime=Path(args.trf).stat().st_mtime_ns,
                    parameters=TRF_ARGS)
    stdout = cached_trf(sequence, args, raw_file, marker, identity)
    found = set()
    for line in stdout.splitlines():
        fields = line.split()
        if len(fields) < 15 or not fields[0].isdigit():
            continue
        lo, hi = start+int(fields[0])-1, start+int(fields[1])
        if not start <= lo < hi <= end:
            raise ValueError('TRF coordinates outside extracted sequence')
        if not keep_trf_hit(fields):
            continue
        motif = canonical(fields[13])
        found.add(motif)
        source_index = anchor_indexes[bed]
        overlapping=dict(source_index.overlap_items(lo,hi))
        node_ids = set(overlapping)
        if not node_ids:
            audit.append(dict(region_id=region,record_id=region+f':UNMAPPED:{lo}-{hi}',sample=sample,
                original_motif=fields[13],canonical_motif=motif,status='TRF_hit_without_graph_node_coverage',
                hit_start=lo,hit_end=hi))
            continue
        segments = sorted({(node,hit[1],hit[2],hit[3],hit[4])
                           for node, occurrences in overlapping.items()
                           for hit in occurrences if hit[2] < hi and hit[3] > lo})
        selected = {}
        for node in node_ids:
            if node in source_index:
                selected[node] = source_index[node]
        anchor_nodes = {node: sorted(hits) for node,hits in selected.items()}
        hits.append(dict(record_id=f'{region}:HIT{len(hits)+1}', sample=sample, bed=bed,
            motif=fields[13], nodes=','.join(sorted(node_ids)), source_start=lo, source_end=hi,
            region_id=region, original_record_ids=','.join(sorted(r['record_id'] for r in candidates)),
            trf_CN=fields[3], trf_score=fields[7],
            node_segments=json.dumps(segments, separators=(',',':')),
            anchor_nodes=json.dumps(anchor_nodes, separators=(',',':')),
            ins_ids=','.join(sorted({r.get('ins_id','') for r in candidates}-{''}))))
    for row in candidates:
        audit.append(dict(region_id=region, record_id=row['record_id'], sample=sample,
            original_motif=row['motif'], canonical_motif=row['canonical'],
            status='motif_recovered' if row['canonical'] in found else 'original_motif_not_recovered'))
    print(json.dumps(dict(region=region, sample=sample, original_records=len(candidates),
                          recovered_motifs=len(found))), flush=True)
    return hits, audit

def main():
    parser = argparse.ArgumentParser(description='Recover precise TRF hit intervals inside INS graph-node regions.\n\nThe input is the original record manifest used by build_ins_node_catalog.py.\nMultiple motifs sharing a region share sequence extraction and one TRF call.\nAll original records and unmatched candidate motifs remain in the audit output.\n')
    for name in ('records', 'samples', 'outdir'):
        parser.add_argument('--'+name, type=Path, required=True)
    parser.add_argument('--trf', default='/home/jmhan/miniconda3/bin/trf')
    parser.add_argument('--workers', type=int, default=80)
    parser.add_argument('--cache-dir', type=Path)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('workers must be positive')
    records = load_records(args.records)
    with args.samples.open() as stream:
        samples = list(csv.DictReader(stream, delimiter='\t'))
    fastas = {}
    for row in samples:
        if row['sample'] in fastas and fastas[row['sample']] != row['fasta']:
            raise ValueError('Conflicting FASTA for sample ' + row['sample'])
        fastas[row['sample']] = row['fasta']
    groups = defaultdict(list)
    for row in records:
        groups[row['sample'], row['bed'], row['start'], row['end']].append(row)
    args.outdir.mkdir(parents=True, exist_ok=True)
    by_bed = defaultdict(list)
    for row in records:
        by_bed[row['bed']].append(dict(start=row['start'],end=row['end'],budget=200))
    anchor_indexes = {bed:source_anchors(Path(bed),loci) for bed,loci in by_bed.items()}
    hits, audit = [], []
    tasks = enumerate(sorted(groups.items()), 1)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for region_hits, region_audit in pool.map(lambda task: process_region(task, args, fastas, anchor_indexes), tasks):
            hits.extend(region_hits)
            audit.extend(region_audit)
    fields = ['record_id','sample','bed','motif','nodes','source_start','source_end','region_id',
              'original_record_ids','trf_CN','trf_score','ins_ids','node_segments','anchor_nodes']
    write_table(args.outdir/'localized_records.tsv', fields, hits)
    write_table(args.outdir/'candidate_audit.tsv', ['region_id','record_id','sample','original_motif',
                'canonical_motif','status','hit_start','hit_end'], audit)
    (args.outdir/'summary.json').write_text(json.dumps(dict(regions=len(groups),
        original_records=len(records), localized_hits=len(hits),
        unmatched_original_candidates=sum(r['status']=='original_motif_not_recovered' for r in audit)), indent=2))


if __name__ == '__main__':
    main()
