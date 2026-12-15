#!/usr/bin/env python3
"""Sequential catalogue expansion by target-anchor overlap, never annotation equality."""
import argparse
import csv
import json
import logging
import os
from fractions import Fraction
from collections import defaultdict
from pathlib import Path

from nonref_pairwise_coverage import Index, integer, merge
from nonref_target_workflow import pair_key


def union_bp(intervals):
    return sum(end - start for start, end in merge(intervals))


def bed(path):
    with open(path) as f:
        for n, line in enumerate(f, 1):
            if not line.strip() or line.startswith('#'):
                continue
            row = line.split()
            if len(row) != 12:
                raise ValueError(f'{path}:{n}: expected 12 columns')
            s, e = integer(row[1]), integer(row[2])
            if s < 0 or e < s or '::' in row[0] or '::' in row[11]:
                raise ValueError(f'{path}:{n}: invalid interval/identity')
            yield row, s, e


def region(row):
    return f'{row[0]}:{integer(row[1])}-{integer(row[2])}'


def build(spec, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=False)
    thresholds = spec.get('thresholds', {})
    min_bp = int(os.getenv('TE_NONREF_MIN_OVERLAP_BP', thresholds.get('nonref_min_overlap_bp', 5)))
    coverage = Fraction(os.getenv('TE_NONREF_MIN_COVERAGE', str(thresholds.get('nonref_min_coverage', 0.10))))
    order = spec['source_samples']
    if not order or len(order) != len(set(order)):
        raise ValueError('Need a unique nonempty source order')
    policy = spec.get('backfill_policy', 'direct_and_representative')
    if policy not in ('direct_only', 'direct_and_representative'):
        raise ValueError('Unknown backfill_policy')
    root, refine = Path(spec['nonref_root']), Path(spec['refine_root'])
    # Scan pairs once, retaining only candidate fragment keys.
    all_regions = set()
    for sample in order:
        for row, s, e in bed(root/sample/'nonref_candidate.bed'):
            all_regions.add(region(row))
    parents = defaultdict(set)
    if policy == 'direct_and_representative':
        with open(spec['pair_file'], encoding='utf-8-sig', newline='') as f:
            reader = csv.DictReader(f)
            if not {'Representative', 'Redundant_Node'} <= set(reader.fieldnames or []):
                raise ValueError('Invalid pair CSV')
            for row in reader:
                red = pair_key(row['Redundant_Node'])
                if red in all_regions:
                    parents[red].add(pair_key(row['Representative']))
    kept = set()
    active_regions = defaultdict(set)
    with open(out/'association_audit.tsv', 'w', newline='') as af, \
            open(out/'group_decisions.tsv', 'w', newline='') as gf, \
            open(out/'rounds.tsv', 'w', newline='') as rf:
        audit = csv.writer(af, delimiter='\t')
        audit.writerow(['target_sample','target_contig','target_ID','source_unique_ID',
                        'source_region','mapping_mode','representative_region','anchor_chr',
                        'anchor_start','anchor_end','sim','anno','target_fragment_start',
                        'target_fragment_end','fragment_overlap_bp','overlap_union_bp',
                        'candidate_union_bp','candidate_coverage','passes_thresholds'])
        decisions = csv.writer(gf, delimiter='\t')
        decisions.writerow(['sample','contig','ID','action'])
        rounds = csv.writer(rf, delimiter='\t')
        rounds.writerow(['sample','candidate_groups','associated_groups','added_groups','cumulative_groups'])
        for sample in order:
            groups = set()
            entries = defaultdict(list)
            new_regions = defaultdict(set)
            fragments = defaultdict(list)
            for row, s, e in bed(root/sample/'nonref_candidate.bed'):
                group = (row[0], row[11])
                groups.add(group)
                new_regions[group].add(region(row))
                if e > s:
                    fragments[group].append((s, e))
                    entries[row[0]].append((s, e, (row[0], row[11], s, e)))
            indexes = {chrom: Index(vals) for chrom, vals in entries.items()}
            associated = set()
            if active_regions and groups:
                reps = {p for k in active_regions for p in parents.get(k, ())}
                wanted = set(active_regions) | reps
                direct = set()
                hits = defaultdict(set)
                it = refine/sample/(sample+'.sim.iter.END')
                # One pass over this target, not one pass per TE.
                with open(it) as f:
                    for n, line in enumerate(f, 1):
                        row = line.split()
                        if not row:
                            continue
                        if len(row) == 4 and '@' in row[0]:
                            continue
                        if len(row) != 8:
                            raise ValueError(f'{it}:{n}: expected 8 columns')
                        key = pair_key(row[3])
                        if key not in wanted:
                            continue
                        if key in active_regions:
                            direct.add(key)
                        s, e = integer(row[1]), integer(row[2])
                        if s < 0 or e <= s or 'UNKNOWN' in row[7].upper() or 'UNKNOW' in row[7].upper():
                            continue
                        idx = indexes.get(row[0])
                        if idx is None:
                            continue
                        for tc, ti, ts, te in idx.hits(s, e):
                            overlap = min(te, e) - max(ts, s)
                            hits[key].add((tc, ti, ts, te, row[0], s, e, row[6], row[7], overlap))
                pairs = defaultdict(list)
                for source_region, source_ids in active_regions.items():
                    if source_region in direct:
                        mappings = [(source_region, 'DIRECT')]
                    elif policy == 'direct_and_representative':
                        mappings = [(rep, 'VIA_REPRESENTATIVE') for rep in sorted(parents.get(source_region, ()))]
                    else:
                        mappings = []
                    for mapping_key, mode in mappings:
                        for tc, ti, ts, te, ac, s, e, sim, anno, overlap in sorted(hits.get(mapping_key, ())):
                            for uid in sorted(source_ids):
                                pairs[tc, ti, uid].append((source_region, mode,
                                    mapping_key if mode != 'DIRECT' else '', ac, s, e, sim, anno, ts, te, overlap))
                # One existing anchor must satisfy both cutoffs on its own.
                lengths = {group: union_bp(spans) for group, spans in fragments.items()}
                for (tc, ti, uid), evidence in sorted(pairs.items()):
                    bp = union_bp((max(hit[4], hit[8]), min(hit[5], hit[9])) for hit in evidence)
                    length = lengths[tc, ti]
                    passed = bp >= min_bp and bp * coverage.denominator >= length * coverage.numerator
                    if passed:
                        associated.add((tc, ti))
                    for hit in evidence:
                        audit.writerow([sample, tc, ti, uid, *hit, bp, length, f'{bp/length:.8f}', int(passed)])
            # Only previous samples can exclude this sample. Add in a batch.
            additions = groups-associated
            for chrom, ident in sorted(groups):
                decisions.writerow([sample,chrom,ident,'ADD' if (chrom,ident) in additions else 'ASSOCIATED_NOT_ADDED'])
            for chrom, ident in additions:
                uid = f'{sample}::{chrom}::{ident}'
                kept.add(uid)
                for key in new_regions[(chrom,ident)]:
                    active_regions[key].add(uid)
            rounds.writerow([sample,len(groups),len(associated),len(additions),len(kept)])
            rf.flush(); af.flush(); gf.flush()
            logging.info('sample=%s candidates=%d associated=%d added=%d cumulative=%d',
                         sample,len(groups),len(associated),len(additions),len(kept))
    with open(out/'nonref.representatives.bed', 'w') as f:
        for sample in order:
            for row, s, e in bed(root/sample/'nonref_candidate.bed'):
                uid = f'{sample}::{row[0]}::{row[11]}'
                if uid in kept:
                    row[11] = uid
                    f.write('\t'.join(row)+'\n')
    if not kept:
        raise ValueError('Empty source catalogue; downstream feature requires at least one TE')
    with open(out/'pair.for_representatives.csv', 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['Representative','Redundant_Node'])
        for red in sorted(active_regions):
            for rep in sorted(parents.get(red, ())):
                w.writerow([rep,red])
    (out/'sample_order.used.txt').write_text('\n'.join(order)+'\n')
    (out/'complete.json').write_text(json.dumps(dict(
        method='sequential-anchor-association',backfill_policy=policy,source_TE_IDs=len(kept),
        sample_order=order,identity='sample::contig::ID',
        overlap='one source ID vs candidate fragment union (half-open BED)',
        nonref_min_overlap_bp=min_bp, nonref_min_coverage=float(coverage)),indent=2))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--spec', required=True); p.add_argument('--out-dir', required=True)
    a = p.parse_args()
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
    build(json.loads(Path(a.spec).read_text()), a.out_dir)
