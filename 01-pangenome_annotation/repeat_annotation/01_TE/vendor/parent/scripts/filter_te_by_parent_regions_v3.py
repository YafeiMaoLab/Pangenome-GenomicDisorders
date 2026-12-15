#!/usr/bin/env python3
"""Filter whole (source, contig, combined-ID) groups by parent-region coverage.

SV_TE: remove iff every fragment is fully covered by DUP regions.
REF/REF_TE: remove iff every fragment is fully covered by DUP regions OR
every fragment is fully covered by refine regions, evaluated separately.
Never combine DUP and refine coverage to make a removal decision.
Second pass: retain REF; remove a surviving SV_TE/DUP_TE group when its
not-fully-covered fragment multiset equals that of ONE surviving REF group,
using refine for SV_TE and DUP regions for DUP_TE. Match ONLY start/end on
the same contig, with multiplicities. Do not trim partially covered fragments.
Ambiguous matches to multiple REF groups are kept for review.
Third pass: remove incidental partial SV annotations whose entire geometry is
a strict subset of ONE retained REF group's actual fragment coverage. REF's
min/max envelope is never used as occupied coverage. No boundary tolerance.
Final pass: EXACT first-three-column conflicts only. Compare each conflicting
group's actual union length on that contig, and drop shorter whole groups.
Process descending length against retained direct competitors (no transitive
component collapse); equal lengths are retained and audited.
Coordinates are treated as BED half-open intervals; no +/-1 conversion.
"""
import argparse
import bisect
import csv
import json
import logging
import time
from collections import Counter, defaultdict
from pathlib import Path


def number(value):
    try:
        return int(value)
    except ValueError:
        a, dot, b = value.partition('.')
        if dot and b and set(b) == {'0'}:
            return int(a)
        raise ValueError('Not an integer coordinate: ' + value)


def normalized_source(value):
    return 'REF' if value in ('REF', 'REF_TE') else value


def read_regions(path, mode, allowed_contigs, allow_empty=False):
    raw = defaultdict(list)
    stats = Counter()
    with open(path) as f:
        for n, line in enumerate(f, 1):
            if not line.strip() or line.startswith('#'):
                continue
            cols = line.split()
            if mode == 'dup':
                if len(cols) != 4:
                    raise ValueError(f'{path}:{n}: DUP .in must have 4 columns: sample contig start end')
                chrom, x, y = cols[1:4]
            else:
                if len(cols) != 3:
                    raise ValueError(f'{path}:{n}: refine.bed.in must have 3 BED columns')
                chrom, x, y = cols
            s, e = number(x), number(y)
            stats['input_regions'] += 1
            if s < 0 or e <= s:
                raise ValueError(f'{path}:{n}: invalid/empty input region {chrom}:{s}-{e}')
            if chrom not in allowed_contigs:
                stats['other_contig_regions'] += 1
                continue
            raw[chrom].append((s, e))
            stats['matching_regions'] += 1
    result = {}
    for chrom, intervals in raw.items():
        merged = []
        for s, e in sorted(intervals):
            if merged and s <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        result[chrom] = ([s for s, e in merged], merged)
        stats['merged_regions'] += len(merged)
    if not result and not allow_empty:
        raise ValueError(f'{path}: no matching nonempty regions for BED contigs. Check sample names/paths; do not assume zero coverage.')
    if not result:
        logging.warning('%s: no matching %s parent regions for this sample; no coverage removals from this set',path,mode)
    logging.info('%s parent regions: %s', mode, dict(stats))
    return result, dict(stats)


def full_cover(index, chrom, s, e):
    item = index.get(chrom)
    if item is None:
        return False
    starts, intervals = item
    i = bisect.bisect_right(starts, s)-1
    return i >= 0 and intervals[i][0] <= s and intervals[i][1] >= e


def rows(path):
    with open(path) as f:
        for n, line in enumerate(f, 1):
            if not line.strip() or line.startswith('#'):
                continue
            fields = line.split()
            if len(fields) != 12:
                raise ValueError(f'{path}:{n}: expected 12 columns, got {len(fields)}')
            s, e = number(fields[1]), number(fields[2])
            if s < 0 or e < s:
                raise ValueError(f'{path}:{n}: invalid BED interval')
            yield n, fields, s, e


def merge_actual(intervals):
    merged=[]
    for s,e in sorted(set(intervals)):
        if merged and s<=merged[-1][1]:
            merged[-1]=(merged[-1][0],max(merged[-1][1],e))
        else:
            merged.append((s,e))
    return merged


def interval_index(intervals):
    intervals=merge_actual(intervals)
    return [s for s,e in intervals],intervals


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bed', default='/home/jmhan/project/APG/github/06_Pan-TE_RUN/run/HPRC1/run/02_index_construction/TE_div/01_refine_data/HG03834_pat/RM_TE_fixed_deldup.bed')
    p.add_argument('--dup-in', default='/data/3/users/jmhan/HPRC2/spli_gfa_chrom/output2/cluster_output/PARA/dup.tem.al.END.in')
    p.add_argument('--refine-in', default='/home/jmhan/project/APG/github/06_Pan-TE_RUN/run/HPRC1/run/02_index_construction/TE_div/01_refine_data/HG03834_pat/refine.bed.in')
    p.add_argument('--out-dir', required=True, help='New directory; never overwrite old results')
    p.add_argument('--allow-no-matching-regions', action='store_true', help='For batch use: allow a sample with no DUP/refine regions; log warning')
    a = p.parse_args()
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s %(message)s')
    logging.info('Filter rules=parent-v7-no-short-exemption; final exact-coordinate conflicts keep longer whole contig-ID group; equal lengths retained')
    started = time.monotonic()
    if Path(a.out_dir).exists():
        raise ValueError('Use a new output directory: '+a.out_dir)
    for path in (a.bed, a.dup_in, a.refine_in):
        if not Path(path).is_file():
            raise FileNotFoundError(path)
    contigs = set()
    total_rows = 0
    for n, fields, s, e in rows(a.bed):
        contigs.add(fields[0])
        total_rows += 1
        if total_rows % 500000 == 0:
            logging.info('Read BED contigs rows=%d elapsed=%.0fs', total_rows, time.monotonic()-started)
    if not total_rows:
        raise ValueError('Input BED has no records')
    dup, dup_stats = read_regions(a.dup_in, 'dup', contigs, a.allow_no_matching_regions)
    refine, refine_stats = read_regions(a.refine_in, 'refine', contigs, a.allow_no_matching_regions)
    # Small per-group counters; do not store original BED records in memory.
    groups = {}
    processed = 0
    for n, fields, s, e in rows(a.bed):
        source = normalized_source(fields[10])
        k = source, fields[0], fields[11]
        # total fragment rows, covered by DUP, covered by refine, <=1bp,
        # minimum start, maximum end. All fragment rows must pass separately.
        if k not in groups:
            groups[k] = [0, 0, 0, 0, s, e]
        state = groups[k]
        state[0] += 1
        state[4] = min(state[4], s)
        state[5] = max(state[5], e)
        if source in ('SV_TE', 'REF', 'DUP_TE'):
            state[1] += full_cover(dup, fields[0], s, e)
            if source in ('REF','SV_TE'):
                state[2] += full_cover(refine, fields[0], s, e)
        state[3] += (e-s <= 1)
        processed += 1
        if processed % 100000 == 0:
            logging.info('Coverage rows=%d/%d (%.1f%%) groups=%d elapsed=%.0fs',
                         processed, total_rows, 100*processed/total_rows, len(groups), time.monotonic()-started)
    decisions = {}
    for k, state in groups.items():
        source = k[0]
        count, dc, rc, short, lo, hi = state
        if source == 'SV_TE' and dc == count:
            reason = 'REMOVE_SV_FULLY_IN_DUP'
        elif source == 'REF' and dc == count and rc == count:
            reason = 'REMOVE_REF_FULLY_IN_DUP_AND_SEPARATELY_IN_REFINE'
        elif source == 'REF' and dc == count:
            reason = 'REMOVE_REF_FULLY_IN_DUP'
        elif source == 'REF' and rc == count:
            reason = 'REMOVE_REF_FULLY_IN_REFINE'
        elif source not in ('SV_TE', 'REF'):
            reason = 'KEEP_OTHER_SOURCE'
        else:
            reason = 'KEEP_NOT_FULLY_COVERED_BY_ONE_REGION_SET'
        decisions[k] = reason

    # Pass 2: compare ONLY residual start/end multisets. No annotation,
    # strand, divergence or reported length participates in equality.
    logging.info('Build residual coordinate signatures for surviving SV_TE and DUP_TE groups')
    residual_candidates = defaultdict(Counter)
    wanted = set()
    for n, fields, s, e in rows(a.bed):
        k = normalized_source(fields[10]), fields[0], fields[11]
        if k[0] not in ('SV_TE','DUP_TE') or decisions[k].startswith('REMOVE_'):
            continue
        mode = 'refine' if k[0]=='SV_TE' else 'DUP'
        region_set = refine if mode=='refine' else dup
        if not full_cover(region_set, k[1], s, e):
            residual_candidates[k][(s,e)] += 1
            wanted.add((mode,k[1],s,e))
    # Store only REF residual fragments that could match candidate coordinates.
    # The coverage counters give the true residual count, so any additional,
    # unmatched REF fragment prevents a false signature equality.
    residual_refs = defaultdict(Counter)
    for scanned, (n, fields, s, e) in enumerate(rows(a.bed),1):
        k = normalized_source(fields[10]), fields[0], fields[11]
        if k[0]=='REF' and not decisions[k].startswith('REMOVE_'):
            for mode,region_set in (('DUP',dup),('refine',refine)):
                if (mode,k[1],s,e) in wanted and not full_cover(region_set,k[1],s,e):
                    residual_refs[(mode,k)][(s,e)] += 1
        if scanned % 1000000 == 0:
            logging.info('REF residual scan rows=%d/%d (%.1f%%) elapsed=%.0fs',
                         scanned,total_rows,100*scanned/total_rows,time.monotonic()-started)

    def signature(counter):
        return tuple(sorted(counter.items()))

    ref_signature_index = defaultdict(list)
    for (mode,k), fragments in residual_refs.items():
        covered_column = 1 if mode=='DUP' else 2
        expected = groups[k][0]-groups[k][covered_column]
        if expected>0 and sum(fragments.values())==expected:
            ref_signature_index[(mode,k[1],signature(fragments))].append(k)
    residual_matches = {}
    residual_ambiguous = {}
    for k,fragments in residual_candidates.items():
        mode = 'refine' if k[0]=='SV_TE' else 'DUP'
        matches = ref_signature_index.get((mode,k[1],signature(fragments)),[])
        if len(matches)==1:
            residual_matches[k] = (mode,matches[0],fragments)
            decisions[k] = ('REMOVE_SV_RESIDUAL_COORDS_EQUAL_REF' if k[0]=='SV_TE'
                            else 'REMOVE_DUP_RESIDUAL_COORDS_EQUAL_REF')
        elif len(matches)>1:
            residual_ambiguous[k] = (mode,matches,fragments)
            decisions[k] = 'KEEP_RESIDUAL_MATCH_MULTIPLE_REF_IDS'
    logging.info('Residual matching removed groups=%d ambiguous kept=%d; empty residuals do not establish matches',
                 len(residual_matches),len(residual_ambiguous))

    logging.info('Check incidental SV groups against complete retained REF fragment geometry')
    sv_geometry=defaultdict(list)
    for n,fields,s,e in rows(a.bed):
        k=normalized_source(fields[10]),fields[0],fields[11]
        if k[0]=='SV_TE' and not decisions[k].startswith('REMOVE_'):
            sv_geometry[k].append((s,e))
    by_contig=defaultdict(list)
    for k,intervals in sv_geometry.items():
        for s,e in merge_actual(intervals):by_contig[k[1]].append((s,e,k))
    sv_indexes={}
    for chrom,intervals in by_contig.items():
        intervals.sort(key=lambda x:(x[0],x[1],x[2]))
        starts=[x[0] for x in intervals];maximum=[];value=-1
        for s,e,k in intervals:
            value=max(value,e);maximum.append(value)
        sv_indexes[chrom]=(starts,maximum,intervals)
    possible_refs=defaultdict(set)
    for scanned,(n,fields,s,e) in enumerate(rows(a.bed),1):
        ref=('REF',fields[0],fields[11])
        if normalized_source(fields[10])=='REF' and not decisions[ref].startswith('REMOVE_'):
            index=sv_indexes.get(fields[0])
            if index:
                starts,maximum,intervals=index
                lo=bisect.bisect_right(maximum,s)
                hi=bisect.bisect_left(starts,e)
                for qs,qe,sv in intervals[lo:hi]:
                    if qs<e and qe>s:possible_refs[sv].add(ref)
        if scanned%1000000==0:
            logging.info('Incidental SV/REF discovery rows=%d/%d elapsed=%.0fs',scanned,total_rows,time.monotonic()-started)
    wanted_refs=set()
    for refs in possible_refs.values():wanted_refs.update(refs)
    ref_geometry=defaultdict(list)
    if wanted_refs:
        for n,fields,s,e in rows(a.bed):
            ref=normalized_source(fields[10]),fields[0],fields[11]
            if ref in wanted_refs:ref_geometry[ref].append((s,e))
    ref_indexes={ref:interval_index(intervals) for ref,intervals in ref_geometry.items()}
    incidental_matches={}
    incidental_ambiguous={}
    incidental_details={}
    for sv,refs in possible_refs.items():
        sv_parts=merge_actual(sv_geometry[sv]);sv_bp=sum(e-s for s,e in sv_parts)
        matched=[]
        for ref in sorted(refs):
            ref_index=ref_indexes[ref]
            ref_bp=sum(e-s for s,e in ref_index[1])
            # Strict subset requires REF to cover additional real annotated
            # bases, not just a larger min/max envelope or more duplicate rows.
            if ref_bp<=sv_bp:continue
            if all(full_cover({sv[1]:ref_index},sv[1],s,e) for s,e in sv_geometry[sv]):
                matched.append(ref)
                incidental_details[(sv,ref)]=(sv_bp,ref_bp)
        if len(matched)==1:
            incidental_matches[sv]=matched[0]
            decisions[sv]='REMOVE_SV_INCIDENTAL_STRICT_SUBSET_OF_REF'
        elif len(matched)>1:
            incidental_ambiguous[sv]=matched
            decisions[sv]='KEEP_SV_SUBSET_MULTIPLE_REF_IDS'
    logging.info('Incidental SV strict-subset removed groups=%d ambiguous kept=%d',
                 len(incidental_matches),len(incidental_ambiguous))

    logging.info('Find exact first-three-column conflicts among surviving groups')
    coordinate_owner={}
    coordinate_conflicts={}
    within_group_duplicate_rows=0
    for scanned,(n,fields,s,e) in enumerate(rows(a.bed),1):
        k=normalized_source(fields[10]),fields[0],fields[11]
        if decisions[k].startswith('REMOVE_'):
            continue
        position=(fields[0],s,e)
        first=coordinate_owner.get(position)
        if first is None:
            coordinate_owner[position]=k
        elif first==k:
            within_group_duplicate_rows+=1
        else:
            if position not in coordinate_conflicts:
                coordinate_conflicts[position]={first}
            coordinate_conflicts[position].add(k)
        if scanned%1000000==0:
            logging.info('Exact conflict scan rows=%d/%d conflict_coordinates=%d elapsed=%.0fs',
                         scanned,total_rows,len(coordinate_conflicts),time.monotonic()-started)
    del coordinate_owner
    conflict_groups=set()
    for owners in coordinate_conflicts.values():conflict_groups.update(owners)
    conflict_geometry=defaultdict(list)
    if conflict_groups:
        for n,fields,s,e in rows(a.bed):
            k=normalized_source(fields[10]),fields[0],fields[11]
            if k in conflict_groups:conflict_geometry[k].append((s,e))
    group_lengths={k:sum(e-s for s,e in merge_actual(intervals))
                   for k,intervals in conflict_geometry.items()}
    positions_by_group=defaultdict(set)
    for position,owners in coordinate_conflicts.items():
        for k in owners:positions_by_group[k].add(position)
    retained_at_position=defaultdict(set)
    exact_winners={}
    equal_length_groups=set()
    for k in sorted(conflict_groups,key=lambda x:(-group_lengths[x],x)):
        blockers=set()
        equal=set()
        for position in positions_by_group[k]:
            for winner in retained_at_position[position]:
                if group_lengths[winner]>group_lengths[k]:blockers.add(winner)
                elif group_lengths[winner]==group_lengths[k]:equal.add(winner)
        if blockers:
            exact_winners[k]=sorted(blockers,key=lambda x:(-group_lengths[x],x))
            decisions[k]='REMOVE_EXACT_COORD_DUP_SHORTER_WHOLE_ID'
        else:
            for position in positions_by_group[k]:retained_at_position[position].add(k)
            if equal:
                equal_length_groups.add(k)
                equal_length_groups.update(equal)
    # Only surviving equal-length competitors remain review conflicts.
    equal_length_groups.difference_update(exact_winners)
    logging.info('Exact duplicate coordinates=%d candidate_groups=%d removed_shorter_groups=%d equal_length_groups_kept=%d',
                 len(coordinate_conflicts),len(conflict_groups),len(exact_winners),len(equal_length_groups))

    # Earlier passes may have replaced SV/DUP by a REF that is now replaced
    # by a longer direct competitor. Record both immediate and final evidence.
    earlier_replacements={k:[ref] for k,(mode,ref,fragments) in residual_matches.items()}
    earlier_replacements.update({k:[ref] for k,ref in incidental_matches.items()})
    replacement_edges=dict(earlier_replacements)
    replacement_edges.update(exact_winners)
    def final_representatives(k):
        result=set();todo=[k];seen=set()
        while todo:
            node=todo.pop()
            if node in seen:continue
            seen.add(node)
            if node in replacement_edges:todo.extend(replacement_edges[node])
            elif not decisions[node].startswith('REMOVE_'):result.add(node)
        return sorted(result)
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=False)
    reason_groups = Counter()
    reason_rows = Counter()
    removed_groups = set()
    with open(out/'group_audit.tsv', 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(['source', 'contig', 'combined_ID', 'fragment_rows',
                    'DUP_fully_covered_fragments', 'refine_fully_covered_fragments',
                    'short_fragments_le1bp', 'min_start', 'max_end', 'action', 'reason',
                    'residual_region_set','matching_REF_IDs','incidental_subset_REF_IDs',
                    'actual_union_bp_if_exact_conflict','exact_longer_groups_json',
                    'equal_length_exact_conflict'])
        for k, state in groups.items():
            reason = decisions[k]
            remove = reason.startswith('REMOVE_')
            if remove:
                removed_groups.add(k)
            reason_groups[reason] += 1
            reason_rows[reason] += state[0]
            match = residual_matches.get(k)
            ambiguous = residual_ambiguous.get(k)
            mode = match[0] if match else ambiguous[0] if ambiguous else ''
            refs = [match[1][2]] if match else [x[2] for x in ambiguous[1]] if ambiguous else []
            subset_refs=([incidental_matches[k][2]] if k in incidental_matches else
                         [ref[2] for ref in incidental_ambiguous.get(k,[])])
            w.writerow([*k,*state,'REMOVE' if remove else 'KEEP',reason,mode,
                        '|'.join(sorted(refs)),'|'.join(sorted(subset_refs)),
                        group_lengths.get(k,''),json.dumps(exact_winners.get(k,[])),
                        'YES' if k in equal_length_groups else 'NO'])
    with open(out/'exact_coordinate_audit.tsv','w',newline='') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['contig','duplicate_start','duplicate_end','source','combined_ID',
                    'group_fragment_rows','actual_group_union_bp','action','reason',
                    'longer_retained_groups_json','final_retained_groups_json'])
        for position,owners in sorted(coordinate_conflicts.items()):
            for k in sorted(owners):
                reason=('KEEP_EQUAL_LENGTH_EXACT_CONFLICT' if k in equal_length_groups
                        else decisions[k] if k in exact_winners else 'KEEP_LONGER_EXACT_COORD_GROUP')
                w.writerow([*position,k[0],k[2],groups[k][0],group_lengths[k],
                            'REMOVE' if k in exact_winners else 'KEEP',reason,
                            json.dumps(exact_winners.get(k,[])),json.dumps(final_representatives(k))])
    with open(out/'incidental_sv_audit.tsv','w',newline='') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['contig','SV_ID','REF_ID','action','SV_fragment_rows','REF_fragment_rows',
                    'SV_actual_union_bp','REF_actual_union_bp','SV_coordinates_json','REF_coordinates_json'])
        for sv in sorted(set(incidental_matches)|set(incidental_ambiguous)):
            refs=([incidental_matches[sv]] if sv in incidental_matches else incidental_ambiguous[sv])
            for ref in refs:
                sv_bp,ref_bp=incidental_details[(sv,ref)]
                w.writerow([sv[1],sv[2],ref[2],'REMOVE' if sv in incidental_matches else 'KEEP_AMBIGUOUS',
                            groups[sv][0],groups[ref][0],sv_bp,ref_bp,
                            json.dumps(sv_geometry[sv]),json.dumps(ref_geometry[ref])])
    with open(out/'residual_match_audit.tsv','w',newline='') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['source','contig','combined_ID','region_set','action',
                    'matching_REF_IDs','source_fragment_rows','source_covered_rows',
                    'residual_rows','residual_coordinate_counts_json'])
        for k,(mode,ref,fragments) in residual_matches.items():
            covered_column = 2 if mode=='refine' else 1
            w.writerow([*k,mode,'REMOVE',ref[2],groups[k][0],groups[k][covered_column],
                        sum(fragments.values()),json.dumps([[s,e,c] for (s,e),c in sorted(fragments.items())])])
        for k,(mode,refs,fragments) in residual_ambiguous.items():
            covered_column = 2 if mode=='refine' else 1
            w.writerow([*k,mode,'KEEP_AMBIGUOUS','|'.join(sorted(ref[2] for ref in refs)),
                        groups[k][0],groups[k][covered_column],sum(fragments.values()),
                        json.dumps([[s,e,c] for (s,e),c in sorted(fragments.items())])])
    with open(out/'replacement_ID_mapping.tsv','w',newline='') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['removed_source','contig','removed_ID','retained_source','retained_ID','reason',
                    'final_retained_groups_json'])
        for k,(mode,ref,fragments) in residual_matches.items():
            w.writerow([*k,'REF',ref[2],decisions[k],json.dumps(final_representatives(k))])
        for sv,ref in incidental_matches.items():
            w.writerow([*sv,'REF',ref[2],decisions[sv],json.dumps(final_representatives(sv))])
        for k,winners in exact_winners.items():
            for winner in winners:
                w.writerow([*k,winner[0],winner[2],decisions[k],json.dumps(final_representatives(k))])
    kept = removed = 0
    with open(out/'RM_TE.parent_filtered.bed', 'w') as clean, \
         open(out/'removed.bed', 'w') as deleted, \
         open(out/'removed_rows.tsv', 'w', newline='') as af:
        audit = csv.writer(af, delimiter='\t')
        audit.writerow(['original_line', 'source', 'contig', 'combined_ID', 'start', 'end', 'reason'])
        for n, fields, s, e in rows(a.bed):
            k = normalized_source(fields[10]), fields[0], fields[11]
            line = '\t'.join(fields)+'\n'
            if k in removed_groups:
                deleted.write(line)
                audit.writerow([n, *k, s, e, decisions[k]])
                removed += 1
            else:
                clean.write(line)
                kept += 1
    with open(out/'summary.tsv', 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(['reason', 'contig_ID_groups', 'fragment_rows'])
        for reason in sorted(reason_groups):
            w.writerow([reason, reason_groups[reason], reason_rows[reason]])
    report = dict(input_bed=str(Path(a.bed).resolve()), dup_in=str(Path(a.dup_in).resolve()),
                  refine_in=str(Path(a.refine_in).resolve()), input_rows=total_rows,
                  kept_rows=kept, removed_rows=removed, input_contig_ID_groups=len(groups),
                  removed_contig_ID_groups=len(removed_groups),
                  kept_contig_ID_groups=len(groups)-len(removed_groups),
                  dup_region_stats=dup_stats, refine_region_stats=refine_stats,
                  elapsed_seconds=round(time.monotonic()-started, 2),
                  coordinate_convention='BED half-open, no coordinate shifts',
                  grouping='normalized source + contig + column12 ID',
                  short_fragment_policy='No <=1bp exemption; short counts retained for audit',
                  residual_match_groups_removed=len(residual_matches),
                  residual_ambiguous_groups_kept=len(residual_ambiguous),
                  incidental_SV_subset_groups_removed=len(incidental_matches),
                  incidental_SV_ambiguous_groups_kept=len(incidental_ambiguous),
                  exact_duplicate_coordinate_groups=len(coordinate_conflicts),
                  exact_shorter_contig_ID_groups_removed=len(exact_winners),
                  exact_equal_length_groups_kept=len(equal_length_groups),
                  same_group_duplicate_rows_detected=within_group_duplicate_rows,
                  exact_rule='After previous passes, exact chr/start/end shared between groups triggers descending actual union-length comparison; remove shorter complete group, keep equal lengths; no transitive component collapse; no short-fragment exemption',
                  incidental_rule='All actual surviving SV fragments fully covered by one retained REF group with strictly more actual union bases; no refine-overlap prerequisite; no strand/name comparison; no interval shifts',
                  residual_rule='SV/refine or DUP/DUP; nonempty whole-fragment residual coordinate multisets must equal one retained REF group on same contig; annotations ignored; no pooled region sets',
                  limitations='Input-region coverage only; does not verify RepeatMasker completion or annotation correctness. DUP and refine never pooled.')
    with open(out/'summary.json', 'w') as f:
        json.dump(report, f, indent=2)
    logging.info('DONE input rows=%d kept=%d removed=%d; contig-ID groups=%d removed=%d; elapsed=%.1fs',
                 total_rows, kept, removed, len(groups), len(removed_groups), time.monotonic()-started)


if __name__ == '__main__':
    main()
