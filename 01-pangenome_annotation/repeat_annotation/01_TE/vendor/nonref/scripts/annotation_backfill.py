#!/usr/bin/env python3
"""Audit selected calls and project missing REF and SAMPLE groups before refinement."""
import argparse
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'scripts'))
from te_orientation import Paths, strand
import csv
import gzip
import json
import math
import os
import subprocess
from collections import Counter, defaultdict

from nonref_pairwise_coverage import Index, merge

STATUS_FIELDS = ['ID','annotation_check','fast_pass','anchor_count',
                 'annotated_anchor_count','missing_anchor_count','needs_annotation_backfill']
QUEUE_FIELDS = ['source_ID','source_region','target_sample','target_chr','target_start',
                'target_end','sim','anno','score','len_ratio']
PROVENANCE_FIELDS = ['source_sample','source_contig','source_original_ID','source_fragment_index',
    'source_TE_fragment_count','source_start','source_end','source_fragment_bp','source_name',
    'source_strand','source_class','source_family','source_annotation_origin',
    'source_annotation_ID','source_divergence','target_name','target_strand','target_class',
    'target_family','target_fragment_bp','target_annotation_origin','target_strand_basis',
    'mapping_origin','representative_regions']


MIN_SCORE = float(os.getenv('TE_MIN_SCORE', '0.8'))
MIN_RATIO = float(os.getenv('TE_MIN_LENGTH_RATIO', '0.8'))
COMPARISON_BP = 5

def is_fast(r):
    score, ratio = float(r['score']), float(r['len_ratio'])
    return math.isfinite(score) and math.isfinite(ratio) and score>=MIN_SCORE and ratio>=MIN_RATIO


def read(path):
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path,'rt',newline='') as f:
        yield from csv.DictReader(f,delimiter='\t')


def number(s):
    n = float(s)
    if not math.isfinite(n) or n != int(n): raise ValueError('Invalid coordinate: '+s)
    return int(n)


def anchor_key(r, linked=False):
    return (r['source_ID'],r['source_region'],
            r['anchor_chr' if linked else 'target_chr'],
            number(r['anchor_start' if linked else 'target_start']),
            number(r['anchor_end' if linked else 'target_end']))


def enrich_queue(queue, source_bed, mapping_audit, output):
    paths = Paths(Path(queue).resolve().parents[3] / 'graph_anchor')
    rows=list(read(queue))
    needed={r['source_ID'] for r in rows}
    meta=defaultdict(list)
    with open(source_bed) as f:
        for line in f:
            if not line.strip() or line.startswith('#'): continue
            r=line.split()
            if len(r)!=12: raise ValueError('Source catalogue must have 12 columns')
            if r[11] in needed: meta[r[11]].append(r)
    mapping=defaultdict(list)
    if mapping_audit:
        regions={r['source_region'] for r in rows}
        for r in read(mapping_audit):
            if r['source_region'] in regions: mapping[r['source_region']].append(r)
    op=gzip.open if str(output).endswith('.gz') else open
    count=0
    with op(output,'wt',newline='') as f:
        w=csv.DictWriter(f,fieldnames=QUEUE_FIELDS+PROVENANCE_FIELDS,delimiter='\t');w.writeheader()
        for q in rows:
            uid=q['source_ID'];parts=uid.split('::')
            if len(parts)!=3: raise ValueError('Need source sample::contig::ID')
            matched=False
            for index,r in enumerate(meta[uid],1):
                s,e=number(r[1]),number(r[2])
                if f'{r[0]}:{s}-{e}'!=q['source_region']:continue
                matched=True
                if parts[1]!=r[0]:raise ValueError('Source identity contig mismatch')
                evidence=mapping.get(q['source_region'],[])
                direct=any(a['status']=='DIRECT' for a in evidence)
                reps=sorted({a['representative_region'] for a in evidence
                    if a['status']=='VIA_REPRESENTATIVE' and a['representative_region']})
                orientation = paths.anchor(q)
                extra=dict(source_sample=parts[0],source_contig=r[0],source_original_ID=parts[2],
                    source_fragment_index=index,source_TE_fragment_count=len(meta[uid]),source_start=s,
                    source_end=e,source_fragment_bp=e-s,source_name=r[3],source_strand=r[5],
                    source_class=r[6],source_family=r[7],source_annotation_origin=r[10],
                    source_annotation_ID=r[9],source_divergence=r[8],target_name=r[3],
                    target_strand=strand(r[5], orientation),target_class=r[6],target_family=r[7],
                    target_fragment_bp=number(q['target_end'])-number(q['target_start']),
                    target_annotation_origin='SOURCE_TRANSFER',
                    target_strand_basis='ACTUAL_PATHS_' + orientation,
                    mapping_origin='DIRECT' if direct else 'VIA_REPRESENTATIVE' if reps else 'UNAVAILABLE',
                    representative_regions='|'.join(reps))
                w.writerow({**{k:q[k] for k in QUEUE_FIELDS},**extra});count+=1
            if not matched:raise ValueError('Missing original source fragment: '+uid+' '+q['source_region'])
    return count


def audit(feature, sample, output, source_bed=None, mapping_audit=None):
    feature, out = Path(feature), Path(output)
    out.mkdir(parents=True,exist_ok=False)
    anchors = defaultdict(dict)
    for r in read(feature/'anchor_links.tsv'):
        key = anchor_key(r)
        if key[3] >= 0 and key[4] > key[3]: anchors[r['source_ID']][key] = r
    linked = set()
    for r in read(feature/'annotation_links.tsv'):
        # The original R already applied positive intersection and the configured overlap threshold.
        linked.add(anchor_key(r,True))
    # Preserve the selected decision branch and its actual annotation comparisons.
    from decision_evidence import save_decision_evidence
    save_decision_evidence(feature, out)
    counts = Counter(); regions = set(); group_seen = set()
    with gzip.open(out/'TE_annotation_status.tsv.gz','wt',newline='') as sf, \
            gzip.open(out/'backfill_anchors.tsv.gz','wt',newline='') as qf:
        sw = csv.DictWriter(sf,fieldnames=STATUS_FIELDS,delimiter='\t'); sw.writeheader()
        qw = csv.DictWriter(qf,fieldnames=QUEUE_FIELDS,delimiter='\t'); qw.writeheader()
        for r in read(feature/'TE_status.tsv'):
            uid = r['ID']
            if uid in group_seen: raise ValueError('Duplicate feature ID')
            group_seen.add(uid)
            try: fast = is_fast(r)
            except (ValueError,KeyError): raise ValueError('Missing/invalid feature score or len_ratio')
            if fast and r['reason'] != 'SCORE_AND_LENGTH_PASS':
                # R tests full precision before fwrite rounds the displayed metrics.
                # Preserve its decision when a failed threshold prints exactly at the cutoff.
                if any(math.isclose(float(r[k]), limit, rel_tol=0, abs_tol=1e-14)
                       for k, limit in [('score', MIN_SCORE), ('len_ratio', MIN_RATIO)]):
                    fast = False
                    counts['threshold_rounding_preserved_original_reason'] += 1
                else:
                    raise ValueError('Fast-pass metrics disagree with original reason: '+uid)
            aa = anchors.pop(uid,{})
            missing = [v for k,v in aa.items() if k not in linked]
            hit = len(aa)-len(missing)
            status = ('NO_VALID_ANCHOR' if not aa else 'NO_TARGET_ANNOTATION' if not hit
                      else 'PARTIAL_TARGET_ANNOTATION' if missing else 'TARGET_ANNOTATION_LINKED')
            # A physical overlap can be an unrelated repeat. Follow the selected
            # decision even when annotation_links contains such intersections.
            eligible = [(a, r) for a in aa.values()
                        if r['reason'] == 'SCORE_AND_LENGTH_PASS' and not r['best_target_ID']
                        and a['target_chr'] == r['target_contig']]
            needs = bool(eligible)
            sw.writerow(dict(ID=uid,annotation_check=status,fast_pass=int(fast),
                anchor_count=len(aa),annotated_anchor_count=hit,missing_anchor_count=len(missing),
                needs_annotation_backfill=int(needs)))
            counts[status] += 1; counts['backfill_TE_groups'] += needs
            if needs:
                for a,evidence in eligible:
                    qw.writerow({**{k:a[k] for k in ('source_ID','source_region','target_chr',
                        'target_start','target_end','sim','anno')},'target_sample':sample,
                        'score':evidence['score'],'len_ratio':evidence['len_ratio']})
                    regions.add((a['target_chr'],number(a['target_start']),number(a['target_end'])))
                    counts['backfill_anchor_evidence_rows'] += 1
    if anchors: raise ValueError('Anchors have IDs absent from feature status')
    with open(out/'backfill_regions.bed','w') as f:
        for i,(chrom,s,e) in enumerate(sorted(regions),1):
            f.write(f'{chrom}\t{s}\t{e}\tBACKFILL_REGION_{i}\n')
    counts['unique_target_regions'] = len(regions)
    if source_bed is None and (feature/'source.raw_only.bed').is_file():
        source_bed=feature/'source.raw_only.bed'
    if mapping_audit is None:
        candidate=feature.parent.parent/'prepared'/feature.name/'backfill.audit.tsv'
        if candidate.is_file():mapping_audit=candidate
    if source_bed:
        enriched=out/'backfill_anchors.enriched.tsv.gz'
        counts['source_annotated_evidence_rows']=enrich_queue(out/'backfill_anchors.tsv.gz',
            source_bed,mapping_audit,enriched)
        enriched.replace(out/'backfill_anchors.tsv.gz')
    (out/'summary.json').write_text(json.dumps(dict(target_sample=sample,counts=dict(counts),
        policy='selected score-pass anchors without a compatible best_target_ID',
        original_values_changed=False,source_annotations_included=bool(source_bed)),indent=2))


def transfer(clean, sample, output, ref_evidence, nonref_evidence, reference_bed, source_bed, anchors):
    """Materialize selected first-round calls using only pre-refinement evidence."""
    out = Path(output)
    out.mkdir(parents=True, exist_ok=False)
    paths = Paths(anchors)
    original = defaultdict(list)
    max_id = 0
    with open(clean) as stream:
        for line in stream:
            if not line.strip() or line.startswith('#'):
                continue
            row = line.split()
            if len(row) != 12 or not row[11].isdigit():
                raise ValueError('Expected numeric sample TE_ID in 12-column clean')
            start, end = number(row[1]), number(row[2])
            if start < 0 or end < start:
                raise ValueError('Invalid clean interval')
            max_id = max(max_id, int(row[11]))
            if end > start:
                original[row[0]].append((start, end, row[11]))
    # Never add projections to this index or use them to evaluate other calls.
    indexes = {chrom: Index(rows) for chrom, rows in original.items()}
    audit_rows = []
    projections = []
    fields = ['source_ID', 'target_sample', 'target_chr', 'projected_fragment_rows',
              'source_TE_fragment_counts', 'action', 'new_clean_ID']
    detail = ['matrix_ID', 'source_region', 'contig', 'start', 'end', 'sample_TE_ID',
              'path_orientation', 'origin', 'overlapping_sample_TE_IDs']
    with open(out/'RM_TE_clean.supplemented.bed', 'w') as dst, open(out/'added.bed', 'w') as added, \
            gzip.open(out/'added.provenance.tsv.gz', 'wt', newline='') as pf:
        with open(clean) as stream:
            for line in stream:
                if line.strip():
                    dst.write(line.rstrip('\r\n') + '\n')
        provenance = csv.DictWriter(pf, QUEUE_FIELDS + PROVENANCE_FIELDS +
                                    ['new_clean_ID', 'path_orientation', 'overlapping_sample_TE_IDs'],
                                    delimiter='\t')
        provenance.writeheader()
        for origin, evidence, bed in [('REF', ref_evidence, reference_bed),
                                      ('SAMPLE', nonref_evidence, source_bed)]:
            if evidence is None:
                continue
            evidence = Path(evidence)
            calls = {r['ID']: r for r in read(evidence/'decision_calls.tsv.gz')
                     if r['reason'] == 'SCORE_AND_LENGTH_PASS' and not r['best_target_ID']}
            if not calls:
                continue
            fragments = defaultdict(dict)
            counts = Counter()
            with open(bed) as stream:
                for line in stream:
                    if not line.strip() or line.startswith('#'):
                        continue
                    r = line.split()
                    uid = f'REF::{r[0]}::{r[9]}' if origin == 'REF' else r[11]
                    if uid in calls:
                        counts[uid] += 1
                        region = f'{r[0]}:{r[1]}-{r[2]}'
                        fragments[uid][region] = (counts[uid], r)
            mapped = defaultdict(dict)
            for a in read(evidence/'score_anchors.tsv.gz'):
                uid = a['source_ID']
                if uid not in calls or a['target_chr'] != calls[uid]['target_contig']:
                    continue
                start, end = number(a['target_start']), number(a['target_end'])
                if 0 <= start < end:
                    mapped[uid][start, end, a['source_region']] = a
            for uid, call in sorted(calls.items()):
                chrom = call['target_contig']
                if call['Value'] != '1' or not is_fast(call):
                    raise ValueError('Inconsistent score-pass decision ' + uid)
                if not mapped[uid]:
                    audit_rows.append([uid, sample, chrom, 0, counts[uid], 'NO_VALID_ANCHOR', ''])
                    continue
                max_id += 1
                ident = str(max_id)
                prefix, contig, te = uid.split('::')
                matrix_id = ('REF::' + contig.rsplit('#', 1)[-1] + '::' + te
                             if origin == 'REF' else 'SAMPLE::' + uid)
                for (start, end, region), a in sorted(mapped[uid].items()):
                    if region not in fragments[uid]:
                        raise ValueError(f'Missing source fragment {uid} {region}')
                    index, src = fragments[uid][region]
                    direction = a.get('path_orientation') or paths.anchor(a)
                    target_strand = strand(src[5], direction)
                    hits = sorted(set(indexes[chrom].hits(start, end))) if chrom in indexes else []
                    kind = origin + ('_OVERLAP' if hits else '_TRANSFER')
                    overlaps = ';'.join(hits) or '.'
                    row = [chrom, str(start), str(end), src[3], str(end-start), target_strand,
                           src[6], src[7], '-1', src[9], kind, ident]
                    line = '\t'.join(row) + '\n'
                    dst.write(line)
                    added.write(line)
                    projections.append([matrix_id, region, chrom, start, end, ident, direction, kind, overlaps])
                    record = {k: a[k] for k in ('source_ID', 'source_region', 'target_chr',
                                                'target_start', 'target_end', 'sim', 'anno')}
                    record.update(target_sample=sample, score=call['score'], len_ratio=call['len_ratio'],
                                  source_sample=prefix if origin != 'REF' else contig.rsplit('#', 1)[0],
                                  source_contig=contig, source_original_ID=te, source_fragment_index=index,
                                  source_TE_fragment_count=counts[uid], source_start=src[1], source_end=src[2],
                                  source_fragment_bp=int(src[2])-int(src[1]), source_name=src[3],
                                  source_strand=src[5], source_class=src[6], source_family=src[7],
                                  source_annotation_origin=src[10] if origin != 'REF' else 'REF',
                                  source_annotation_ID=src[9], source_divergence=src[8], target_name=src[3],
                                  target_strand=target_strand, target_class=src[6], target_family=src[7],
                                  target_fragment_bp=end-start, target_annotation_origin=kind,
                                  target_strand_basis='ACTUAL_PATHS_' + direction,
                                  mapping_origin='SELECTED_SCORE_ANCHOR', new_clean_ID=ident,
                                  path_orientation=direction, overlapping_sample_TE_IDs=overlaps)
                    provenance.writerow(record)
                audit_rows.append([uid, sample, chrom, len(mapped[uid]), counts[uid], 'ADD_PROJECTION', ident])
    for name, header, rows in [('supplement_audit.tsv', fields, audit_rows),
                               ('projections.tsv', detail, projections)]:
        with open(out/name, 'w', newline='') as stream:
            writer = csv.writer(stream, delimiter='\t')
            writer.writerow(header)
            writer.writerows(rows)
    (out/'summary.json').write_text(json.dumps(dict(target_sample=sample,
        method='SELECTED_REF_SAMPLE_SCORE_ANCHORS', input_clean=str(Path(clean).resolve()),
        added_TE_groups=sum(bool(r[-1]) for r in audit_rows), added_fragment_rows=len(projections),
        original_clean_modified=False, actions=dict(Counter(r[-2] for r in audit_rows))), indent=2))


def prepare(queue, fasta, sample, output, flank, samtools):
    if flank<0: raise ValueError('flank must be nonnegative')
    out=Path(output);out.mkdir(parents=True,exist_ok=False)
    with open(str(fasta)+'.fai') as f:
        lengths={r[0]:int(r[1]) for r in (line.split() for line in f)}
    intervals=defaultdict(list)
    for r in read(queue):
        if r['target_sample']!=sample: raise ValueError('Mixed targets in queue')
        if not is_fast(r):
            raise ValueError('Only fast-pass anchors may be prepared')
        s,e=number(r['target_start']),number(r['target_end'])
        if s<0 or e<=s: raise ValueError('Invalid target anchor')
        if e>lengths[r['target_chr']]: raise ValueError('Anchor outside FASTA')
        intervals[r['target_chr']].append((s,e))
    manifest=[]
    with open(out/'windows.fa','w') as f:
        for chrom,fragments in sorted(intervals.items()):
            windows=merge([(max(0,s-flank),min(lengths[chrom],e+flank)) for s,e in fragments])
            for s,e in windows:
                result=subprocess.run([samtools,'faidx',str(fasta),f'{chrom}:{s+1}-{e}'],
                    capture_output=True,text=True,check=True)
                seq=''.join(result.stdout.splitlines()[1:]).upper()
                if len(seq)!=e-s: raise ValueError('Extraction length mismatch')
                query=f'BACKFILL_{len(manifest)+1}'
                f.write('>'+query+'\n')
                for i in range(0,len(seq),80): f.write(seq[i:i+80]+'\n')
                # Core here is the span of queued anchors inside this window;
                # supplement() always tests original anchors, not this envelope.
                cores=[(a,b) for a,b in fragments if a<e and b>s]
                manifest.append(dict(query=query,case='FAST_PASS_MISSING_ANNOTATION',role='target',
                    sample=sample,chrom=chrom,core_start=min(a for a,b in cores),
                    core_end=max(b for a,b in cores),expected_names='',fasta=str(fasta),
                    window_start=s,window_end=e,window_bp=len(seq),N_bp=seq.count('N')))
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2))
    (out/'preparation.json').write_text(json.dumps(dict(target_sample=sample,queue=str(queue),
        fasta=str(fasta),flank=flank,windows=len(manifest),empty_queue=not bool(manifest)),indent=2))
    print(f'Prepared {len(manifest)} merged windows. If zero, skip RepeatMasker.')


def supplement(clean, annotations, queue, sample, output):
    """Take actual RepeatMasker groups, not copied source coordinates/names.

    annotations schema is annotations.genomic.tsv from repeatmasker_case_check.py.
    Whole RM-ID groups with any existing-clean overlap are held for review.
    """
    out = Path(output); out.mkdir(parents=True,exist_ok=False)
    if Path(clean).resolve() == (out/'RM_TE_clean.supplemented.bed').resolve():
        raise ValueError('Never overwrite original clean')
    wanted = defaultdict(list)
    for r in read(queue):
        if r['target_sample'] != sample: raise ValueError('Mixed target samples in queue')
        if not is_fast(r):
            raise ValueError('Non-fast-pass anchor in backfill queue')
        s,e = number(r['target_start']),number(r['target_end'])
        if s<0 or e<=s: raise ValueError('Invalid queue interval')
        wanted[r['target_chr']].append((s,e,(s,e,r['source_ID'])))
    wi = {c:Index(v) for c,v in wanted.items()}
    existing = defaultdict(list); max_id = 0
    with open(clean) as f:
        for line in f:
            if not line.strip() or line.startswith('#'): continue
            r=line.split()
            if len(r)!=12: raise ValueError('Expected original 12-column clean')
            if not r[11].isdigit(): raise ValueError('Need numeric original column12 IDs')
            max_id=max(max_id,int(r[11])); s,e=number(r[1]),number(r[2])
            if s<0 or e<s: raise ValueError('Invalid clean interval')
            if e>s: existing[r[0]].append((s,e,r[11]))
    ei = {c:Index(v) for c,v in existing.items()}
    groups = defaultdict(list)
    for r in read(annotations):
        if r['role'] != 'target': continue
        if 'fragment_bp' not in r:
            r['fragment_bp'] = r['block_bp']  # Legacy RepeatMasker input
        if r['sample'] != sample: raise ValueError('Mixed target samples in RM annotations')
        s,e=number(r['start']),number(r['end'])
        if s<0 or e<=s or e-s!=int(r['fragment_bp']): raise ValueError('Invalid RM fragment coordinates')
        groups[(r['query'],r['chrom'],r['rm_ID'])].append(r)
    accepted=[]; audit_rows=[]; signatures=set()
    added_intervals=defaultdict(list); added_indexes={}
    allowed={'Retroposon','LTR','DNA','SINE','LINE'}
    for (query,chrom,rid),rows in sorted(groups.items()):
        evidence=set()
        for r in rows:
            s,e=number(r['start']),number(r['end'])
            idx=wi.get(chrom)
            if idx:
                for a,b,uid in idx.hits(s,e):
                    if min(b,e)-max(a,s)+1>=COMPARISON_BP: evidence.add(uid)
        if not evidence: continue
        signature=tuple(sorted((r['chrom'],r['start'],r['end'],r['name'],
                                r['strand'],r['class_family']) for r in rows))
        if signature in signatures:
            action='SKIP_DUPLICATE_RM_GROUP'; new_id=''
        elif any(r['class_family'].split('/')[0] not in allowed for r in rows):
            action='REVIEW_NON_TE_CLASS';new_id=''
        elif any(next(idx.hits(number(r['start']),number(r['end'])),None) is not None
                 for r in rows for idx in (ei.get(chrom),added_indexes.get(chrom)) if idx is not None):
            action='REVIEW_EXISTING_CLEAN_OVERLAP';new_id=''
        else:
            max_id+=1;new_id=str(max_id);action='ADD_COMPLETE_RM_GROUP'
            accepted.append((new_id,rows))
            signatures.add(signature)
            # Catch partially overlapping groups from different RM windows too.
            for r in rows: added_intervals[chrom].append((number(r['start']),number(r['end']),new_id))
            added_indexes[chrom]=Index(added_intervals[chrom])
        audit_rows.append(dict(query=query,chrom=chrom,rm_ID=rid,action=action,
            new_clean_ID=new_id,fragment_rows=len(rows),source_IDs='|'.join(sorted(evidence))))
    with open(out/'RM_TE_clean.supplemented.bed','w') as dst, open(out/'added.bed','w') as added:
        with open(clean) as src:
            for line in src:
                if line.strip(): dst.write(line if line.endswith('\n') else line+'\n')
        for ident,rows in accepted:
            for r in rows:
                cf=r['class_family'].split('/',1);family=cf[1] if len(cf)>1 else cf[0]
                fields=[r['chrom'],r['start'],r['end'],r['name'],r['fragment_bp'],r['strand'],
                        cf[0],family,r['divergence_pct'],r['rm_ID'],'RM_BACKFILL',ident]
                text='\t'.join(fields)+'\n';dst.write(text);added.write(text)
    with open(out/'supplement_audit.tsv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=['query','chrom','rm_ID','action','new_clean_ID',
            'fragment_rows','source_IDs'],delimiter='\t');w.writeheader();w.writerows(audit_rows)
    (out/'summary.json').write_text(json.dumps(dict(target_sample=sample,
        input_clean=str(Path(clean).resolve()),added_TE_groups=len(accepted),
        added_fragment_rows=sum(len(r) for _,r in accepted),
        actions=dict(Counter(r['action'] for r in audit_rows)),original_clean_modified=False),indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='action',required=True)
    a=sub.add_parser('audit');a.add_argument('--feature-dir',required=True)
    a.add_argument('--target-sample',required=True);a.add_argument('--out-dir',required=True)
    a.add_argument('--source-bed');a.add_argument('--mapping-audit')
    a=sub.add_parser('enrich')
    for k in ('queue','source-bed','output'):a.add_argument('--'+k,required=True)
    a.add_argument('--mapping-audit')
    a=sub.add_parser('transfer')
    a.add_argument('--ref-evidence')
    for k in ('clean','target-sample','out-dir','nonref-evidence','reference-bed','source-bed','anchors'):a.add_argument('--'+k,required=True)
    a=sub.add_parser('supplement')
    for k in ('clean','annotations','queue','target-sample','out-dir'):a.add_argument('--'+k,required=True)
    a=sub.add_parser('prepare')
    for k in ('queue','fasta','target-sample','out-dir'):a.add_argument('--'+k,required=True)
    a.add_argument('--flank',type=int,default=2000);a.add_argument('--samtools',default='samtools')
    a=p.parse_args()
    if a.action=='audit':audit(a.feature_dir,a.target_sample,a.out_dir,a.source_bed,a.mapping_audit)
    elif a.action=='enrich':enrich_queue(a.queue,a.source_bed,a.mapping_audit,a.output)
    elif a.action=='transfer':transfer(a.clean,a.target_sample,a.out_dir,a.ref_evidence,a.nonref_evidence,a.reference_bed,a.source_bed,a.anchors)
    elif a.action=='prepare':prepare(a.queue,a.fasta,a.target_sample,a.out_dir,a.flank,a.samtools)
    else:supplement(a.clean,a.annotations,a.queue,a.target_sample,a.out_dir)
