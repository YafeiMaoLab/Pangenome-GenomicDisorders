"""Extract the three existing indices and merge branches using the recorded policy.

No graph/block calculation occurs here. Later rounds replace (branch, window ID)
before qualifying; coordinates are expanded STA/regions coordinates, never ID bounds.
"""
import argparse
import csv
import json
from pathlib import Path
from collections import defaultdict, Counter
from concurrent.futures import ThreadPoolExecutor


def merge(values):
    out = []
    for start, end in sorted(values):
        if end <= start:
            continue
        if out and start <= out[-1][1]:
            out[-1][1] = max(end, out[-1][1])
        else:
            out.append([start, end])
    return out


def subtract(values, masks):
    out = []
    for start, end in values:
        left = start
        for a, b in masks:
            if b <= left:
                continue
            if a >= end:
                break
            if a > left:
                out.append((left, min(a, end)))
            left = max(left, b)
            if left >= end:
                break
        if left < end:
            out.append((left, end))
    return out


def write_tsv(path, fields, rows):
    with path.open('w') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def collect(plan, output):
    output.mkdir(parents=True, exist_ok=True)
    records, all_rows, audit, pending = {}, [], [], []
    replacements = Counter()
    for source in plan['sources']:
        folder = Path(source['path'])
        label, branch, chrom = (source[k] for k in ('round', 'branch', 'chrom'))
        coords = {}
        coordinate_file = folder / 'regions.tsv'
        if source['kind'] == 'chain' and coordinate_file.is_file():
            with coordinate_file.open() as handle:
                for row in csv.DictReader(handle, delimiter='\t'):
                    coords[row['region']] = (int(row['start']), int(row['end']))
        else:
            stage = folder / 'stage' if source['kind'] == 'recovery' else folder
            for name in ('STA.END', 'lar.STA'):
                path = stage / name
                if path.is_file():
                    seen = set()
                    for line in path.read_text().splitlines():
                        z = line.split()
                        if z:
                            pair = (int(z[1]), int(z[2]))
                            if source.get('dedup_coordinates', False) and pair in seen:
                                continue
                            seen.add(pair)
                            coords[z[0]] = pair
        done = folder / ('6.summ.OK' if source['kind'] == 'normal' else 'done.OK')
        state = done.read_text().strip() if done.is_file() else 'legacy_summary_without_marker' if not source.get('require_done', True) else 'missing_completion'
        unresolved = 0
        if source['kind'] == 'recovery':
            if not done.is_file():
                raise ValueError(f'Recovery not finished: {done}')
            report = json.loads((folder / 'recovery.json').read_text())
            state = report['status']
            unresolved = report.get('unresolved_large_candidates', 0)
            folder = folder / 'chain250'
        summary = folder / 'summ.txt'
        if summary.is_file() and (done.is_file() or not source.get('require_done', True)):
            with summary.open() as handle:
                rows = list(csv.reader(handle, delimiter='\t'))
        elif source.get('allow_partial', False):
            rows = []
            def read_partial(rid):
                f = folder / 'summ_chain250' / ('@23@1000@' + rid + '_summary.txt')
                g = folder / 'summ_chain250' / (rid + '@23@1000@_sta_fre.txt')
                if f.is_file() and g.is_file():
                    a, b = f.read_text().split(), g.read_text().split()
                    if len(a) == 3 and len(b) == 5 and a[0] == rid and b[0] == rid:
                        return rid, a + b
                return rid, None
            # Same eight-reader policy as historical compare.py.
            with ThreadPoolExecutor(max_workers=8) as pool:
                for rid, result in pool.map(read_partial, coords):
                    if result is not None:
                        rows.append(result)
                    else:
                        start, end = coords[rid]
                        pending.append(dict(round=label, branch=branch, chr=chrom, window=rid, start=start, end=end))
        elif source['kind'] == 'recovery' and state in ('original_empty_branch', 'unavailable_Sregional_node'):
            rows = []
        else:
            raise ValueError(f'Missing completed summary: {summary}')
        count = 0
        for z in rows:
            if not z:
                continue
            if len(z) != 8 or z[0] not in coords:
                raise ValueError(f'Malformed summary or missing expanded coordinates: {summary}: {z}')
            blocks, sample_count, length_ratio = int(z[1]), int(z[5]), float(z[6])
            sample_ratio = sample_count / plan['denominator']
            qualifies = z[2] == 'complete' and (blocks >= 5 or sample_ratio <= .95 or length_ratio <= .95)
            row = dict(dataset=plan['dataset'], round=label, branch=branch, chr=chrom,
                       start=coords[z[0]][0], end=coords[z[0]][1], window=z[0],
                       blocks=blocks, sample_count=sample_count, denominator=plan['denominator'],
                       sample_ratio=sample_ratio, length_ratio=length_ratio, status=z[2], qualifies=int(qualifies))
            key = (branch, z[0])
            if key in records:
                replacements[label] += 1
            records[key] = row
            all_rows.append(row)
            count += 1
        audit.append(dict(round=label, branch=branch, chr=chrom, state=state,
                          indexed_windows=len(coords), summary_windows=count, unresolved_candidates=unresolved))
    fields = ['dataset','round','branch','chr','start','end','window','blocks','sample_count','denominator','sample_ratio','length_ratio','status','qualifies']
    write_tsv(output / 'indices.all_rounds.tsv', fields, all_rows)
    retained = list(records.values())
    write_tsv(output / 'indices.tsv', fields, retained)
    qualifying = [r for r in retained if r['qualifies']]
    write_tsv(output / 'qualifying_windows.tsv', fields, qualifying)
    write_tsv(output / 'input_completion.tsv', ['round','branch','chr','state','indexed_windows','summary_windows','unresolved_candidates'], audit)
    write_tsv(output / 'pending_windows.tsv', ['round','branch','chr','window','start','end'], pending)
    masks = defaultdict(list)
    for line in Path(plan['centromeres']).read_text().splitlines():
        if not line.strip() or line.startswith('#'):
            continue
        c, a, b = line.split()[:3]
        masks[c.split('#')[-1]].append((int(a), int(b)))
    bed = defaultdict(list)
    for row in qualifying:
        bed[row['chr']].append((row['start'], row['end']))
    final = []
    for chrom in plan['chromosomes']:
        final.extend((chrom, a, b) for a,b in merge(subtract(merge(bed[chrom]), merge(masks[chrom]))))
    (output / (plan['dataset'] + '.complex')).write_text(''.join(f'{c}\t{a}\t{b}\n' for c,a,b in final))
    # Branch tables remain separate until the final genomic interval union.
    for branch in plan.get('table_branches', plan['branches']):
        write_tsv(output / ('indices.' + branch + '.tsv'), fields, [r for r in retained if r['branch'] == branch])
    (output / 'report.json').write_text(json.dumps(dict(dataset=plan['dataset'], regions=len(final),
        total_bp=sum(b-a for _,a,b in final), retained_windows=len(retained), qualifying_windows=len(qualifying),
        replacement_counts=dict(replacements), pending_windows=len(pending),
        unresolved_candidates_by_round={label: sum(r['unresolved_candidates'] for r in audit if r['round'] == label)
            for label in dict.fromkeys(s['round'] for s in plan['sources'])},
        policy='later round replaces branch/window before filtering; complete and (blocks>=5 OR col6/denominator<=0.95 OR length_ratio<=0.95); expanded coordinates; merge overlapping/touching main and refine/repair; subtract centromeres; merge again',
        plan=plan), indent=2) + '\n')

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--plan', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    collect(json.loads(Path(args.plan).read_text()), Path(args.output))
