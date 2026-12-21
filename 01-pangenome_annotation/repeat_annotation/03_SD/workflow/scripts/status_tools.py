import bisect
import csv
import pickle
import re
from collections import Counter, defaultdict
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory

INTEGER_RE = re.compile(r'[0-9]+(?:\.0+)?')

def integer(text):
    text = text.strip()
    if not INTEGER_RE.fullmatch(text):
        raise ValueError('Not a nonnegative integer coordinate: ' + repr(text))
    return int(text.split('.')[0])

def merged(intervals):
    out = []
    for start, end in sorted(intervals):
        if out and start <= out[-1][1]:
            out[-1] = (out[-1][0], max(end, out[-1][1]))
        else:
            out.append((start, end))
    return out

def contains(intervals, start, end):
    i = bisect.bisect_right(intervals, (start, float('inf'))) - 1
    return i >= 0 and intervals[i][0] <= start and intervals[i][1] >= end

def read_names(files):
    names = {}
    for path in files:
        with open(path, encoding='utf-8-sig') as f:
            for line in f:
                if not line.strip() or line.startswith('#'):
                    continue
                name, value = line.split()
                if '#' not in value:
                    sample, hap = value.rsplit('_', 1)
                    value = sample + '#' + hap
                folded = name.casefold()
                if folded in names and names[folded] != value:
                    raise ValueError('Conflicting name map: ' + name)
                names[folded] = value
    return names

def read_status(path):
    with open(path, newline='', encoding='utf-8-sig') as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames or []
        if not {'A', 'B', 'status'}.issubset(fields):
            raise ValueError('Missing A/B/status columns: ' + str(path))
        rows = {}
        for row in reader:
            pair = tuple(sorted((row['A'], row['B'])))
            if pair in rows:
                raise ValueError('Multiple rows for the same anchor pair: ' + str(path))
            if not row['status'].strip():
                raise ValueError('Empty status in ' + str(path))
            rows[pair] = row
    return fields, rows

def same_passing_locus(left, right):
    if left['orient'] != right['orient']:
        return False
    for x, y in ((right['a'], right['b']), (right['b'], right['a'])):
        a, b = left['a'], left['b']
        if a[0] != x[0] or b[0] != y[0]:
            continue
        if (max(a[1],x[1]) < min(a[2],x[2])
                and max(b[1],y[1]) < min(b[2],y[2])):
            return True
    return False

def recheck_original_dups(status_path, existing):
    from sd_status_classifier import classify
    wanted={pair for pair,row in existing.items() if row['status']=='DUP'}
    if not wanted:return {}
    path=Path(status_path)
    suffix='.anchor_status.csv'
    if not path.name.endswith(suffix):raise ValueError('Expected *.anchor_status.csv: '+str(path))
    related=path.with_name(path.name[:-len(suffix)]+'.related.csv')
    if not related.is_file():raise FileNotFoundError('DUP recheck requires '+str(related))
    records=defaultdict(list)
    with related.open(newline='',encoding='utf-8-sig') as f:
        reader=csv.DictReader(f)
        required={'A','B','A_sim','B_sim','reflenratio','quelenratio',
                  'ref_chr','ref_start','ref_end','que_chr','que_start','que_end','orient'}
        if not required.issubset(reader.fieldnames or []):raise ValueError('Missing DUP recheck columns: '+str(related))
        for row in reader:
            pair=tuple(sorted((row['A'],row['B'])))
            if pair in wanted:records[pair].append(row)
    final={}
    for pair in sorted(wanted):
        if not records[pair]:raise ValueError('Original DUP has no raw records in '+str(related)+': '+repr(pair))
        final[pair]=classify(records[pair])['status']
    print(f'[DUP RECHECK] {related}: checked={len(final)}, '+str(dict(Counter(final.values()))),flush=True)
    return final


def summarize(args):
    with open(args.bundle, 'rb') as f:
        bundle = pickle.load(f)
    samples = sorted(bundle['samples'])
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    counts = defaultdict(Counter)
    with TemporaryDirectory(prefix='matrix_', dir=outdir) as temporary:
        shards = []
        for offset in range(0, len(samples), 32):
            batch = samples[offset:offset + 32]
            shard = Path(temporary) / f'{offset}.csv'
            shards.append(shard)
            with ExitStack() as stack:
                readers = [csv.DictReader(stack.enter_context(open(
                    outdir / 'samples' / (sample + '.completed.csv'),
                    newline='', encoding='utf-8'))) for sample in batch]
                output = csv.writer(stack.enter_context(open(shard, 'w', newline='', encoding='utf-8')))
                output.writerow(['A', 'B'] + batch)
                for pair in bundle['pairs']:
                    states = []
                    for sample, reader in zip(batch, readers):
                        row = next(reader, None)
                        if row is None or tuple(sorted((row['A'], row['B']))) != pair:
                            raise ValueError('Unexpected sample row order: ' + sample)
                        states.append(row['status'])
                        counts[sample][row['status']] += 1
                    output.writerow(list(pair) + states)
                if any(next(reader, None) is not None for reader in readers):
                    raise ValueError('Unexpected extra rows in completed sample file')
        with ExitStack() as stack:
            readers = [csv.reader(stack.enter_context(open(p, newline='', encoding='utf-8'))) for p in shards]
            for reader in readers:
                next(reader)
            matrix = csv.writer(stack.enter_context(open(outdir / 'all_samples.anchor_status.csv', 'w', newline='', encoding='utf-8')))
            summary = csv.writer(stack.enter_context(open(outdir / 'pair_status_counts.csv', 'w', newline='', encoding='utf-8')))
            matrix.writerow(['A', 'B'] + samples)
            labels = ['PASS', 'MERGED', 'DUP', 'FAIL', '.']
            labels += sorted({state for count in counts.values() for state in count} - set(labels))
            summary.writerow(['A', 'B'] + ['n_' + ('DOT' if x == '.' else x) for x in labels])
            for pair in bundle['pairs']:
                states = []
                for reader in readers:
                    row = next(reader)
                    if tuple(row[:2]) != pair:
                        raise ValueError('Matrix shard pair mismatch')
                    states.extend(row[2:])
                matrix.writerow(list(pair) + states)
                c = Counter(states)
                summary.writerow(list(pair) + [c[x] for x in labels])
    with open(outdir / 'status_counts.csv', 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['sample'] + labels)
        for sample in samples:
            w.writerow([sample] + [counts[sample][x] for x in labels])
    with open(outdir / 'missing_pair_checks.csv', 'w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f)
        writer.writerow(CHECK_HEADER)
        for sample in samples:
            with open(outdir / 'checks' / (sample + '.csv'), newline='', encoding='utf-8') as d:
                reader = csv.reader(d)
                if next(reader) != CHECK_HEADER:
                    raise ValueError('Unexpected detail header: ' + sample)
                writer.writerows(reader)
    print('Matrix samples:', len(samples), 'pairs:', len(bundle['pairs']), flush=True)
