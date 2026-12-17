"""Opt-in, exact-result INS experiments; never truncate evidence."""
import csv
import hashlib
import json
import os
import sqlite3
import time
from collections import defaultdict
from pathlib import Path
import fcntl


def indexed_nodes(path, wanted, cache_dir):
    path = Path(path).resolve()
    stat = path.stat()
    key = hashlib.sha256(f'{path}:{stat.st_size}:{stat.st_mtime_ns}:v1'.encode()).hexdigest()
    root = Path(cache_dir); root.mkdir(parents=True, exist_ok=True)
    database = root / (key + '.sqlite')
    with (root / (key + '.lock')).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not database.exists():
            temporary = root / (key + f'.{os.getpid()}.tmp')
            db = sqlite3.connect(temporary)
            try:
                db.execute('CREATE TABLE nodes(node TEXT,sample TEXT,contig TEXT,start INTEGER,end INTEGER,strand TEXT)')
                def records():
                    with path.open() as stream:
                        for number, line in enumerate(stream, 1):
                            fields = line.rstrip('\r\n').split('\t')
                            if len(fields) != 9:
                                raise ValueError(f'{path}:{number}: expected nine columns')
                            _, _, _, contig, lo, hi, sample, node, strand = fields
                            lo, hi = int(lo), int(hi)
                            if lo < 0 or hi <= lo or strand not in ('>', '<'):
                                raise ValueError(f'{path}:{number}: invalid node coordinates')
                            yield node, sample, contig, lo, hi, strand
                db.executemany('INSERT INTO nodes VALUES(?,?,?,?,?,?)', records())
                db.execute('CREATE INDEX node_lookup ON nodes(node)'); db.commit()
            finally:
                db.close()
            after = path.stat()
            if (stat.st_size, stat.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
                temporary.unlink(); raise ValueError('BED changed during indexing')
            temporary.replace(database)
    result = defaultdict(set)
    db = sqlite3.connect(f'file:{database}?mode=ro', uri=True)
    try:
        nodes = sorted(wanted)
        for offset in range(0, len(nodes), 500):
            chunk = nodes[offset:offset + 500]
            query = 'SELECT node,sample,contig,start,end,strand FROM nodes WHERE node IN (' + ','.join('?' for _ in chunk) + ')'
            for node, *hit in db.execute(query, chunk):
                result[node].add(tuple(hit))
    finally:
        db.close()
    return result


def batched_count(counter, rows, starts, ends, fasta, legacy, result, sample,
                  checkpoint_dir, batch_size=100, **options):
    """Atomic batches, with original row indices restored on reload."""
    normalized_rows = [{str(key): value for key, value in row.items()} for row in rows]
    signature = hashlib.sha256(json.dumps([sample, normalized_rows, starts, ends, options, os.environ.get("PANVNTR_MOTIF")], sort_keys=True).encode())
    for path in (Path(fasta), Path(str(fasta) + '.fai'), Path(legacy)/'process_otherpos2.py', Path(legacy)/'vnre_fun_moti.py', Path(__file__), Path(__file__).with_name('ins_cn_fast.py'), Path(counter.__code__.co_filename)):
        stat = path.stat(); signature.update(f'{path.resolve()}:{stat.st_size}:{stat.st_mtime_ns}'.encode())
    root = Path(checkpoint_dir) / signature.hexdigest(); root.mkdir(parents=True, exist_ok=True)
    calls, metadata = [], []
    for offset in range(0, len(rows), batch_size):
        count = min(batch_size, len(rows) - offset)
        checkpoint = root / f'{offset}-{count}.json'
        with checkpoint.with_suffix('.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if checkpoint.exists():
                saved = json.loads(checkpoint.read_text())
                if len(saved['calls']) != count or len(saved['metadata']) != count:
                    raise ValueError('Invalid CN checkpoint')
                print('CN_BATCH_REUSED', offset, count, flush=True)
            else:
                batch = [{**row, 'corres_path': i} for i, row in enumerate(rows[offset:offset + count])]
                lo = {i: starts[offset + i] for i in range(count)}
                hi = {i: ends[offset + i] for i in range(count)}
                begin = time.monotonic()
                c, m = counter(batch, lo, hi, fasta, legacy, result, sample, **options)
                if len(c) != count or len(m) != count:
                    raise ValueError('CN batch count mismatch')
                saved = {'calls': c, 'metadata': [[index + offset, forward, reverse] for index, forward, reverse in m]}
                temporary = checkpoint.with_suffix(f'.{os.getpid()}.tmp')
                temporary.write_text(json.dumps(saved)); temporary.replace(checkpoint)
                print('CN_BATCH_COMPLETE', json.dumps(dict(offset=offset,count=count,seconds=round(time.monotonic()-begin,3),loci=[row['1'] for row in batch],motif_lengths=[len(row['5']) for row in batch],window_lengths=[hi[i]['window']-lo[i]['window'] for i in range(count)])), flush=True)
        calls.extend(saved['calls']); metadata.extend(saved['metadata'])
    return calls, metadata


def deduplicated_count(counter, rows, starts, ends, fasta, legacy, result, sample,
                       checkpoint_dir=None, batch_size=100, **options):
    """Share only identical counting inputs; expand back to every original TR."""
    unique, lo, hi, indices, lookup = [], {}, {}, [], {}
    for index, row in enumerate(rows):
        # Only the two locus labels and bookkeeping index are not biological
        # inputs. All other fields, including exact motif spelling, are keyed.
        biological = {str(k):v for k,v in row.items() if k not in (0,'1','corres_path')}
        key = json.dumps([biological,starts[index],ends[index]],sort_keys=True)
        if key not in lookup:
            identity = len(unique); lookup[key] = identity
            unique.append({**row,'corres_path':identity})
            lo[identity],hi[identity] = starts[index],ends[index]
        indices.append(lookup[key])
    print('IDENTICAL_WINDOWS',json.dumps(dict(total=len(rows),unique=len(unique),reused=len(rows)-len(unique))),flush=True)
    if checkpoint_dir:
        calls,metadata = batched_count(counter,unique,lo,hi,fasta,legacy,result,sample,checkpoint_dir,batch_size,**options)
    else:
        calls,metadata = counter(unique,lo,hi,fasta,legacy,result,sample,**options)
    if len(calls)!=len(unique) or len(metadata)!=len(unique):
        raise ValueError('Deduplicated counter length mismatch')
    expanded, meta = [], []
    for index, identity in enumerate(indices):
        call = list(calls[identity]); row = rows[index]
        if not (len(call)==13 or (len(call)==14 and isinstance(call[-1],dict))) or metadata[identity][0]!=identity:
            raise ValueError('Unexpected legacy CN output layout')
        # Restore all legacy record identity columns, not merely CN.
        call[0],call[1],call[9] = str(index),str(row[0]),str(row['1'])
        expanded.append(call)
        meta.append([index,*metadata[identity][1:]])
    return expanded,meta
