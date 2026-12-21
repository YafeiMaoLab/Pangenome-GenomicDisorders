#!/usr/bin/env python3
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import fcntl
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from datetime import datetime


def atomic_json(path, data):
    temporary = path.with_suffix('.tmp')
    with temporary.open('w') as handle:
        json.dump(data, handle)
        handle.flush(); os.fsync(handle.fileno())
    os.replace(temporary, path)


def log(stage, done, total, start, initial=0):
    elapsed = time.monotonic()-start
    speed = (done-initial)/max(elapsed, .001)
    eta = (total-done)/speed if speed > 0 else None
    percent = done/max(total, 1)
    print(f'[{datetime.now().isoformat(timespec="seconds")}] {stage} '
          f'[{"#"*int(percent*25):25s}] {percent*100:.2f}% {done:,}/{total:,} '
          f'rate={speed:.2f} {"bytes/s" if stage=="INGEST" else "buckets/s"} '
          f'ETA={int(eta) if eta is not None else "?"}s', flush=True)


def encode(fields):
    stream = io.StringIO(newline='')
    csv.writer(stream, delimiter='\t', lineterminator='\n').writerow(fields)
    return stream.getvalue()


def export_bucket(number, state, sort_memory):
    source = state/f'bucket_{number:04d}.tsv'
    done = state/f'bucket_{number:04d}.done'
    if done.exists():
        return number
    if not source.exists() or source.stat().st_size == 0:
        done.touch(); return number
    sorted_file = state/f'bucket_{number:04d}.sorted'
    temporary = state/f'bucket_{number:04d}.sorting'
    environment = dict(os.environ, LC_ALL='C')
    print(f'BUCKET {number}: sorting {source.stat().st_size/1024**2:.1f} MiB', flush=True)
    subprocess.run(['sort', '--stable', '--parallel=1', '-S', sort_memory,
                    '-T', str(state), '-t', '\t', '-k1,1', '-o', str(temporary), str(source)],
                   env=environment, check=True)
    os.replace(temporary, sorted_file)
    print(f'BUCKET {number}: sort complete; exporting regions', flush=True)
    previous = None
    handle = None
    output = state/f'bucket_{number:04d}.output.tmp'
    try:
        with sorted_file.open() as reader:
            for line in reader:
                region, content = line.split('\t', 1)
                if region != previous:
                    if handle:
                        handle.flush(); os.fsync(handle.fileno()); handle.close()
                        os.replace(output, previous+'.path.dou.bef')
                    previous = region
                    handle = output.open('w', newline='')
                handle.write(content)
        if handle:
            handle.flush(); os.fsync(handle.fileno()); handle.close(); handle = None
            os.replace(output, previous+'.path.dou.bef')
        done.touch()
        print(f'BUCKET {number}: export complete, checkpoint saved', flush=True)
        sorted_file.unlink()
    finally:
        if handle:handle.close()
    return number


def run(args):
    source = Path(args.i).resolve()
    stat = source.stat()
    signature = [str(source), stat.st_size, stat.st_mtime_ns]
    state = Path('.high_freseg_buckets').resolve()
    state.mkdir(exist_ok=True)
    lock = (state/'lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    manifest_file = state/'checkpoint.json'
    meta = json.loads(manifest_file.read_text()) if manifest_file.exists() else {
        'source':signature, 'buckets':args.buckets, 'offset':0, 'rows':0,
        'sizes':[0]*args.buckets, 'regions':[], 'ingested':False}
    if meta['source'] != signature or meta['buckets'] != args.buckets:
        raise ValueError('Input or bucket count changed; use a separate output directory')
    suffix = '_pathin.path'
    if args.make_marker and not source.name.endswith(suffix):
        raise ValueError('Marker requires input filename ending in _pathin.path')
    csv.field_size_limit(sys.maxsize)
    started = time.monotonic(); last = started; initial = meta['offset']
    print(f'STEP 1/3 INGEST source={source} resume={initial} workers={args.p} buckets={args.buckets}', flush=True)
    regions = dict.fromkeys(meta['regions'])
    if not meta['ingested']:
        files = []
        for i, size in enumerate(meta['sizes']):
            p = state/f'bucket_{i:04d}.tsv'
            if size and (not p.exists() or p.stat().st_size < size):
                raise ValueError(f'Missing/truncated committed bucket: {p}')
            handle = p.open('r+b' if p.exists() else 'w+b')
            handle.truncate(size); handle.seek(size); files.append(handle)
        buffers = [[] for _ in files]; buffered_bytes = 0
        def write_one(item):
            i, data = item
            if data:files[i].write(b''.join(data))
        with ThreadPoolExecutor(max_workers=args.p) as pool:
            def checkpoint(offset):
                nonlocal buffers, buffered_bytes
                list(pool.map(write_one, enumerate(buffers)))
                for handle in files:
                    handle.flush(); os.fsync(handle.fileno())
                meta.update(offset=offset, sizes=[h.tell() for h in files], regions=list(regions))
                atomic_json(manifest_file, meta)
                buffers = [[] for _ in files]; buffered_bytes = 0
            try:
                with source.open('rb') as reader:
                    reader.seek(initial)
                    for raw in reader:
                        if not raw.strip():continue
                        record = next(csv.reader([raw.decode().rstrip('\r\n')], delimiter='\t'))
                        if len(record) != 4 or record[0] != 'P':raise ValueError('Expected four-column P record')
                        parts = record[1].split('@',3)
                        if len(parts)<3 or not all(parts[:3]):raise ValueError('Invalid path ID')
                        region,sample,hap = parts[:3]
                        chrom,sep,interval = region.partition(':');bounds=interval.split('-')
                        if Path(region).name != region or not sep or len(bounds)!=2 or not all(x.isdigit() for x in bounds):
                            raise ValueError(f'Invalid region: {region}')
                        regions.setdefault(region,None)
                        if record[2] in ('','NA','NaN','nan','NULL','null','None'):raise ValueError('Missing nodes')
                        overlap='' if record[3] in ('NA','NaN','nan','NULL','null','None') else record[3]
                        content=encode([record[2].count(','),record[1],record[2],overlap,region,sample,hap,sample+'_'+hap])
                        data=(region+'\t'+content).encode()
                        bucket=int.from_bytes(hashlib.blake2b(region.encode(),digest_size=8).digest(),'big')%args.buckets
                        buffers[bucket].append(data);buffered_bytes+=len(data);meta['rows']+=1
                        if buffered_bytes>=args.buffer_mb*1024**2:
                            checkpoint(reader.tell())
                        if time.monotonic()-last>=args.progress_seconds:
                            log('INGEST',reader.tell(),stat.st_size,started,initial)
                            print(f'rows={meta["rows"]:,} regions={len(regions):,} durable_offset={meta["offset"]:,}',flush=True);last=time.monotonic()
                    checkpoint(reader.tell())
                meta['ingested']=True;atomic_json(manifest_file,meta)
            finally:
                for handle in files:handle.close()
    log('INGEST',stat.st_size,stat.st_size,started,initial)
    print('STEP 2/3: parallel stable sort + region export; completed buckets are skipped on restart',flush=True)
    completed=sum((state/f'bucket_{i:04d}.done').exists() for i in range(args.buckets))
    export_start=time.monotonic();export_initial=completed
    log('EXPORT',completed,args.buckets,export_start,export_initial)
    with ThreadPoolExecutor(max_workers=args.p) as pool:
        futures=[pool.submit(export_bucket,i,state,args.sort_memory) for i in range(args.buckets)
                 if not (state/f'bucket_{i:04d}.done').exists()]
        for future in as_completed(futures):
            future.result();completed+=1;log('EXPORT',completed,args.buckets,export_start,export_initial)
    print('STEP 3/3: publish original region index and completion marker',flush=True)
    tmp=state/'index.tmp'
    with tmp.open('w',newline='') as handle:
        writer=csv.writer(handle,delimiter='\t',lineterminator='\n')
        for region in regions:
            chrom,interval=region.split(':',1);start,end=interval.split('-');writer.writerow([chrom,start,end])
        handle.flush();os.fsync(handle.fileno())
    os.replace(tmp,'pathin.1k.sim.END.init')
    if args.make_marker:Path(source.name+'_delht.OK').touch()
    print(f'DONE rows={meta["rows"]:,} regions={len(regions):,} elapsed={time.monotonic()-started:.1f}s',flush=True)


def main():
    p=argparse.ArgumentParser(description='Split regions into chromosome buckets.')
    p.add_argument('--i',required=True);p.add_argument('--p',type=int,default=4)
    p.add_argument('--buckets',type=int,default=64);p.add_argument('--buffer-mb',type=int,default=64)
    p.add_argument('--sort-memory',default='64M');p.add_argument('--progress-seconds',type=float,default=10)
    p.add_argument('--make-marker',action='store_true');a=p.parse_args()
    if min(a.p,a.buckets,a.buffer_mb,a.progress_seconds)<=0:p.error('Numeric settings must be positive')
    run(a)

if __name__=='__main__':main()
