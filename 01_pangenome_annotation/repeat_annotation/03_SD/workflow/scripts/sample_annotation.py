#!/usr/bin/env python3
"""One RM and one TRF invocation per sample's remaining regions; reuse complete batches."""
import argparse,shutil
from pathlib import Path
from tasks import readjson,writejson,annotate,emit

def reusable(folder,fasta):
    files=[folder/'complete.json',folder/'regions.fa.out',folder/'trf.dat']
    if not all(p.is_file() for p in files):return False
    try:
        marker=readjson(files[0])
        return marker.get('complete') is True and Path(marker.get('fasta','')).resolve()==fasta.resolve() and files[0].stat().st_mtime_ns>=fasta.stat().st_mtime_ns
    except (OSError,ValueError):return False

def run(cfg,prepared,cached,out):
    manifest=readjson(prepared/'manifest.json')
    out.mkdir(parents=True,exist_ok=True)
    annotations=out/'annotations';annotations.mkdir(exist_ok=True)
    batches=[];pending=[]
    for bid in manifest['batches']:
        fasta=prepared/bid/'regions.fa';folder=cached/bid
        if reusable(folder,fasta):
            link=annotations/bid
            if link.is_symlink():
                if link.resolve()!=folder.resolve():raise RuntimeError('Cache link mismatch: '+str(link))
            elif link.exists():raise RuntimeError('Unexpected existing cache destination: '+str(link))
            else:link.symlink_to(folder.resolve(),target_is_directory=True)
            batches.append(bid)
        else:pending.append(fasta)
    emit('SAMPLE_PLAN','reused_batches',len(batches),'pending_batches',len(pending))
    if pending:
        inputs=out/'input';inputs.mkdir(exist_ok=True)
        fasta=inputs/'regions.fa';temp=inputs/'regions.fa.tmp'
        with temp.open('wb') as dest:
            for src in pending:
                with src.open('rb') as f:shutil.copyfileobj(f,dest)
        # Stable input mtime supports a resume after annotation finished but before final marker.
        import hashlib
        def digest(p):
            h=hashlib.sha256()
            with p.open('rb') as f:
                for block in iter(lambda:f.read(1048576),b''):h.update(block)
            return h.digest()
        if fasta.exists() and digest(fasta)==digest(temp):temp.unlink()
        else:temp.replace(fasta)
        folder=annotations/'sample_pending'
        if not reusable(folder,fasta):
            # Avoid stale success markers after an interrupted replacement run.
            (folder/'complete.json').unlink(missing_ok=True)
            annotate(cfg,fasta,folder)
        batches.append('sample_pending')
    manifest=dict(manifest,batches=batches)
    writejson(out/'manifest.json',manifest)
    writejson(out/'complete.json',dict(complete=True,reused_batches=len(batches)-(1 if pending else 0),pending_batches=len(pending),rm_trf_invocations=1 if pending else 0))
    emit('SAMPLE_COMPLETE',len(pending),'old batches combined into one RM/TRF input')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['config','prepared','cached','out']:p.add_argument('--'+name,required=True)
    a=p.parse_args();run(readjson(a.config),Path(a.prepared).resolve(),Path(a.cached).resolve(),Path(a.out).resolve())
