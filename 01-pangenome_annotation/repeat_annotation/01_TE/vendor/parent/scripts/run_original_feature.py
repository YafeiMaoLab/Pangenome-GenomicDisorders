
#!/usr/bin/env python3
"""Run the user's unchanged feature_1.r inside isolated per-sample work directory."""
import argparse
import os
import shutil
import subprocess
import time
import sys
from pathlib import Path

def main():
    p = argparse.ArgumentParser()
    for arg in ('sample','prefix','ref','clean','alsim','no-cov','original-r','work','output'):
        p.add_argument('--'+arg, required=True)
    p.add_argument('--rscript', default='Rscript')
    a = p.parse_args()
    start = time.monotonic()
    work = Path(a.work).resolve()
    work.mkdir(parents=True, exist_ok=True)
    def link(src, name):
        target = work / name
        if target.is_symlink() or target.is_file():
            target.unlink()
        elif target.exists():
            raise RuntimeError(f'Unexpected directory at {target}')
        target.symlink_to(Path(src).resolve())
    # The original R script reads RM_TE_fixed.bed and writes its own deldup copy.
    # Its output files therefore stay inside the isolated work directory.
    link(a.clean, 'RM_TE_fixed.bed')
    link(a.alsim, a.sample+'.alsim.TE.END')
    link(a.no_cov, 'no_cov.ID')
    print(f'[feature] start sample={a.sample} work={work}',flush=True)
    # Preserve the original R source and its arguments; report a heartbeat
    # without inventing an ETA for the original script's internal phases.
    proc = subprocess.Popen([a.rscript,str(Path(a.original_r).resolve()),a.prefix,a.sample,str(Path(a.ref).resolve())],cwd=work)
    while True:
        try:
            status=proc.wait(timeout=30)
            break
        except subprocess.TimeoutExpired:
            print(f'[feature] RUNNING sample={a.sample} elapsed={time.monotonic()-start:.0f}s ETA=unknown_original_R',flush=True)
    if status:
        raise subprocess.CalledProcessError(status,proc.args)
    source = work / 'anno.out'
    if not source.is_file():
        raise RuntimeError(f'Original R completed but anno.out is absent in {work}')
    dst = Path(a.output).resolve()
    dst.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(source,dst)
    sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'scripts'))
    from decision_evidence import save_decision_evidence
    save_decision_evidence(work / 'contig_feature/result', dst.parent / 'decision_evidence')
    print(f'[feature] output={dst} elapsed={time.monotonic()-start:.1f}s',flush=True)

if __name__=='__main__':
    main()
