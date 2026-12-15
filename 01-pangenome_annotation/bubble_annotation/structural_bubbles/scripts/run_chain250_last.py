"""Run only the block stage in an isolated workspace, then collect summaries."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

p = argparse.ArgumentParser()
p.add_argument('--source', required=True)
p.add_argument('--work', required=True)
p.add_argument('--script', required=True)
p.add_argument('--python', required=True)
p.add_argument('--cen', required=True)
p.add_argument('--chr', required=True)
p.add_argument('--f', type=int, required=True)
p.add_argument('--s', type=int, default=1000)
p.add_argument('--span', type=int, default=250)
p.add_argument('--threads', type=int, default=5)
a = p.parse_args()
source, work = Path(a.source).resolve(), Path(a.work).resolve()
work.mkdir(parents=True, exist_ok=True)
if not source.is_dir():
    raise FileNotFoundError(source)
identity = {'source': str(source), 'script_sha256': hashlib.sha256(Path(a.script).read_bytes()).hexdigest(),
            'f': a.f, 's': a.s, 'max_chain_span': a.span, 'chromosome': a.chr,
            'cen': str(Path(a.cen).resolve()), 'indices': {}}
for name in ('STA.END', 'lar.STA'):
    q = source / name
    identity['indices'][name] = {'size': q.stat().st_size, 'mtime_ns': q.stat().st_mtime_ns} if q.exists() else None
state = work / 'parameters.json'
if state.exists() and json.loads(state.read_text()) != identity:
    raise RuntimeError('Inputs/code/parameters changed: use a new --directory; existing summaries must not be mixed.')
state.write_text(json.dumps(identity, indent=2) + '\n')
for name in ('STA.END', 'lar.STA'):
    q = source / name
    if q.exists():
        shutil.copy2(q, work / name)
    else:
        (work / name).write_text('')
for name in ('GFA', 'filt_out_PATH', 'log'):
    link = work / name
    if not link.is_symlink():
        link.symlink_to(source / name, target_is_directory=True)
# Match the block script's coordinate de-duplication and centromere selection.
centromeres = [line.split() for line in Path(a.cen).read_text().splitlines() if line.strip() and line.split()[0] == a.chr]
if not centromeres:
    raise ValueError('No centromere row for ' + a.chr)
cs, ce = map(int, centromeres[0][1:3])
regions = {}
for name in ('STA.END', 'lar.STA'):
    seen = set()
    for line in (work / name).read_text().splitlines():
        z = line.split()
        if len(z) < 3:
            continue
        start, end = int(z[1]), int(z[2])
        if (start, end) in seen:
            continue
        seen.add((start, end))
        if not (start >= cs and end <= ce):
            regions[z[0]] = (start, end)
out = work / 'summ_chain250'
out.mkdir(exist_ok=True)
if regions:
    cmd = [a.python, '-u', a.script, '--f', str(a.f), '--s', str(a.s), '--t', str(a.threads),
           '--chr', a.chr, '--cen', str(Path(a.cen).resolve()), '--max-chain-span', str(a.span),
           '--outdir', 'summ_chain250', '--progress-seconds', '60']
    print('COMMAND', json.dumps(cmd), flush=True)
    subprocess.run(cmd, cwd=work, check=True)
rows, issues, status_counts = [], [], {}
for rid, (start, end) in regions.items():
    summary = out / ('@{}@{}@{}_summary.txt'.format(a.f, a.s, rid))
    sta = out / ('{}@{}@{}@_sta_fre.txt'.format(rid, a.f, a.s))
    if not summary.exists():
        pathdir = source / 'filt_out_PATH'
        missing_path = not any((pathdir / (rid + suffix)).exists() for suffix in ('.path.dou.bef', '.dup.path.dou.bef'))
        reason = 'missing_filtered_path' if missing_path else 'missing_summary'
        issues.append((rid, reason))
        continue
    z = summary.read_text().split()
    if len(z) != 3 or z[0] != rid:
        raise ValueError('Invalid summary: ' + str(summary))
    status_counts[z[2]] = status_counts.get(z[2], 0) + 1
    if sta.exists():
        t = sta.read_text().split()
        if len(t) != 5 or t[0] != rid:
            raise ValueError('Invalid sample statistics: ' + str(sta))
    else:
        t = [rid, '', '', '', 'missing_stats']
        issues.append((rid, 'missing_sample_statistics'))
    rows.append((start, end, z + t))
(work / 'summ.txt').write_text(''.join('\t'.join(z) + '\n' for _, _, z in sorted(rows)))
(work / 'regions.tsv').write_text('region\tstart\tend\n' + ''.join('{}\t{}\t{}\n'.format(r, *v) for r, v in sorted(regions.items(), key=lambda x: x[1])))
(work / 'issues.tsv').write_text('region\tissue\n' + ''.join('{}\t{}\n'.format(*v) for v in issues))
report = dict(identity, selected_regions=len(regions), summary_rows=len(rows), status_counts=status_counts,
              issues=len(issues), state='no_input_regions' if not regions else 'completed',
              absent_indices=[k for k, v in identity['indices'].items() if v is None])
(work / 'manifest.json').write_text(json.dumps(report, indent=2) + '\n')
# A known absent filtered PATH is reported; unexplained missing outputs fail the job.
if any(reason in ('missing_summary', 'missing_sample_statistics') for _, reason in issues):
    raise RuntimeError('Unexplained missing outputs; see ' + str(work / 'issues.tsv'))
(work / 'done.OK').write_text(report['state'] + '\n')
print(json.dumps(report), flush=True)
