#!/usr/bin/env python3
import argparse
from pathlib import Path
import re
p = argparse.ArgumentParser()
p.add_argument('gfa', type=Path)
p.add_argument('out', type=Path)
p.add_argument('--region', default='NPHP1#0#x:0-1000000000')
a = p.parse_args()
region = a.region
root = a.out
for d in ('GFA', 'filt_out_PATH', 'log', 'summ_chain'):
    (root / d).mkdir(parents=True, exist_ok=True)
nodes = set()
paths = []
with a.gfa.open() as f:
    for line in f:
        parts = line.rstrip('\n').split('\t')
        if parts[0] == 'S':
            if not parts[1].isdigit() or parts[2] == '*':
                raise ValueError('Scripts require numeric segment IDs and sequences')
            nodes.add(parts[1])
        elif parts[0] == 'P':
            if len(parts) < 4 or '@' in parts[1]:
                raise ValueError('Unexpected P record: ' + parts[1])
            if parts[3] != '*' and any(overlap != '0M' for overlap in parts[3].split(',')):
                raise ValueError('Nonzero path overlaps are unsupported: ' + parts[1])
            steps = parts[2].split(',')
            if not all(re.fullmatch(r'\d+[+-]', step) for step in steps):
                raise ValueError('Unexpected path steps: ' + parts[1])
            paths.append(parts)
if not paths or len({p[1] for p in paths}) != len(paths):
    raise ValueError('Missing paths or duplicate path IDs')
with (root / 'filt_out_PATH' / (region + '.path.dou.bef')).open('w') as out:
    for row in paths:
        steps = row[2].split(',')
        missing = {s[:-1] for s in steps} - nodes
        if missing: raise ValueError(f'{row[1]} references missing nodes: {list(missing)[:5]}')
        fields = row[1].split('#')
        sample, hap = fields[:2] if len(fields) == 3 else (row[1], '0')
        out.write('\t'.join([str(len(steps)-1), row[1], row[2], row[3], region, sample, hap, sample+'_'+hap])+'\n')
(root/'GFA'/'Sregional.node').write_text(''.join(f'S\t{node}\t{region}\t{region}\n' for node in sorted(nodes, key=int)))
(root/'STA.END').write_text(region+'\t0\t1000000000\tx\n')
(root/'lar.STA').write_text('')
(root/'centromere.placeholder.bed').write_text('x\t2000000000\t2000000001\tplaceholder\n')
link = root/'GFA'/(region+'.final.gfa')
if not link.exists(): link.symlink_to(a.gfa.resolve())
(root/'input_counts.txt').write_text(f'segments\t{len(nodes)}\npaths\t{len(paths)}\n')
print(f'Prepared {len(paths)} paths and {len(nodes)} segments')
