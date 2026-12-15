"""Build a temporary dense length lookup from original GFA S records."""
import argparse
import json
from pathlib import Path
import numpy as np

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--segments',required=True);p.add_argument('--output',required=True)
a=p.parse_args();source=Path(a.segments);output=Path(a.output)
lengths=np.zeros(1<<20,dtype=np.uint32);count=0;maximum=0
with source.open('rb') as handle:
    for line in handle:
        z=line.rstrip(b'\r\n').split(b'\t',3)
        if z[0]!=b'S':continue
        node=int(z[1]);size=len(z[2])
        if not size or z[2]==b'*':raise ValueError('Expected explicit S sequence')
        if node>=len(lengths):
            new=np.zeros(max(1<<(node.bit_length()),len(lengths)*2),dtype=np.uint32)
            new[:len(lengths)]=lengths;lengths=new
        lengths[node]=size;maximum=max(maximum,node);count+=1
        if count%1000000==0:print('segments',count,flush=True)
output.parent.mkdir(parents=True,exist_ok=True);np.save(output,lengths[:maximum+1])
output.with_suffix('.json').write_text(json.dumps(dict(source=str(source.resolve()),records=count,max_node_id=maximum,source_size=source.stat().st_size,source_mtime_ns=source.stat().st_mtime_ns,definition='S sequence length excluding optional tags and line terminators'),indent=2)+'\n')
