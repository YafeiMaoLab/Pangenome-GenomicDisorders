#!/usr/bin/env python3
import argparse
import copy
import json
from pathlib import Path
import tempfile
import yaml
from configuration import load_config, prepare

parser=argparse.ArgumentParser(description='Validate structural bubble inputs.')
parser.add_argument('--config',required=True)
a=parser.parse_args()
p=Path(a.config).resolve()
try:
    cfg=load_config(yaml.safe_load(p.read_text()),p.parent,Path(__file__).resolve().parents[1])
    with tempfile.TemporaryDirectory(prefix='bub_check_') as scratch:
        checked=copy.deepcopy(cfg);checked['output_dir']=scratch
        prepare(checked)
    print(json.dumps(dict(dataset=cfg['dataset'],reference=cfg['reference'],
        samples=len(cfg['samples']),sample_denominator=cfg['index']['sample_denominator'],
        chromosomes=[c['chrom'] for c in cfg['chromosomes']],output_dir=cfg['output_dir'],
        block_algorithm=cfg['parameters']['block_algorithm'],refine=cfg['refine']['enabled'],
        input_mode=cfg['input_mode'],status='input_paths_and_layout_valid'),indent=2))
except (ValueError,OSError) as error:
    parser.exit(2,str(error)+'\n')
