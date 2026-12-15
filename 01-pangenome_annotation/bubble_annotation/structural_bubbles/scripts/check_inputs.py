#!/usr/bin/env python3
"""Validate the portable BUB input contract without running graph calculations."""
import argparse
import copy
import json
from pathlib import Path
import tempfile
import yaml
from configuration import load_config, prepare, source_files

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--config',required=True)
a=parser.parse_args()
p=Path(a.config).resolve()
try:
    cfg=load_config(yaml.safe_load(p.read_text()),p.parent,Path(__file__).resolve().parents[1])
    if cfg['input_mode']=='raw':
        for source in source_files(cfg):
            if not Path(source).is_file():raise ValueError('Missing raw input: '+source)
    else:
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
