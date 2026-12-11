#!/usr/bin/env python3
"""Check configured Python modules, external tools and R dplyr without modifying an environment."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import yaml
from configuration import load_config

p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',required=True);a=p.parse_args()
f=Path(a.config).resolve()
try: cfg=load_config(yaml.safe_load(f.read_text()),f.parent,Path(__file__).resolve().parents[1])
except (OSError,ValueError) as error:p.exit(2,str(error)+'\n')
env=dict(os.environ)
dirs=[str(Path(cfg['execution']['gfabase']).parent)] if os.path.isabs(cfg['execution']['gfabase']) else []
env['PATH']=os.pathsep.join(dict.fromkeys(dirs))+os.pathsep+env.get('PATH','')
modules=['yaml','pandas','numpy','polars','scipy','sklearn','networkx','pyranges','Bio','pysam','edlib','lmdb','msgpack','psutil','seaborn']
code='import importlib.util,json; print(json.dumps({n:importlib.util.find_spec(n) is not None for n in '+repr(modules)+'}))'
try:
    result=subprocess.run([cfg['execution']['python'],'-c',code],env=env,text=True,capture_output=True,check=True)
    python_modules=json.loads(result.stdout)
except (OSError,subprocess.CalledProcessError,json.JSONDecodeError) as error:p.exit(2,'Configured Python could not be checked: '+str(error)+'\n')
tools={name:shutil.which(command,path=env['PATH']) for name,command in dict(gfabase=cfg['execution']['gfabase'],Rscript=cfg['execution']['Rscript'],bedtools='bedtools',bash='bash',awk='awk',sort='sort',less='less').items()}
if cfg['input_mode']=='raw':
    tools['bcftools']=shutil.which(cfg['execution']['bcftools'],path=env['PATH'])
r_ok=False
if tools['Rscript']:
    r=subprocess.run([tools['Rscript'],'-e','suppressPackageStartupMessages(library(dplyr))'],env=env,text=True,capture_output=True)
    r_ok=r.returncode==0
report=dict(python_modules=python_modules,tools=tools,r_dplyr=r_ok)
print(json.dumps(report,indent=2))
sys.exit(0 if all(python_modules.values()) and all(tools.values()) and r_ok else 1)
