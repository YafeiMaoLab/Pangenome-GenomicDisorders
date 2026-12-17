"""Run one sample using the configured Python/tool environment."""
import argparse,json
from pathlib import Path
from driver import effective_refine
import tasks,sample_annotation

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--config',required=True);p.add_argument('--sample',required=True)
    a=p.parse_args();c=json.loads(Path(a.config).read_text());ref=effective_refine(c,Path(__file__).resolve().parents[2])
    out=Path(c['outdir'])/'refine'/a.sample
    tasks.screen(ref,ref['cohorts'][0],a.sample,out/'screen')
    tasks.prepare(ref,out/'screen',out/'prepared')
    sample_annotation.run(ref,out/'prepared',out/'cached',out/'sample_annotation')
    tasks.finish(ref,out/'screen',out/'sample_annotation',out/'sample_annotation/annotations',out/'final')
