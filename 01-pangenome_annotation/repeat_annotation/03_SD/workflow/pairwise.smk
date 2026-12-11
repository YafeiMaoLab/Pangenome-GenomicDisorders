"""SD matrix backfill using directional pairwise coverage, without REF projection."""
from pathlib import Path
import json
import subprocess
from snakemake.exceptions import WorkflowError

# A complete CLI cohort config must not merge with the default APG config.
if not config.get('status_dirs'):
    configfile: 'config.yaml'
HERE = Path(workflow.basedir)
SCRIPT = str(HERE/'scripts/pipeline.py')
HELPER = str(HERE/'scripts/status_tools.py')
ALIASES = config.get('pair_key_aliases', {})
for source, target in ALIASES.items():
    if ALIASES.get(target, target) != target:
        raise WorkflowError('Non-idempotent/cyclic pair_key_aliases: '+source+' -> '+target+' -> '+ALIASES[target])

OUT = str(config.get('outdir','results_pairwise')).rstrip('/')
if not OUT:
    raise WorkflowError('Empty output directory')
if (Path(OUT)/'anchor_projection.tsv').exists() or (Path(OUT)/'bed_inventory.tsv').exists():
    raise WorkflowError('Use a new pairwise outdir; REF projection results must be preserved')
if (Path(OUT)/'cache/bundle.pkl').is_file():
    import pickle
    with open(Path(OUT)/'cache/bundle.pkl','rb') as cached:
        if pickle.load(cached).get('backfill_policy') != 'sd_directional_pairwise_v1':
            raise WorkflowError('Use a new pairwise outdir; old bundle policy is incompatible')
STATUS = {}
excluded = {s.casefold() for s in config.get('exclude_samples',[])}
for folder in config['status_dirs']:
    if not Path(folder).is_dir(): raise WorkflowError('Missing status directory: '+folder)
    for path in sorted(Path(folder).glob('*.anchor_status.csv')):
        sample = path.name[:-len('.anchor_status.csv')]
        if sample.casefold() in excluded: continue
        if sample in STATUS: raise WorkflowError('Duplicate status sample: '+sample)
        STATUS[sample] = str(path.resolve())
if config.get('sample_list'):
    import sys
    sys.path.insert(0,str(HERE/'scripts'))
    from sd_cohort import read_sample_list
    required=read_sample_list(config['sample_list'])
    absent=set(required)-set(STATUS)
    if absent: raise WorkflowError('Missing cohort status files: '+str(sorted(absent)))
    STATUS={sample:STATUS[sample] for sample in required}
if not STATUS: raise WorkflowError('No anchor_status inputs')
requested = config.get('samples',[])
if isinstance(requested,str):
    requested = [] if requested.strip().lower() in ('all','*','') else requested.split(',')
if not isinstance(requested,(list,tuple)): raise WorkflowError('Invalid samples')
SAMPLES = []
for name in requested or sorted(STATUS):
    matches = [s for s in STATUS if s.casefold() == str(name).strip().casefold()]
    if len(matches)!=1: raise WorkflowError('Unknown/ambiguous sample: '+str(name))
    SAMPLES.append(matches[0])
SAMPLES = sorted(set(SAMPLES))
ROOTS = config['pair_roots']
PAIRS = []
seen = set()
for root in ROOTS:
    if not Path(root).is_dir(): raise WorkflowError('Missing pair directory: '+root)
    for p in sorted(Path(root).glob('*.tsv')):
        if p.stem in seen: raise WorkflowError('Duplicate source pair key: '+p.stem)
        seen.add(p.stem); PAIRS.append(str(p.resolve()))
if not PAIRS: raise WorkflowError('No pair tables')
NAMES = config.get('cor_name_files',[])
BUNDLE = OUT+'/cache/bundle.pkl'
SOURCE = OUT+'/pairwise/source_checks/{source}'


def run_logged(command, log):
    Path(log).parent.mkdir(parents=True,exist_ok=True)
    with open(log,'w') as f:
        subprocess.run([str(x) for x in command],check=True,stdout=f,stderr=subprocess.STDOUT)


def source_inputs(wildcards):
    prepared = checkpoints.prepare.get()
    # Source identities depend on the cohort-wide union of SD anchors.
    import pickle
    with open(prepared.output.bundle,'rb') as f: bundle = pickle.load(f)
    return expand(SOURCE,source=sorted(bundle['sources']))

rule all:
    input:
        OUT+'/all_samples.anchor_status.csv',
        OUT+'/missing_pair_checks.csv',
        OUT+'/status_counts.csv',
        OUT+'/pair_status_counts.csv'

checkpoint prepare:
    input:
        script=SCRIPT,helper=HELPER,statuses=list(STATUS.values()),names=NAMES,pairs=PAIRS,
        cohort_list=([config["sample_list"]] if config.get("sample_list") else [])
    output:
        bundle=BUNDLE,samples=OUT+'/samples.tsv',anchors=OUT+'/anchor_sources.tsv'
    params:
        policy='sd_directional_pairwise_v1',targets=tuple(SAMPLES),
        aliases=json.dumps(config.get('pair_key_aliases',{}),sort_keys=True),
        native=config.get('native_reference_key','')
    resources: mem_mb=config.get('prepare_mem_mb',16000)
    log: OUT+'/logs/prepare.log'
    run:
        spec = dict(statuses=STATUS,target_samples=SAMPLES,pair_roots=ROOTS,
                    cor_name_files=NAMES,pair_key_aliases=config.get('pair_key_aliases',{}),
                    native_reference_key=config.get('native_reference_key'))
        specpath = Path(output.bundle).parent/'inputs.json'
        specpath.parent.mkdir(parents=True,exist_ok=True)
        specpath.write_text(json.dumps(spec,indent=2))
        run_logged([config.get('python','python3'),SCRIPT,'prepare','--spec',specpath,'--bundle',output.bundle],log[0])

rule check_source:
    input: bundle=BUNDLE,script=SCRIPT,helper=HELPER,pairs=PAIRS
    output: directory(SOURCE)
    resources: mem_mb=config.get('source_mem_mb',16000),sd_io=1
    log: OUT+'/logs/source/{source}.log'
    run:
        run_logged([config.get('python','python3'),SCRIPT,'source','--bundle',input.bundle,
                    '--source',wildcards.source,'--output',output[0]],log[0])

rule fill_sample:
    input:
        bundle=BUNDLE,sources=source_inputs,script=SCRIPT,helper=HELPER,
        status=lambda w:STATUS[w.sample],
        related=lambda w:([str(Path(STATUS[w.sample]).with_name(w.sample+'.related.csv'))]
                          if Path(STATUS[w.sample]).with_name(w.sample+'.related.csv').is_file() else [])
    output: rows=OUT+'/samples/{sample}.completed.csv',details=OUT+'/checks/{sample}.csv'
    resources: mem_mb=config.get('sample_mem_mb',4000),sd_io=1
    log: OUT+'/logs/{sample}.log'
    run:
        run_logged([config.get('python','python3'),SCRIPT,'fill','--bundle',input.bundle,
                    '--source-dir',OUT+'/pairwise/source_checks','--sample',wildcards.sample,
                    '--input',input.status,'--output',output.rows,'--details',output.details],log[0])

rule summarize:
    input:
        bundle=BUNDLE,script=SCRIPT,helper=HELPER,
        rows=expand(OUT+'/samples/{sample}.completed.csv',sample=SAMPLES),
        checks=expand(OUT+'/checks/{sample}.csv',sample=SAMPLES)
    output:
        matrix=OUT+'/all_samples.anchor_status.csv',details=OUT+'/missing_pair_checks.csv',
        counts=OUT+'/status_counts.csv',pair_counts=OUT+'/pair_status_counts.csv'
    resources: mem_mb=2000
    log: OUT+'/logs/summarize.log'
    run:
        run_logged([config.get('python','python3'),SCRIPT,'summarize','--bundle',input.bundle,
                    '--outdir',OUT],log[0])
