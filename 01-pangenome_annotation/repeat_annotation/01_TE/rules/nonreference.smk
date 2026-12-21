"""One entry: iterative catalogue -> feature + reference -> pair refine -> AF."""
from pathlib import Path
import json
import os
import subprocess

HERE = Path(workflow.basedir).resolve()
SCRIPTS = HERE.parent / 'scripts/nonref'
ROOT = Path(config['nonref_root']).expanduser().resolve()
REFINE = Path(config['refine_root']).expanduser().resolve()
OUT = Path(config['output_dir']).expanduser().resolve()
TMP = OUT / '_tmp'
PYTHON = str(config.get('python', 'python3'))
RSCRIPT = str(config.get('rscript', 'Rscript'))
PAIR = Path(config['pair_file']).expanduser().resolve()
PAIR_ROOT = Path(config['pair_root']).expanduser().resolve()
REFBED = Path(config['reference_bed']).expanduser().resolve()
NAMES = [str(Path(p).expanduser().resolve()) for p in config['cor_name_files']]
FOUND = {p.parent.name: p.absolute() for p in ROOT.glob('*/nonref_candidate.bed')}
REFITER = Path(config.get('reference_iter') or config['chm13_iter']).expanduser().resolve()
REFSAMPLE = config.get('reference_sample') or config.get('chm13_sample') or REFITER.parent.name
REFTAG = '_reference_' + REFSAMPLE
EXCLUDED = set(config.get('exclude_population_targets', [])) | {REFSAMPLE}
SOURCES = config.get('source_samples', []) or sorted(set(FOUND)-EXCLUDED)
ORDER_FILE = config.get('sample_order_file', '')
if ORDER_FILE:
    order_path = Path(ORDER_FILE).expanduser()
    if not order_path.is_absolute(): order_path = HERE / order_path
    with open(order_path) as f:
        ordered = [line.strip() for line in f if line.strip() and not line.lstrip().startswith('#')]
    if len(ordered) != len(set(ordered)) or set(ordered) != set(SOURCES):
        raise ValueError('sample_order_file must list every selected source exactly once')
    SOURCES = ordered
TARGETS = config.get('target_samples', []) or sorted(set(FOUND)-EXCLUDED)
if (set(TARGETS) | set(SOURCES)) & EXCLUDED:
    raise ValueError('Reference directories must not be population sources/targets')
for label, samples in [('sources', SOURCES), ('targets', TARGETS)]:
    if not isinstance(samples, list) or not samples or len(samples) != len(set(samples)):
        raise ValueError('Need a nonempty unique list of '+label)
    if set(samples)-set(FOUND): raise ValueError('Missing candidate files for '+label)
    if any('/' in s or '\\' in s or '::' in s for s in samples):
        raise ValueError('Unsafe sample name')
BACKFILL = config.get('backfill_policy', 'direct_and_representative')
POLICY = config.get('refine_policy', 'require_pair_full')
DENOMINATOR = config.get('frequency_denominator', 'called')
if BACKFILL not in ('direct_only','direct_and_representative'):
    raise ValueError('Invalid backfill_policy')
if POLICY not in ('require_pair_full','annotate_only'):
    raise ValueError('Invalid refine_policy')
if DENOMINATOR not in ('called','all_targets'):
    raise ValueError('Invalid frequency_denominator')
if REFTAG in set(TARGETS) | set(SOURCES): raise ValueError('Reserved reference job name')
JOBS = TARGETS + [REFTAG]
def candidate(sample): return str(FOUND[sample])
def original_iter(sample): return str(REFINE/sample/(sample+'.sim.iter.END'))
def target_bed(sample):
    return str(OUT/'reference/TE.12col.bed') if sample == REFTAG else str(ROOT/sample/'RM_TE_clean.bed')
def target_iter(sample): return str(REFITER) if sample == REFTAG else original_iter(sample)
def target_name(sample): return REFSAMPLE if sample == REFTAG else sample
protected = [ROOT, REFINE, PAIR, PAIR_ROOT, REFBED, REFITER] + [Path(x) for x in NAMES]
if any(OUT == p or OUT in p.parents or p in OUT.parents for p in protected):
    raise ValueError('Output must be separate from input trees')
required = [PAIR,REFBED,REFITER,*map(Path,NAMES)]
required += [Path(original_iter(s)) for s in set(SOURCES) | set(TARGETS)]
required += [ROOT/s/'RM_TE_clean.bed' for s in TARGETS]
missing = [str(p) for p in required if not p.is_file()]
if missing: raise ValueError('Missing input files: '+str(missing))
if not PAIR_ROOT.is_dir() or not any(PAIR_ROOT.glob('*.tsv')):
    raise ValueError('Missing/empty pair_root')

CAT = str(OUT/'catalogue')
SOURCEBED = str(OUT/'catalogue/nonref.representatives.bed')
SMALLPAIR = str(OUT/'catalogue/pair.for_representatives.csv')
PREP = str(OUT/'prepared/{sample}')
FEATURE = str(OUT/'feature/{sample}')
ANNOTATION_CHECK = str(OUT/'annotation_check/{sample}')
SUPPLEMENT = str(OUT/'annotation_supplement/{sample}')
RAW = str(OUT/'raw/{sample}/TE_status.tsv.gz')
SPLIT = str(OUT/'pairwise/split_catalogue')
SOURCECHECK = str(OUT/'pairwise/source_checks/{source}')
PAIRWISE = str(OUT/'pairwise/samples/{sample}')
REFINED = str(OUT/'refined/{sample}/TE_status.refined.tsv.gz')
FREQUENCY = str(OUT/'frequency'/f'nonref.frequency.with_{REFSAMPLE}.tsv.gz')
SPEC = str(OUT/'inputs.resolved.json')

THRESHOLDS = config.get('thresholds', {})

def call(command, log, threads=1):
    Path(log).parent.mkdir(parents=True,exist_ok=True)
    TMP.mkdir(parents=True,exist_ok=True)
    env = os.environ.copy()
    env.update({'TE_' + k.upper(): str(v) for k, v in THRESHOLDS.items()})
    env.update(TMPDIR=str(TMP),TMP=str(TMP),TEMP=str(TMP),
               NONREF_THREADS=str(threads),OMP_NUM_THREADS=str(threads),
               OPENBLAS_NUM_THREADS='1',R_DATATABLE_NUM_THREADS=str(threads))
    with open(log,'w') as f:
        subprocess.run(list(map(str,command)),check=True,stdout=f,stderr=subprocess.STDOUT,env=env)

rule all:
    input:
        FREQUENCY,
        str(OUT/'summary/refined_counts.tsv'),
        str(OUT/'complete.json')

rule resolve_inputs:
    input:
        candidates=[candidate(s) for s in SOURCES],
        order=([str(order_path)] if ORDER_FILE else [])
    params: reference_name=REFSAMPLE,reference_iter=str(REFITER)
    output: SPEC
    run:
        Path(output[0]).parent.mkdir(parents=True,exist_ok=True)
        spec = dict(config)
        spec.update(source_samples=SOURCES,targets=TARGETS,nonref_root=str(ROOT),
                    refine_root=str(REFINE),pair_file=str(PAIR),pair_root=str(PAIR_ROOT),
                    backfill_policy=BACKFILL,refine_policy=POLICY,denominator=DENOMINATOR,
                    reference_sample=REFSAMPLE,reference_iter=str(REFITER),
                    reference_status_file=RAW.format(sample=REFTAG),
                    refined_files={s:REFINED.format(sample=s) for s in TARGETS})
        Path(output[0]).write_text(json.dumps(spec,indent=2))

rule iterative_catalogue:
    input:
        spec=SPEC,beds=[candidate(s) for s in SOURCES],pair=str(PAIR),
        iters=[original_iter(s) for s in SOURCES],
        script=str(SCRIPTS/'iterate_catalogue.py'),
        helper=[str(SCRIPTS/'nonref_target_workflow.py'),str(SCRIPTS/'nonref_pairwise_coverage.py')]
    params: thresholds=THRESHOLDS
    output: directory(CAT)
    resources: te_io=1,te_heavy=1
    log: str(OUT/'logs/catalogue.log')
    run:
        call([PYTHON,input.script,'--spec',input.spec,'--out-dir',output[0]],log[0])

rule reference_bed:
    input: bed=str(REFBED),script=str(SCRIPTS/'reference_tools.py')
    output: str(OUT/'reference/TE.12col.bed')
    resources: te_io=1
    log: str(OUT/'logs/reference_bed.log')
    run:
        call([PYTHON,input.script,'convert','--input',input.bed,'--output',output[0]],log[0])

rule prepare_target:
    input:
        catalogue=CAT,bed=lambda w:target_bed(w.sample),
        iter=lambda w:target_iter(w.sample),
        script=str(SCRIPTS/'nonref_target_workflow.py'),rscript=str(SCRIPTS/'nonref_feature_all.r')
    output: directory(PREP)
    resources: te_io=1
    log: str(OUT/'logs/prepare/{sample}.log')
    run:
        call([PYTHON,input.script,'--prepare-only','--source-bed',SOURCEBED,'--pair',SMALLPAIR,
              '--iter',input.iter,'--target-bed',input.bed,'--target-nonref',input.bed,
              '--target-sample',target_name(wildcards.sample),'--r-script',input.rscript,
              '--out-dir',output[0]],log[0])

rule feature_target:
    input:
        catalogue=CAT,prepared=PREP,bed=lambda w:target_bed(w.sample),
        script=str(SCRIPTS/'nonref_feature_all.r')
    params: thresholds=THRESHOLDS
    output: directory(FEATURE)
    threads: int(config.get('feature_threads',2))
    resources: te_heavy=1
    log: str(OUT/'logs/feature/{sample}.log')
    run:
        call([RSCRIPT,input.script,SOURCEBED,Path(input.prepared)/'source.check.tsv',
              Path(input.prepared)/'target.backfilled.iter.END',input.bed,output[0]],log[0],threads)

rule raw_status:
    input: feature=FEATURE,script=str(SCRIPTS/'reference_tools.py')
    output: RAW
    resources: te_io=1
    log: str(OUT/'logs/raw/{sample}.log')
    run:
        # Keep the original R anchor/annotation links, but avoid enormous duplicated target_ID tails.
        call([PYTHON,input.script,'finalize','--input',Path(input.feature)/'TE_status.tsv',
              '--sample',target_name(wildcards.sample),'--output',output[0]],log[0])

rule split_catalogue:
    input:
        catalogue=CAT,spec=SPEC,names=NAMES,
        pairs=sorted(str(p) for p in PAIR_ROOT.glob('*.tsv')),
        script=str(SCRIPTS/'nonref_pairwise_coverage.py')
    output: directory(SPLIT)
    resources: te_io=1
    log: str(OUT/'logs/pair_split.log')
    run:
        spec = dict(catalogue=SOURCEBED,sources=SOURCES,targets=TARGETS,
                    cor_name_files=NAMES,pair_root=str(PAIR_ROOT))
        specfile = OUT/'pairwise/spec.json'; specfile.parent.mkdir(parents=True,exist_ok=True)
        specfile.write_text(json.dumps(spec,indent=2))
        call([PYTHON,input.script,'split','--spec',specfile,'--output',output[0]],log[0])

rule pair_source:
    input:
        split=SPLIT,script=str(SCRIPTS/'nonref_pairwise_coverage.py'),
        pairs=sorted(str(p) for p in PAIR_ROOT.glob('*.tsv'))
    output: directory(SOURCECHECK)
    resources: te_io=1
    log: str(OUT/'logs/pair_source/{source}.log')
    run:
        call([PYTHON,input.script,'source','--split',input.split,'--sample',wildcards.source,
              '--evidence-limit',config.get('evidence_limit',10),'--output',output[0]],log[0])

rule pair_target:
    input:
        split=SPLIT,sources=expand(SOURCECHECK,source=SOURCES),status=RAW,
        script=str(SCRIPTS/'nonref_pairwise_coverage.py')
    output: directory(PAIRWISE)
    resources: te_io=1
    log: str(OUT/'logs/pair_target/{sample}.log')
    run:
        call([PYTHON,input.script,'annotate','--split',input.split,
              '--sources',OUT/'pairwise/source_checks','--sample',wildcards.sample,
              '--status',input.status,'--output',output[0]],log[0])

rule annotation_check:
    input: feature=FEATURE,prepared=PREP,catalogue=CAT,
        orientation=str(HERE.parent/'scripts/te_orientation.py'),
        evidence=str(HERE.parent/'scripts/decision_evidence.py'),
        script=str(SCRIPTS/'annotation_backfill.py'),helper=str(SCRIPTS/'nonref_pairwise_coverage.py')
    params: thresholds=THRESHOLDS
    output: directory(ANNOTATION_CHECK)
    resources: te_io=1
    log: str(OUT/'logs/annotation_check/{sample}.log')
    run:
        call([PYTHON,input.script,'audit','--feature-dir',input.feature,
              '--source-bed',SOURCEBED,'--mapping-audit',Path(input.prepared)/'backfill.audit.tsv',
              '--target-sample',target_name(wildcards.sample),'--out-dir',output[0]],log[0])

rule annotation_supplement:
    input: annotation=ANNOTATION_CHECK,clean=lambda w:target_bed(w.sample),
        reference=str(REFBED),catalogue=CAT,
        ref_calls=lambda w:[] if w.sample == REFTAG else str(ROOT/w.sample/'decision_evidence/decision_calls.tsv.gz'),
        ref_anchors=lambda w:[] if w.sample == REFTAG else str(ROOT/w.sample/'decision_evidence/score_anchors.tsv.gz'),
        orientation=str(HERE.parent/'scripts/te_orientation.py'),
        script=str(SCRIPTS/'annotation_backfill.py'),helper=str(SCRIPTS/'nonref_pairwise_coverage.py')
    params: thresholds=THRESHOLDS
    output: directory(SUPPLEMENT)
    resources: te_io=1
    log: str(OUT/'logs/annotation_supplement/{sample}.log')
    run:
        ref_args = [] if wildcards.sample == REFTAG else ['--ref-evidence',Path(input.ref_calls).parent]
        call([PYTHON,input.script,'transfer','--clean',input.clean,
              *ref_args,'--nonref-evidence',input.annotation,
              '--reference-bed',input.reference,'--source-bed',SOURCEBED,'--anchors',OUT.parent/'graph_anchor',
              '--target-sample',target_name(wildcards.sample),'--out-dir',output[0]],log[0])

SOURCE_GRAPH_REGIONS = config.get('source_graph_regions')


rule refine_target:
    input:
        pairwise=PAIRWISE, annotation=ANNOTATION_CHECK, supplement=SUPPLEMENT, spec=SPEC,
        script=str(SCRIPTS/'refine_frequency.py'),
        catalogue=lambda w: CAT if SOURCE_GRAPH_REGIONS else [],
        graph_regions=lambda w: SOURCE_GRAPH_REGIONS or []
    output: REFINED
    resources: te_io=1
    log: str(OUT/'logs/refine/{sample}.log')
    run:
        command = [PYTHON,input.script,'refine','--input',Path(input.pairwise)/'TE_status.pairwise.tsv.gz',
                   '--policy',POLICY,'--annotation-status',Path(input.annotation)/'TE_annotation_status.tsv.gz',
                   '--output',output[0]]
        if SOURCE_GRAPH_REGIONS:
            command += ['--source-catalogue', Path(input.catalogue) / Path(SOURCEBED).name, '--sample', wildcards.sample,
                        '--source-graph-regions', input.graph_regions]
        call(command,log[0])

rule summarize_frequency:
    input:
        spec=SPEC,refined=expand(REFINED,sample=TARGETS),reference_raw=RAW.format(sample=REFTAG),
        reference_annotations=SUPPLEMENT.format(sample=REFTAG),
        script=str(SCRIPTS/'refine_frequency.py')
    output: FREQUENCY
    resources: te_io=1
    log: str(OUT/'logs/frequency.log')
    run:
        call([PYTHON,input.script,'frequency','--spec',input.spec,'--output',output[0]],log[0])

rule complete:
    input: frequency=FREQUENCY,refined=expand(REFINED,sample=TARGETS),spec=SPEC,
        supplemented=expand(SUPPLEMENT,sample=TARGETS)
    output: counts=str(OUT/'summary/refined_counts.tsv'),complete=str(OUT/'complete.json')
    run:
        import csv
        import gzip
        from collections import Counter
        Path(output.counts).parent.mkdir(parents=True,exist_ok=True)
        with open(output.counts,'w',newline='') as dst:
            writer = csv.writer(dst,delimiter='\t')
            writer.writerow(['target_sample','raw_value','pair_check','refined_value','refined_reason','count'])
            for sample,path in zip(TARGETS,input.refined):
                counts = Counter()
                with gzip.open(path,'rt',newline='') as f:
                    for row in csv.DictReader(f,delimiter='\t'):
                        counts[(row['raw_value'],row['pair_check'],row['refined_value'],row['refined_reason'])] += 1
                for key,n in sorted(counts.items()): writer.writerow([sample,*key,n])
        Path(output.complete).write_text(json.dumps(dict(complete=True,
            source_samples=SOURCES,target_samples=TARGETS,reference_sample=REFSAMPLE,
            backfill_policy=BACKFILL,refine_policy=POLICY,frequency_denominator=DENOMINATOR,
            supplemented_clean=True,annotation_backfill_method='SELECTED_REF_SAMPLE_SCORE_ANCHORS',
            matrix_recomputed_with_supplemented_clean=False),indent=2))
