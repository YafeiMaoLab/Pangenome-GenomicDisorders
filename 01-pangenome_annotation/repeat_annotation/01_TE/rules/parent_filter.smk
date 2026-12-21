from pathlib import Path
import csv
import shlex
import json

PACKAGE = Path(workflow.basedir).resolve()
THRESHOLD_ENV = ' '.join(shlex.quote('TE_' + k.upper() + '=' + str(v))
                         for k, v in config.get('thresholds', {}).items())
SCRIPTS = PACKAGE.parent / 'scripts/parent'
ROOT = Path(config['te_root']).expanduser().resolve()
OUT = Path(config.get('output_dir', str(ROOT / '05_nonref_parent_v3'))).expanduser().resolve()
TMP = Path(config.get('tmp_dir',str(OUT/'_tmp'))).expanduser().resolve()
COR_NAME = Path(config['cor_name']).expanduser().resolve()
REF = Path(config.get('reference_bed', str(ROOT / 'pre_data/RM_TE_final.bed'))).expanduser().resolve()
DUP = Path(config['dup_regions_in']).expanduser().resolve()
ORIGINAL_R = Path(config.get('original_feature_r', '/home/jmhan/project/APG/github/06_Pan-TE_RUN/SMK/feature_1.r')).expanduser().resolve()
SAM_LIST = str(config.get('sam_list','') or '').strip()
PYTHON = str(config.get('python','python3'))
RSCRIPT = str(config.get('rscript','Rscript'))

for path in (COR_NAME,REF,DUP,ORIGINAL_R):
    if not path.is_file(): raise ValueError('Missing input: '+str(path))
with open(COR_NAME) as f:
    pairs=[line.split() for line in f if line.strip() and not line.startswith('#')]
cor={}
for row in pairs:
    if len(row)>=2: cor.setdefault(row[0],[]).append(row[1])

# Reference prefix is used only to exclude the reference itself in discovery
# mode, not to change reference coordinate keys.
ref_prefix=None
with open(REF) as f:
    for line in f:
        if line.strip() and not line.startswith('#'):
            chrom=line.split()[0]
            parts=chrom.split('#',2)
            if len(parts)==3: ref_prefix=parts[0]+'#'+parts[1]+'#'
            break
if SAM_LIST:
    SAM_LIST=str(Path(SAM_LIST).expanduser().resolve())
    with open(SAM_LIST) as f:
        rows=[line.split() for line in f if line.strip() and not line.startswith('#')]
    refs=[row[1] for row in rows if len(row)>=3 and row[2]=='reference']
    if len(refs)!=1: raise ValueError('sam.lis needs exactly one reference row')
    samples=[row[1] for row in rows if len(row)>=3 and row[2]!='reference']
else:
    samples=sorted(p.parent.name for p in (ROOT/'01_refine_data').glob('*/RM_TE_fixed_deldup.bed'))
selected=config.get('samples',[]) or []
if not isinstance(selected,list): raise ValueError('samples must be a YAML list')
if selected:
    unknown=set(selected)-set(samples)
    if unknown: raise ValueError('Requested samples not in input sample set: '+str(sorted(unknown)))
    samples=selected
PREFIX={}
SAMPLES=[]
for sample in samples:
    found=cor.get(sample,[])
    if len(found)!=1 or not found[0].endswith(('_0','_1','_2')):
        raise ValueError('Cannot resolve unique query prefix for '+sample)
    prefix=found[0][:-2]+'#'+found[0][-1]+'#'
    if prefix==ref_prefix: continue
    PREFIX[sample]=prefix
    SAMPLES.append(sample)
if not SAMPLES or len(SAMPLES)!=len(set(SAMPLES)):
    raise ValueError('No samples or duplicate sample names')

def old(sample,name):
    return str(ROOT/'01_refine_data'/sample/name)

FILTER = str(OUT/'{sample}'/'parent_filter')
WORK = str(OUT/'{sample}'/'nonref_work')
CLEAN = str(OUT/'{sample}'/'RM_TE_clean.bed')
ANNO = str(OUT/'{sample}'/'anno.out_n')
protected=[COR_NAME,REF,DUP,ORIGINAL_R]
if SAM_LIST: protected.append(Path(SAM_LIST))
for sample in SAMPLES:
    required=[Path(old(sample,'RM_TE_fixed_deldup.bed')),Path(old(sample,'refine.bed.in')),
              Path(old(sample,sample+'.alsim.TE.END')),Path(old(sample,'no_cov.ID'))]
    absent=[str(x) for x in required if not x.is_file()]
    if absent: raise ValueError('Missing inputs for '+sample+': '+', '.join(absent))
    protected.extend(required)
if any(path==OUT or OUT in path.parents for path in protected):
    raise ValueError('output_dir must not contain/overwrite any upstream inputs')
if OUT==ROOT or OUT==ROOT/'01_refine_data':
    raise ValueError('Use a dedicated NEW output directory')

rule all:
    input:
        str(OUT/'all_samples.summary.tsv'),
        str(OUT/'samples.resolved.tsv'),
        expand(CLEAN, sample=SAMPLES),
        expand(ANNO, sample=SAMPLES),
        expand(str(OUT/'{sample}'/'nonref_candidate.bed'), sample=SAMPLES)

rule sample_manifest:
    input:
        cor=str(COR_NAME),
        sam=([SAM_LIST] if SAM_LIST else [])
    output:
        str(OUT/'samples.resolved.tsv')
    run:
        with open(output[0],'w',newline='') as f:
            w=csv.writer(f,delimiter='\t')
            w.writerow(['sample','prefix','input_bed','refine_in','output_dir'])
            for sample in SAMPLES:
                w.writerow([sample,PREFIX[sample],old(sample,'RM_TE_fixed_deldup.bed'),
                            old(sample,'refine.bed.in'),str(OUT/sample)])

rule parent_filter:
    input:
        bed=lambda w: old(w.sample,'RM_TE_fixed_deldup.bed'),
        refine=lambda w: old(w.sample,'refine.bed.in'),
        dup=str(DUP),
        script=str(SCRIPTS/'filter_te_by_parent_regions_v3.py')
    output:
        directory(FILTER)
    params:
        python=PYTHON,
        tmp=str(TMP)
    threads: 1
    resources:
        te_heavy=1,
        te_io=1
    log:
        str(OUT/'{sample}'/'logs'/'parent_filter.log')
    shell:
        'mkdir -p "$(dirname {log:q})" {params.tmp:q}; '
        'export TMPDIR={params.tmp:q}; export TMP="$TMPDIR" TEMP="$TMPDIR"; '
        '{params.python:q} {input.script:q} --bed {input.bed:q} '
        '--dup-in {input.dup:q} --refine-in {input.refine:q} '
        '--allow-no-matching-regions --out-dir {output:q} > {log:q} 2>&1'

rule publish_clean:
    input:
        filtered=FILTER
    output:
        clean=CLEAN
    params:
        actual=lambda w: str(OUT/w.sample/'parent_filter'/'RM_TE.parent_filtered.bed')
    shell:
        'ln -sfn {params.actual:q} {output.clean:q}'

rule feature_n:
    input:
        clean=CLEAN,
        ref=str(REF),
        alsim=lambda w: old(w.sample,w.sample+'.alsim.TE.END'),
        nocov=lambda w: old(w.sample,'no_cov.ID'),
        original=str(ORIGINAL_R),
        engine=([str(ORIGINAL_R.with_name('nonref_feature_all.r'))]
                if ORIGINAL_R.name == 'reference_feature_by_contig.r' else []),
        orientation=str(PACKAGE.parent/'scripts/te_orientation.py'),
        evidence=str(PACKAGE.parent/'scripts/decision_evidence.py'),
        script=str(SCRIPTS/'run_original_feature.py')
    output:
        anno=ANNO
    params:
        python=PYTHON,
        rscript=RSCRIPT,
        thresholds=THRESHOLD_ENV,
        work=lambda w: str(OUT/w.sample/'feature_work'),
        prefix=lambda w: PREFIX[w.sample],
        tmp=str(TMP)
    threads: int(config.get('feature_threads',2))
    resources:
        te_heavy=1
    log:
        str(OUT/'{sample}'/'logs'/'feature.log')
    shell:
        'mkdir -p "$(dirname {log:q})" {params.tmp:q}; '
        'export TMPDIR={params.tmp:q}; export TMP="$TMPDIR" TEMP="$TMPDIR"; '
        'env {params.thresholds} OMP_NUM_THREADS={threads} OPENBLAS_NUM_THREADS=1 R_DATATABLE_NUM_THREADS={threads} '
        '{params.python:q} {input.script:q} --sample {wildcards.sample:q} '
        '--prefix {params.prefix:q} --ref {input.ref:q} --clean {input.clean:q} '
        '--alsim {input.alsim:q} --no-cov {input.nocov:q} --original-r {input.original:q} '
        '--rscript {params.rscript:q} --work {params.work:q} --output {output.anno:q} > {log:q} 2>&1'

rule extract_nonref:
    input:
        clean=CLEAN,
        anno=ANNO,
        ref=str(REF),
        alsim=lambda w: old(w.sample,w.sample+'.alsim.TE.END'),
        script=str(SCRIPTS/'extract_nonref_contig.py')
    output:
        directory(WORK)
    params:
        thresholds=THRESHOLD_ENV,
        python=PYTHON,
        prefix=lambda w: PREFIX[w.sample],
        tmp=str(TMP)
    threads: 1
    resources:
        te_io=1
    log:
        str(OUT/'{sample}'/'logs'/'nonref.log')
    shell:
        'mkdir -p "$(dirname {log:q})" {params.tmp:q}; '
        'export TMPDIR={params.tmp:q}; export TMP="$TMPDIR" TEMP="$TMPDIR"; '
        'env {params.thresholds} {params.python:q} {input.script:q} --sample {wildcards.sample:q} '
        '--prefix {params.prefix:q} --bed {input.clean:q} --ref {input.ref:q} '
        '--alsim {input.alsim:q} --out-dir {output:q} > {log:q} 2>&1'

rule publish_nonref:
    input:
        work=WORK
    output:
        ids=str(OUT/'{sample}'/'nonref.ID'),
        bed=str(OUT/'{sample}'/'nonref_candidate.bed'),
        groups=str(OUT/'{sample}'/'nonref_groups.tsv'),
        links=str(OUT/'{sample}'/'ref_related_ids.tsv'),
        summary=str(OUT/'{sample}'/'nonref.summary.json')
    run:
        # Publish stable names without copying large BED files.
        for name in output:
            destination=Path(name)
            source=Path(input.work)/destination.name
            if not source.is_file(): raise ValueError('Missing extraction output: '+str(source))
            if destination.is_symlink() or destination.is_file(): destination.unlink()
            elif destination.exists(): raise ValueError('Unexpected output directory: '+str(destination))
            destination.symlink_to(source)

rule summarize_samples:
    input:
        summaries=expand(str(OUT/'{sample}'/'nonref.summary.json'),sample=SAMPLES),
        anno=expand(ANNO,sample=SAMPLES),
        clean=expand(CLEAN,sample=SAMPLES),
        beds=expand(str(OUT/'{sample}'/'nonref_candidate.bed'),sample=SAMPLES),
        ids=expand(str(OUT/'{sample}'/'nonref.ID'),sample=SAMPLES),
        groups=expand(str(OUT/'{sample}'/'nonref_groups.tsv'),sample=SAMPLES),
        links=expand(str(OUT/'{sample}'/'ref_related_ids.tsv'),sample=SAMPLES)
    output:
        str(OUT/'all_samples.summary.tsv')
    run:
        columns=['sample','raw_fragment_rows','clean_fragment_rows','removed_fragment_rows',
                 'clean_contig_ID_groups','reference_related_groups','nonref_candidate_groups',
                 'nonref_candidate_fragment_rows','anno_1','anno_0','anno_minus1','anno_minus2']
        with open(output[0],'w',newline='') as f:
            w=csv.writer(f,delimiter='\t');w.writerow(columns)
            for sample in SAMPLES:
                with open(OUT/sample/'parent_filter'/'summary.json') as g: filtering=json.load(g)
                with open(OUT/sample/'nonref.summary.json') as g: extraction=json.load(g)
                counts={}
                with open(OUT/sample/'anno.out_n') as g:
                    for line in g:
                        row=line.split()
                        if len(row)==2 and row[1] in ('1','0','-1','-2'):
                            counts[row[1]]=counts.get(row[1],0)+1
                w.writerow([sample,filtering['input_rows'],filtering['kept_rows'],filtering['removed_rows'],
                    extraction['clean_contig_ID_groups'],extraction['reference_related_groups'],
                    extraction['nonref_candidate_groups'],extraction['nonref_candidate_fragment_rows'],
                    counts.get('1',0),counts.get('0',0),counts.get('-1',0),counts.get('-2',0)])
