"""Generate isolated legacy workflows and a master DAG from one configuration."""
import argparse, json, re, shutil
from pathlib import Path
import yaml

def save(path, text):
    path = Path(path)
    if not path.exists() or path.read_text() != text:
        path.write_text(text)

STEPS = ['01.pre', '02.refine_TE', '03.gene_path', '04.sta_add_feature', '05.feature']

def prepare(config_path, destination):
    cfg = config_path if isinstance(config_path, dict) else yaml.safe_load(Path(config_path).read_text())
    dest = Path(destination).resolve(); dest.mkdir(parents=True, exist_ok=True)
    package = Path(__file__).resolve().parents[1]
    vendor = package / 'vendor'
    thresholds = dict(min_score=0.8, min_length_ratio=0.8,
                      nonref_min_overlap_bp=5, nonref_min_coverage=0.10)
    supplied = cfg.get('thresholds', {})
    if not isinstance(supplied, dict) or supplied.keys() - thresholds.keys():
        raise ValueError(f'Invalid TE thresholds: {supplied}')
    thresholds.update(supplied)
    for key, value in thresholds.items():
        if key.endswith('_bp'):
            if type(value) is not int or value < 1:
                raise ValueError(f'thresholds.{key} must be a positive integer')
        elif type(value) not in (int, float) or not 0 <= value <= 1:
            raise ValueError(f'thresholds.{key} must be between 0 and 1')
    c = cfg['legacy'].copy()
    for key in ('base_dir','candi_dir','script_dir','data_dir'):
        c[key] = str(Path(c[key]).expanduser().resolve()) + '/'
    rows = [l.split() for l in Path(c['sam_list']).read_text().splitlines() if l.strip() and not l.startswith('#')]
    refs = [r[1] for r in rows if r[2] == 'reference']
    if len(refs) != 1: raise ValueError('Need one reference in sam_list')
    samples = [r[1] for r in rows if r[2] != 'reference']
    lines = [r[1] for r in rows]
    chromosomes = [l.split()[0].split('#')[-1] for l in Path(c['data_dir']+'FA/'+refs[0]+'.fa.fai').read_text().splitlines()]
    if c.get('chromosomes'):
        unknown = set(c['chromosomes']) - set(chromosomes)
        if unknown:
            raise ValueError('Reference FASTA does not contain configured chromosomes: '+str(sorted(unknown)))
        chromosomes = list(c['chromosomes'])
    te = c['base_dir'] + '02_index_construction/TE_div/'
    replacements = {
        '/home/jmhan/project/APG_v1/run_decom/data/sam.lis': c['sam_list'],
        '/home/jmhan/project/HPRC_v2/run_decom/data/samlis.txt': c['sam_list'],
        '/data/3/users/jmhan/HPRC2/graph_anchor': c['graph_anchor'].rstrip('/'),
        '/data/3/users/jmhan/HPRC2/spli_gfa_chrom/output2/cluster_output/dup.tem.al.END.add': c['dup_file'],
        '/data/3/users/jmhan/HPRC2/spli_gfa_chrom/output2/cluster_output/PARA/dup.TE': c['dup_te'],
        '/data/3/users/jmhan/APG/graph_anchor': c['graph_anchor'].rstrip('/'),
        '/data/3/users/jmhan/APG/spli_gfa_chrom/output2/cluster_output/dup.tem.al.END.add': c['dup_file'],
        '/data/3/users/jmhan/APG/spli_gfa_chrom/output2/cluster_output/PARA/dup.TE': c['dup_te'],
        '/home/jmhan/project/APG/github/06_Pan-TE_RUN/run/HPRC1/scripts': c['te_scripts'].rstrip('/'),
        '/home/jmhan/project/APG/github/06_Pan-TE_RUN/SMK/feature_1.r': str(vendor/'legacy/feature_1.r'),
        '/home/jmhan/project/APG/github/05_Pan-SD_RUN/Pan_SD/': c['script_dir'],
        '/home/jmhan/project/APG/github/05_Pan-SD_RUN/Pan_SD//': c['script_dir'],
    }
    stages=[]
    parallel = cfg.get('gene_path_parallel', {})
    chrom_workers = int(parallel.get('chrom_parallel', 25))
    sample_workers = int(parallel.get('sample_parallel', cfg.get('cores', 8)))
    if min(chrom_workers, sample_workers) < 1:
        raise ValueError('gene_path_parallel values must be positive')
    products = [
        [te+'pre_data/RM_TE_final.bed'] + [te+'pre_data/gene_path/output/spli.'+s+'_spli.OK' for s in lines] + [te+x+'/RM.OK' for x in chromosomes],
        [te+'01_refine_data/'+s+'/'+f for s in samples for f in ('RM_TE_fixed.bed','refine.bed.in',s+'.alsim.TE.END')],
        [te+'2_PATH_SPLIT/3_PAIR_PATH/output/'+s+'.path.OK' for s in lines],
        [te+'01_refine_data/'+s+'/'+s+'.sim.iter.END' for s in lines]+[te+'04_feature/nonref.ref.reg.corID'],
        [te+'01_refine_data/'+s+'/'+f for s in samples for f in ('anno.out','RM_TE_fixed_deldup.bed','no_cov.ID')],
    ]
    for i, step in enumerate(STEPS):
        folder=dest/step; folder.mkdir(exist_ok=True)
        text=(vendor/'legacy'/(step+'.smk')).read_text()
        for old,new in sorted(replacements.items(),key=lambda x:-len(x[0])): text=text.replace(old,new)
        text=re.sub(r'^VCF=.*$', 'VCF='+repr(c.get('vcf','')), text, flags=re.M)
        text=re.sub(r'^GFA=.*$', 'GFA='+repr(c.get('gfa','')), text, flags=re.M)
        text=re.sub(r'^GFABASE=.*$', 'GFABASE='+repr(c.get('gfabase','gfabase')), text, flags=re.M)
        text=text.replace('allchrom.remove("NC_012920.1")','allchrom = [x for x in allchrom if x not in config.get("exclude_chromosomes", ["NC_012920.1"])]')
        text=text.replace('BED=data_dir+name+".bed"', 'BED=config.get("region_bed")')
        # 04's old process_sample is a discarded annotation algorithm sharing 05's marker.
        if i == 3: text=text[:text.index('rule process_sample:')]
        text=re.sub(r'rule all:\s*\n.*?(?=^rule )','',text,count=1,flags=re.S|re.M)
        targets=products[i]
        # Side products need producer aliases so child Snakemake can target them.
        if i == 0:
            targets=products[i]
        elif i == 1: targets=[te+'01_refine_data/'+s+'/combine.OK' for s in lines]
        elif i == 4:
            marker = '"{base_dir}02_index_construction/TE_div/01_refine_data/{line}/gene_pair.OK"'
            rule_start = text.index('rule process_sample:')
            output_start = text.index(marker, rule_start)
            output_template = marker.removesuffix('gene_pair.OK"')
            sample_outputs = ('anno.out', 'RM_TE_fixed_deldup.bed', 'no_cov.ID')
            declared = ',\n        '.join([marker] + [output_template + name + '"' for name in sample_outputs])
            text = text[:output_start] + declared + text[output_start + len(marker):]
        text=text.replace('sam_list=data_dir+"samlis.txt"', 'sam_list=config["sam_list"]')
        if i == 0:
            text=text.replace('{base_dir}01_preproc/', '{candi_dir}01_preproc/').replace('{base_dir}02_index_construction/bub/', '{candi_dir}02_index_construction/bub/').replace('{base_dir}02_index_construction/pre_data/RM.bed', '{base_dir}02_index_construction/TE_div/pre_data/RM.bed')
        if i == 1:
            text=text.replace('{candi_dir}02_index_construction/TE_div/', '{base_dir}02_index_construction/TE_div/').replace('{candi_dir}/02_index_construction/TE_div/', '{base_dir}/02_index_construction/TE_div/').replace('candi_dir=candi_dir, chr=allchrom', 'base_dir=base_dir, chr=allchrom')
        if i == 0:
            graph_script = str(Path(c['graph_te_script']).resolve())
            sequence_script = str(Path(c['sequence_script']).resolve())
            text=text.replace('{script_dir}/index_construction/scripts/te_div/graph_TE_addDEL_panTE.py', graph_script)
            text=text.replace('{script_dir}/index_construction/scripts/te_div/gene_seq.py', sequence_script)
            text=text.replace('--w {candi_dir}01_preproc/ --p 20', '--w {candi_dir}01_preproc/ --p '+str(cfg.get('cores',8))+' --dup '+c['dup_file']+' --dup-coordinates '+c.get('dup_coordinates','contig')+' --samples '+c['sam_list']+' --force-recompute')
            old='f"{candi_dir}02_index_construction/bub/split.OK",'
            replacement='\n\t\t'.join(['f"{candi_dir}01_preproc/seg_db/data.mdb",', 'f"{candi_dir}01_preproc/spli_reg/{{chr}}.posCHM.txt",', 'f"{candi_dir}01_preproc/cor_name.bed",', repr(graph_script)+',', repr(sequence_script)+',', repr(c['dup_file'])+',', repr(c['sam_list'])+','])
            cor = dict(line.split()[:2] for line in Path(c['candi_dir']+'01_preproc/cor_name.bed').read_text().splitlines() if line.strip())
            wpaths = [c['candi_dir']+'01_preproc/Wpath/'+sample+'/'+cor[sample]+'_{chr}.W' for sample in lines]
            replacement += '\n\t\t' + '\n\t\t'.join(repr(p)+',' for p in wpaths)
            text=text.replace(old,replacement)
        text=text.replace('allchrom.remove("chrM")', 'allchrom = [x for x in allchrom if x != "chrM"]')
        text=text.replace('{base_dir}/', '{base_dir}').replace('{candi_dir}/', '{candi_dir}')
        text=text.replace('-parallel 50', '-parallel '+str(cfg.get('cores',8)))
        if i == 2:
            producer = vendor / 'pairwise/dup_simi_json.py'
            old_producer = str(Path(c['te_scripts']) / 'dup_simi_json.py')
            if old_producer not in text:
                raise ValueError('Cannot locate the high-similarity producer in stage 03')
            text = text.replace(old_producer, str(producer))
            chr_workers = min(chrom_workers, len(chromosomes))
            text = text.replace('--num_workers 25', f'--num_workers {chr_workers}', 1)
            for rule_name in ('process_line_iter_n', 'gene_path_TE'):
                pattern = rf'(^rule {rule_name}:[^\n]*\n)'
                text, count = re.subn(pattern, r'\1    resources: te_sample=1\n',
                                      text, count=1, flags=re.M)
                if count != 1:
                    raise ValueError('Missing stage 03 rule: '+rule_name)

            marker = 'f"{base_dir}02_index_construction/TE_div/2_PATH_SPLIT/PATH.SPLI.OK"'
            text = text.replace(marker+'\n    shell:', marker+',\n        '+repr(te+'2_PATH_SPLIT/high_sim_pairs.csv')+'\n    shell:', 1)
            products[i].append(te+'2_PATH_SPLIT/high_sim_pairs.csv')
            targets = products[i]
        if c.get('chromosomes'):
            text=re.sub(r'^allchrom\s*=\s*list\(split_cols\[2\]\)$',
                        'allchrom = list(config["chromosomes"])', text, flags=re.M)
            if i == 0:
                text=re.sub(r'^\s*f"\{candi_dir\}01_preproc/(?:gene_prep|gene_db|spli_reg/gene_reg_split)\.OK",?\s*$',
                            '', text, flags=re.M)
                # Both files are consumed later. Give Snakemake an explicit
                # dependency and keep base_dir out of the wildcard namespace.
                sv = '{base_dir}02_index_construction/TE_div/{{chr}}/'
                stem = '"{base_dir}02_index_construction/TE_div/{chr}/DEL.in"'
                producer = f'f"{sv}DEL.in",\n\t\tf"{sv}seq.in"'
                text=text.replace(stem, producer, 1)
                text=re.sub(r'(rule gene_seq:\n)[\s\S]*?(^\toutput:)',
                            lambda m: m[1]+'\tinput: rules.gene_seq_TEpos.output\n'+m[2],
                            text, count=1, flags=re.M)
                text=text.replace('cat *ALIGN.csv |grep "@" |grep -v "DEL" >seq.in',
                                  'awk \'/@/ && !/DEL/\' *ALIGN.csv >seq.in')
                text=text.replace('cat *ALIGN.csv |grep "@" |grep "DEL" >DEL.in',
                                  'awk \'/@/ && /DEL/\' *ALIGN.csv >DEL.in')
                text=text.replace('NR==FNR {{del[$1]; next}}','FILENAME==ARGV[1] {{del[$1]; next}}')
            if i == 1:
                text=text.replace(str(Path(c['te_scripts'])/'inter_TE.r'),
                                  str(vendor/'te_extract/inter_TE.r'))
                # Recover a missing alignment side product even if the
                # previous job wrote check.in before the stage failed.
                start=text.index('rule gene_sim_sv_reg:')
                stop=text.index('rule gene_refine:',start)
                chunk=text[start:stop]
                marker='"{base_dir}02_index_construction/TE_div/01_refine_data/{line}/check.in"'
                chunk=chunk.replace(marker, marker+',\n\t\t"{base_dir}02_index_construction/TE_div/01_refine_data/{line}/{line}.alsim.TE.END"',1)
                chunk=chunk.replace('touch check.in','touch check.in {wildcards.line}.alsim.TE.END',1)
                chunk=chunk.replace('if [ ! -f "test.seq.in" ] || [ ! -s "test.seq.in" ]; then', 'if [ ! -s "test.seq.in" ] || [ ! -f "{wildcards.line}.alsim.TE.END" ]; then')
                chunk=chunk.replace('cat {wildcards.line}.alsim.TE |awk \'$1!=0\' |grep -v "UNK" |grep -v "chrY"', 'awk \'$1!=0 && !/UNK/ && !/chrY/\' {wildcards.line}.alsim.TE')
                text=text[:start]+chunk+text[stop:]
                text=text.replace('for i in {{1..22}} X;do','for i in {allchrom};do').replace('chr${{i}}','${{i}}')
                text=text.replace('cat {dup_file} |grep $NAME >{wildcards.line}.dup','cat {dup_file} |grep $NAME >{wildcards.line}.dup || true')
                text=text.replace('if [ ! -f "refine.bed" ]; then',
                    'if [ ! -s "not_refine.bed" ] || ! head -n 1 refine.bed | grep -qx $\'que_chr\\tque_s\\tque_e\'; then')

                stage_sample = '"{base_dir}02_index_construction/TE_div/01_refine_data/{line}/'
                rm_start = text.index('rule gene_refine_RM:')
                rm_stop = text.index('rule gene_refine_RM_bed:',rm_start)
                chunk = text[rm_start:rm_stop]
                check = stage_sample+'check2.in"'
                chunk = chunk.replace(check, check+',\n\t\t'+stage_sample+'refine.bed.in"',1)
                chunk = chunk.replace('touch check2.in', 'touch check2.in refine.bed.in',1)
                shell_lines = chunk.splitlines(keepends=True)
                calc = next(j for j,line in enumerate(shell_lines) if '>refine.bed.in' in line)
                shell_lines[calc-1],shell_lines[calc] = shell_lines[calc],shell_lines[calc-1]
                chunk = ''.join(shell_lines)
                text = text[:rm_start]+chunk+text[rm_stop:]
                orient = package / 'scripts/te_orientation.py'
                text = text.replace('rules.gene_refine_RM_bed.output',
                                    'rules.gene_refine_RM_bed.output,\n\t\torientation="' + str(orient) + '"')
                text = text.replace('data2<-fread("not_refine.bed")','data2<-fread("oriented_ref.bed")')
                hook = 'python3 "{input.orientation}" "' + str(c['graph_anchor']) + '" "$NAME#" not_refine.bed oriented_ref.bed --reference-lengths "' + str(Path(c['candi_dir'])/'01_preproc/reference.lengths.tsv') + '"'
                marker = "Rscript -e '\nlibrary(data.table)\ndata<-fread(\"rm.TE\")"
                if marker not in text:
                    raise ValueError("Missing REF strand conversion step")
                text = text.replace(marker, hook + "\n\t\t" + marker)
                text = text.replace('if [ ! -f "RM_TE_fixed.bed" ]; then',
                                    'if [ ! -f "RM_TE_fixed.bed" ] || [ "{input.orientation}" -nt RM_TE_fixed.bed ] || [ ! -f oriented_ref.bed ]; then')
                combine = stage_sample+'combine.OK"'
                text = text.replace(combine, combine+',\n\t\t'+stage_sample+'RM_TE_fixed.bed"',1)
                text = text.replace('then\ntouch combine.OK\nelse',
                                    'then\ntouch combine.OK RM_TE_fixed.bed\nelse',1)
                targets = list(dict.fromkeys(targets+products[i]))
        text = text.replace('{script_dir}/index_construction/scripts/te_div/graph_TE_addDEL_panTE.py',
                            str(vendor / 'te_extract/graph_TE_addDEL_panTE.py'))
        text = text.replace('{script_dir}/index_construction/scripts/te_div/gene_seq.py',
                            str(vendor / 'te_extract/gene_seq.py'))
        text='import os, re\n'+text
        save(folder/'Snakefile', text)
        save(folder/'config.yaml', yaml.safe_dump(c))
        stages.append(dict(name=step.replace('.','_'),snakefile=str(folder/'Snakefile'),config=str(folder/'config.yaml'),targets=targets,outputs=products[i]))
    # Parent and nonref are independent child namespaces; their eager input checks run only after predecessors.
    parent=cfg['parent'].copy(); parent.update(te_root=te,reference_bed=te+'pre_data/RM_TE_final.bed',sam_list=c['sam_list'],samples=samples,original_feature_r=str(vendor/'nonref/scripts/reference_feature_by_contig.r'))
    population=[s for s in samples if s not in cfg['nonref'].get('exclude_population_targets', [])]
    nonref=cfg['nonref'].copy(); nonref.update(nonref_root=parent['output_dir'],refine_root=te+'01_refine_data',reference_bed=parent['reference_bed'],source_samples=population,target_samples=population,reference_iter=te+'01_refine_data/'+refs[0]+'/'+refs[0]+'.sim.iter.END',reference_sample=refs[0])
    parent['thresholds'] = nonref['thresholds'] = thresholds
    nonref['pair_file'] = te+'2_PATH_SPLIT/high_sim_pairs.csv'
    if 'pairwise' in cfg:
        pair = cfg['pairwise'].copy()
        pair['output_dir'] = str(Path(pair['output_dir']).resolve())
        pair_cfg = dest/'pairwise.yaml'
        save(pair_cfg, yaml.safe_dump(pair))
        nonref['pair_root'] = str(Path(pair['output_dir'])/'region_pairs_by_sample')
        stages.append(dict(name='pairwise', snakefile=str(package/'workflow/pairwise.smk'),
                           config=str(pair_cfg), targets=['all'],
                           outputs=[str(Path(pair['output_dir'])/'pairwise.complete.json')]))
    for name,settings,smk,outputs in [
        ('06_parent',parent,vendor/'parent/05.nonref_parent_v3.smk',[parent['output_dir']+'/'+s+'/'+f for s in samples for f in ('RM_TE_clean.bed','anno.out_n','nonref_candidate.bed')]),
        ('07_nonref',nonref,vendor/'nonref/workflow.smk',[nonref['output_dir']+'/complete.json',nonref['output_dir']+'/inputs.resolved.json']+[nonref['output_dir']+'/refined/'+s+'/TE_status.refined.tsv.gz' for s in population])]:
        path=dest/(name+'.yaml');save(path, yaml.safe_dump(settings))
        stages.append(dict(name=name,snakefile=str(smk),config=str(path),targets=['all'],outputs=outputs))
    executable=cfg.get('snakemake','snakemake'); cores=int(cfg.get('cores',8))
    master=['from pathlib import Path\nimport subprocess\ndef check_outputs(paths):\n    missing = [p for p in paths if not Path(p).is_file()]\n    if missing: raise ValueError("Missing stage products: " + repr(missing))\n', 'rule all:\n    input: '+repr(stages[-1]['outputs'])+'\n']
    previous=[]
    for stage in stages:
        argv=[executable,'--snakefile',stage['snakefile'],'--configfile',stage['config'],'--directory',str(dest/('work_'+stage['name'])),'--cores',str(cores),'--resources','te_heavy=1','te_io=1','--rerun-incomplete']+stage['targets']
        stage_threads = cores
        if stage['name'] in ('01_pre', '05_feature'):
            stage_threads = 'workflow.cores'
            argv[argv.index('--cores')+1] = '__STAGE_THREADS__'
        if stage['name'] == '03_gene_path':
            stage_threads = max(cores, chrom_workers, sample_workers)
            argv[argv.index('--cores')+1] = '__STAGE_THREADS__'
            argv[argv.index('te_io=1')+1:argv.index('te_io=1')+1] = [f'te_sample={sample_workers}']
        if stage['name'] in ('06_parent', '07_nonref'):
            stage_threads = 'workflow.cores'
            argv[argv.index('--cores')+1] = '__STAGE_THREADS__'
            resource_index = argv.index('--resources')
            del argv[resource_index:resource_index+3]
        Path(argv[6]).mkdir(parents=True,exist_ok=True)
        inputs=list(dict.fromkeys(previous+[stage['snakefile'],stage['config']]))
        if stage['name'] in ('06_parent','07_nonref'):
            inputs.extend([str(vendor/'nonref/scripts/nonref_feature_all.r'),
                           str(package/'scripts/decision_evidence.py')])
        if stage['name'] in ('02_refine_TE', '06_parent', '07_nonref'):
            inputs.append(str(package/'scripts/te_orientation.py'))
        if stage['name']=='07_nonref':
            inputs.append(str(vendor/'nonref/scripts/annotation_backfill.py'))
        if stage['name']=='06_parent':
            inputs.append(str(vendor/'parent/scripts/extract_nonref_contig.py'))
        # Stages 02 and 03 own their scientific files in the child DAG. The outer
        # scheduler must not remove them on a failed completeness check.
        tracked = stage['outputs']
        receipt = None
        if stage['name'] in ('02_refine_TE', '03_gene_path'):
            receipt = str(dest/(stage['name']+'.complete'))
            tracked = [receipt]
        record = '\n        Path('+repr(receipt)+').touch()' if receipt else ''
        master.append('rule stage_'+stage['name']+':\n    input: '+repr(inputs)+'\n    output: '+repr(tracked)+'\n    threads: '+str(stage_threads)+'\n    run:\n        subprocess.run('+repr(argv).replace("'__STAGE_THREADS__'", 'str(threads)')+', check=True)\n        check_outputs('+repr(stage['outputs'])+')'+record+'\n')
        previous=tracked
    save(dest/'Snakefile', '\n'.join(master))
    save(dest/'stages.json', json.dumps(stages,indent=2))
    return dest/'Snakefile'

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--config',required=True);p.add_argument('--out',required=True);a=p.parse_args();print(prepare(a.config,a.out))
