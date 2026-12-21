from pathlib import Path
import json, os, re, subprocess, sys

STAGES = ['02.inter_sim.smk','03.ref_SDcor.smk','04.ref_SDcor_mer.smk','05.endprocess.smk',
          '06.sam_SD.smk','07.iter_END.smk','07_1.iter_END.middle.smk','07.iter_END.bottom.smk',
          '08.dup_END.smk','08_1.dup_END.middle.smk','08_1.dup_END.bottom.smk','09.STA.smk']

def load_config(config, here):
    c = dict(config)
    c.setdefault("tool_bin", str(Path(sys.executable).parent))
    if c.get("shared_output_dir") and c.get("shared_preprocess_config"):
        raise ValueError("Choose shared_output_dir or shared_preprocess_config")
    shared = c.get("shared_output_dir") or c.get("shared_preprocess_config")
    for key in ('python', 'snakemake'):
        if key in c and '/' in c[key]:
            c[key] = str(Path(c[key]).expanduser().resolve())
    if 'discovery' in c:
        discovery = dict(c['discovery'])
        discovery.setdefault('enabled', True)
        c['discovery'] = discovery
        for section, keys in (
            ('config', ('candi_dir', 'data_dir', 'sample_list', 'vcf', 'gfa',
                        'graph_anchor', 'pan_sd_root', 'RM', 'TRF')),
            ('similarity', ('kmer_db_dir',)),
        ):
            if section in discovery:
                values = dict(discovery[section])
                for key in keys:
                    if values.get(key) and not (key == 'pan_sd_root' and values[key] == 'bundled'):
                        values[key] = str(Path(values[key]).expanduser().resolve())
                discovery[section] = values
    parameters = dict(c.get("parameters", {}))
    fraction = parameters.pop("overlap_flag_min_fraction", 0.5)
    if type(fraction) not in (int, float) or not 0 <= fraction <= 1:
        raise ValueError("parameters.overlap_flag_min_fraction must be a number between 0 and 1")
    unknown = set(parameters) - {"window_size", "window_step"}
    if unknown:
        raise ValueError("Unknown SD parameters: " + ", ".join(sorted(unknown)))
    c["parameters"] = dict(dict(window_size=1000, window_step=500), **parameters)
    for key, value in c["parameters"].items():
        if not isinstance(value, int) or isinstance(value, bool) or value < 1:
            raise ValueError("parameters." + key + " must be a positive integer")
    c["parameters"]["overlap_flag_min_fraction"] = fraction
    if c.get("discovery", {}).get("enabled") and not c.get("shared_preprocess") and not shared:
        if not c.get("reference_lengths"):
            raise ValueError("Set reference_lengths to shared preprocess/01_preproc/reference.lengths.tsv")
        c["reference_lengths"] = str(Path(c["reference_lengths"]).expanduser().resolve())
    if shared:
        from shared_preprocessing import load_shared_spec
        if c.get("shared_preprocess") or c.get("shared_pairwise_config") or c.get("bubble_preprocess"):
            raise ValueError("Use shared_preprocess_config alone for automatic graph preprocessing")
        if c.get("shared_output_dir"):
            root = Path(shared).expanduser().resolve()
            spec = root / "preprocess/raw_config.json"
            manifest = root / "graph_preprocess.json"
            plan = json.loads(spec.read_text())
            report = json.loads(manifest.read_text())
            if Path(plan["output_dir"]).resolve() != root or report["raw_inputs"] != plan["raw_inputs"]:
                raise ValueError("Shared metadata does not match the original preprocessing directory")
            c["shared_output_dir"] = str(root)
            sources = [str(spec), str(manifest), report["pairwise_complete"]]
        else:
            configfile = (here / Path(shared).expanduser()).resolve()
            workflow = here.parent.parent / "graph_preparation/Snakefile"
            plan, sources = load_shared_spec(configfile, workflow)
            c["shared_preprocess_config"] = str(configfile)
            c["shared_workflow"] = str(workflow)
        raw = plan["raw_inputs"]
        c.setdefault("samples", [r["sample"] for r in plan["samples"]])
        refs = [r for r in plan["samples"] if r["role"] == "reference"]
        c.setdefault("reference_samples", [r["sample"] for r in refs])
        c.setdefault("native_reference_key", refs[0]["w_name"])
        if raw.get("assembly_fasta_dir"):
            c.setdefault("fasta_dir", raw["assembly_fasta_dir"])
        if set(c.get("samples", [])) != {s["sample"] for s in plan["samples"]}:
            raise ValueError("SD samples must match the shared preprocessing sample table")
        if set(c.get("reference_samples", [])) != {s["sample"] for s in plan["samples"] if s["role"] == "reference"}:
            raise ValueError("SD reference_samples must match the shared preprocessing reference")
        c["shared_plan"] = plan
        c["shared_dependencies"] = sources
        pre = Path(plan["output_dir"]) / "preprocess/01_preproc"
        c["reference_lengths"] = str(pre / "reference.lengths.tsv")
        c["pair_roots"] = [str(Path(plan["output_dir"]) / "pairwise/region_pairs_by_sample")]
        c["cor_name_files"] = [str(pre / "cor_name.bed")]
        c["shared_sample_keys"] = {s["sample"]: s["w_name"] for s in plan["samples"]}
        if c.get("discovery", {}).get("enabled"):
            legacy = c["discovery"]["config"]
            out = Path(c["outdir"]).expanduser().resolve()
            c.setdefault("run", str(out / "discovery"))
            legacy.setdefault("name", plan["dataset"])
            legacy.setdefault("candi_dir", str(out / "sd_work"))
            legacy.setdefault("graph_anchor", str(Path(legacy["candi_dir"]) / "graph_anchor"))
            if "data_dir" not in legacy:
                legacy["data_dir"] = str(out / "data")
                c["link_assemblies"] = True
            legacy.setdefault("gfa", raw.get("graph_gfab") or raw["graph_gfa"])
            c["compressed_annotations"] = {}
            for key, source in (("RM", "reference_repeatmasker"), ("TRF", "reference_trf")):
                if raw.get(source):
                    legacy.setdefault(key, raw[source])
                if not legacy.get(key):
                    raise ValueError(f"Set inputs.{source} upstream or discovery.config.{key}")
                if legacy[key].endswith(".gz"):
                    c["compressed_annotations"][key] = legacy[key]
                    legacy[key] = str(out / "annotations" / (key + ".bed"))
            sources.extend(c["compressed_annotations"].values())
            legacy["chromosomes"] = [v["chrom"] for v in plan["chromosomes"]]
            legacy["sample_list"] = str(out / "shared.samples.tsv")
            legacy["vcf"] = str(pre / "vcf/input.vcf.gz")
    c.setdefault("mask", c.get("shared_plan", {}).get("raw_inputs", {}).get("mask"))
    if c["mask"]:
        c["mask"] = str(Path(c["mask"]).expanduser().resolve())
    required=['outdir','run','fasta_dir','samples','pair_roots','reference_samples','tool_bin']
    absent=[k for k in required if k not in c]
    if absent: raise ValueError('Supply --configfile; missing '+', '.join(absent))
    for k in ['outdir','run','fasta_dir','tool_bin']:
        c[k]=str(Path(c[k]).expanduser().resolve())
    for k in ['pair_roots','cor_name_files']:
        c[k]=[str(Path(p).expanduser().resolve()) for p in c.get(k,[])]
    samples=c['samples']
    if not isinstance(samples,list) or not samples: raise ValueError('samples must be an explicit nonempty list')
    if len(set(s.casefold() for s in samples))!=len(samples): raise ValueError('Duplicate samples')
    if any(not re.fullmatch(r'[A-Za-z0-9_.-]+',s) or s in ['.','..'] for s in samples): raise ValueError('Unsafe sample name')
    if not c['reference_samples'] or not set(c['reference_samples'])<=set(samples): raise ValueError('Explicit reference_samples must occur in samples')
    if c.get("shared_preprocess") and c.get("shared_pairwise_config"):
        raise ValueError("Use shared_preprocess or shared_pairwise_config, not both")
    if shared:
        pass
    elif c.get("shared_preprocess"):
        c["pair_roots"] = [str(Path(c["outdir"]) / "shared_preprocess/pairwise/region_pairs_by_sample")]
    elif c.get("shared_pairwise_config"):
        spec = Path(c["shared_pairwise_config"]).expanduser().resolve(strict=True)
        c["shared_pairwise_config"] = str(spec)
        shared_out = Path(json.loads(spec.read_text())["output_dir"])
        c["pair_roots"] = [str(shared_out / "pairwise/region_pairs_by_sample")]
    elif not c["pair_roots"] or any(not Path(p).is_dir() for p in c["pair_roots"]):
        raise ValueError("Missing pair_roots directory")
    out=Path(c['outdir']); run=Path(c['run'])
    if c.get('discovery', {}).get('enabled'):
        c["discovery"]["config"]["mask"] = str(out / "inputs/reference.mask.bed")
        if run != out / 'discovery':
            raise ValueError('New discovery must write run=<outdir>/discovery')
    elif out == run or out in run.parents:
        raise ValueError('Output must not contain input run')
    return c

def effective_refine(c, here):
    dataset = c.get('shared_plan', {}).get('dataset', 'SD')
    return dict(outdir=c['outdir']+'/refine',classifier_dir=str(here/'workflow/scripts'),
                tool_bin=c['tool_bin'],cohorts=[dataset],samples=c['samples'],
                statuses=['FAIL','MERGED','DUP'],projection_threshold=.75,sd_coverage_threshold=.75,
                identity_min=.9,align_len_min=1000,matchindel_min=.5,satellite_max=.7,nonrepeat_min_bp=500,
                flank_bp=2000,batch_target_bp=500000,
                near=dict(A_sim=None,B_sim=None,quelenratio=None,reflenratio=None,identity=.005,align_len=100,matchindel=.01,satellite_fraction=.02,nonrepeat_bp=100),
                datasets={dataset:dict(run=c['run'],matrix=c['outdir']+'/pairwise',fasta_dir=c['fasta_dir'])})

def similarity_config(c, here):
    discovery = c['discovery']
    legacy = discovery['config']
    settings = discovery['similarity']
    db_dir = settings.get('kmer_db_dir')
    shared_db = c.get("shared_plan", {}).get("raw_inputs", {}).get("sd_kmer_db")
    if not db_dir and shared_db:
        if Path(shared_db).name != "inter_seg_kmer.pkl":
            raise ValueError("inputs.sd_kmer_db must point to inter_seg_kmer.pkl")
        db_dir = Path(shared_db).parent
    if not db_dir:
        if not c.get('shared_plan', {}).get('dataset', '').startswith('HPRC'):
            raise ValueError('Set discovery.similarity.kmer_db_dir for a non-HPRC2 cohort')
        db_dir = here / 'resources/kmer/HPRC2'
    return dict(
        base_dir=str(Path(legacy['candi_dir']).resolve()) + '/',
        data_dir=str(Path(legacy['data_dir']).resolve()) + '/',
        sam_lis=str(Path(legacy['sample_list']).resolve()),
        kmer_db_dir=str(Path(db_dir).resolve()),
        vcf=str(Path(legacy['vcf']).resolve()),
        gfa=str(Path(legacy['gfa']).resolve()),
        gfabase=settings.get('gfabase', 'gfabase'),
        chromosomes=list((c.get("shared_preprocess") or c.get("bubble_preprocess", {})).get("chromosomes", legacy.get("chromosomes", []))),
        mask=legacy['mask'], name=legacy['name'],
    )


def job_thread_args(config):
    limit = config.get("max_job_threads")
    return ["--max-threads", str(limit)] if limit is not None else []


def discovery_environment(c):
    env = os.environ.copy()
    env["PATH"] = os.pathsep.join([c["tool_bin"], env.get("PATH", os.defpath)])
    return env


def run_similarity(c, here, cores, logfile, marker, settings):
    work = Path(c['outdir']) / 'similarity_work'
    work.mkdir(parents=True, exist_ok=True)
    spec = work / 'config.json'
    spec.write_text(json.dumps(settings, indent=2) + '\n')
    with open(logfile, 'w') as log:
        subprocess.run([
            c.get('snakemake', 'snakemake'), '-s', str(here / 'workflow/similarity/inter_seg.smk'),
            '--configfile', str(spec), '--directory', str(work), '--cores', str(cores),
            '--rerun-incomplete', *job_thread_args(c),
        ], check=True, stdout=log, stderr=subprocess.STDOUT, env=discovery_environment(c))
    Path(marker).write_text(json.dumps(settings, indent=2) + '\n')


def discover(c, here, cores, logfile):
    d=c['discovery']; legacy=dict(d['config'])
    if legacy.get('pan_sd_root','bundled')=='bundled':
        legacy['pan_sd_root']=str(here/'workflow/Pan_SD')
    required=['candi_dir','data_dir','mask','name','sample_list','vcf','gfa','graph_anchor','pan_sd_root']
    missing=[k for k in required if k not in legacy]
    if missing: raise ValueError('Missing discovery.config: '+', '.join(missing))
    for k in ['candi_dir','data_dir','pan_sd_root','graph_anchor']:
        legacy[k]=str(Path(legacy[k]).resolve()).rstrip('/')+'/'
    if Path(legacy['data_dir'],'FA').resolve()!=Path(c['fasta_dir']).resolve():
        raise ValueError('discovery data_dir/FA must equal fasta_dir')
    from sd_cohort import read_sample_list
    if set(read_sample_list(legacy['sample_list']))!=set(c['samples']):
        raise ValueError('discovery sample_list must match samples exactly')
    preprocessing = c.get('shared_preprocess') or c.get('bubble_preprocess')
    if preprocessing:
        legacy['chromosomes'] = list(preprocessing['chromosomes'])
    legacy['base_dir']=c['run'].rstrip('/')+'/'
    legacy['script_dir']=legacy['pan_sd_root']
    stages=d.get('stages',STAGES)
    if not stages or set(stages)-set(STAGES): raise ValueError('Unknown discovery stage')
    root=Path(c['outdir']); work=root/'legacy_work'; work.mkdir(parents=True,exist_ok=True)
    spec=root/'discovery.config.json'; spec.write_text(json.dumps(legacy,indent=2)+'\n')
    with open(logfile,'w') as log:
        for stage in stages:
            subprocess.run([c.get('snakemake','snakemake'),'-s',str(here/'workflow/discovery'/stage),
                            '--configfile',str(spec),'--directory',str(work),'--cores',str(cores),
                            '--rerun-incomplete', *job_thread_args(c)],
                           check=True,stdout=log,stderr=subprocess.STDOUT,env=discovery_environment(c))
