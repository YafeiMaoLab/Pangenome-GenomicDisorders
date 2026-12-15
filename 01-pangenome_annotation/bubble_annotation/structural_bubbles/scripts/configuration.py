"""Input contract and layout adapter; no biological calculations occur here."""
import csv
import json
import re
from pathlib import Path

IDENTIFIER = re.compile(r'^[A-Za-z0-9_.-]+$')
DEFAULTS = dict(main_edge_frequency=6, main_small_frequency=23, main_split_frequency=6,
                main_large_frequency=23, refine_edge_frequency=6, refine_small_frequency=6,
                refine_split_frequency=6, refine_large_frequency=23, block_frequency=23,
                path_merge=1000, block_size=1000, block_algorithm='chain', max_chain_span=250,
                bubble_refine_c=100, high_frequency_p=5, window_size=1000, window_step=500)


def require_id(value, label):
    value = str(value)
    if not IDENTIFIER.fullmatch(value) or value in ('.','..'):
        raise ValueError(f'{label}: use letters, numbers, underscore, dot or hyphen: {value!r}')
    return value


def resolve(value, base):
    p = Path(str(value)).expanduser()
    return str((p if p.is_absolute() else base/p).resolve())


def table(path, required):
    with Path(path).open(newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if not reader.fieldnames or not set(required).issubset(reader.fieldnames):
            raise ValueError(f'{path}: required TSV header: {", ".join(required)}')
        rows = [r for r in reader if any(r.values())]
    if not rows:
        raise ValueError(f'Empty manifest: {path}')
    for n, row in enumerate(rows,2):
        if None in row or any(not row.get(key) for key in required):
            raise ValueError(f'{path}:{n}: missing field or incorrect number of columns')
    return rows


def normalize_mask_input(raw):
    """Use inputs.mask, accepting the previous centromeres spelling."""
    if not isinstance(raw, dict):
        return raw
    raw = dict(raw)
    if not isinstance(raw.get('inputs', {}), dict):
        return raw
    inputs = dict(raw.get('inputs', {}))
    if 'centromeres' in inputs:
        old = inputs.pop('centromeres')
        if 'mask' in inputs and inputs['mask'] != old:
            raise ValueError('Specify inputs.mask only; conflicting inputs.centromeres')
        inputs.setdefault('mask', old)
    raw['inputs'] = inputs
    return raw


def load_prepared_config(raw, base, package, _rows=None, _allow_generated=False):
    raw = normalize_mask_input(raw)
    if not isinstance(raw,dict):
        raise ValueError('Configuration YAML must contain a mapping')
    base, package = Path(base), Path(package)
    unknown = set(raw)-{'dataset','output_dir','reference','inputs','parameters','threads','refine','index','execution','bucket_chromosomes'}
    if unknown:
        raise ValueError('Unknown config keys: '+', '.join(sorted(unknown)))
    sections = dict(reference={'name','haplotype'},inputs={'graph_gfa','graph_gfab','samples','chromosomes','windows','reference_lengths','candidates','mask'},
                    threads={'paths','filter','downstream','refine','blocks','preprocess_alignment','preprocess_orientation'},refine={'enabled'},
                    index={'sample_denominator'},execution={'python','Rscript','gfabase','bcftools'})
    for section,allowed in sections.items():
        value=raw.get(section,{})
        if not isinstance(value,dict):
            raise ValueError(section+' must be a mapping')
        unknown=set(value)-allowed
        if unknown:
            raise ValueError('Unknown '+section+' keys: '+', '.join(sorted(unknown)))
    cfg = dict(raw)
    cfg['dataset'] = require_id(raw.get('dataset','cohort'),'dataset')
    ref = raw.get('reference',{})
    cfg['reference'] = dict(name=require_id(ref.get('name',''),'reference.name'), haplotype=str(ref.get('haplotype',0)))
    if not cfg['reference']['haplotype'].isdigit():
        raise ValueError('reference.haplotype must be a nonnegative integer')
    inputs = raw.get('inputs',{})
    for key in ('samples','chromosomes','candidates'):
        if not inputs.get(key):
            raise ValueError('Missing inputs.'+key)
    if not inputs.get('windows') and not inputs.get('reference_lengths'):
        raise ValueError('Supply inputs.windows or inputs.reference_lengths')
    if bool(inputs.get('graph_gfa')) == bool(inputs.get('graph_gfab')):
        raise ValueError('Set exactly one of inputs.graph_gfa and inputs.graph_gfab')
    cfg['inputs'] = {k:resolve(v,base) if v is not None else None for k,v in inputs.items()}
    cfg['output_dir'] = resolve(raw.get('output_dir','results'),base)
    cfg['package'] = str(package.resolve())
    for label, path in [('output_dir',cfg['output_dir']),('pipeline directory',cfg['package'])]:
        if re.search(r'\s',path):
            raise ValueError(label+' must not contain whitespace (legacy shell interface)')
    parameters = dict(raw.get('parameters', {}))
    frequency_groups = {
        'low_frequency': ('main_edge_frequency', 'main_split_frequency',
                          'refine_edge_frequency', 'refine_split_frequency'),
        'high_frequency': ('main_small_frequency', 'main_large_frequency',
                           'refine_small_frequency', 'refine_large_frequency', 'block_frequency'),
    }
    for alias, targets in frequency_groups.items():
        if alias not in parameters:
            continue
        value = parameters.pop(alias)
        if not isinstance(value, int) or isinstance(value, bool) or value < 1:
            raise ValueError('parameters.'+alias+' must be a positive integer')
        for target in targets:
            if target in parameters and parameters[target] != value:
                raise ValueError('Conflicting frequency settings: '+alias+' and '+target)
            parameters[target] = value
    # Ratios use actual sample-table rows, including the reference, not window paths.
    from decimal import Decimal, InvalidOperation, ROUND_FLOOR
    ratio_groups = {'low_support': frequency_groups['low_frequency'],
                    'high_support': frequency_groups['high_frequency']}
    sample_count = len(_rows[0]) if _rows is not None else len(table(cfg['inputs']['samples'], ['sample','role','w_name','regions','w_path']))
    scaling = {}
    for alias, targets in ratio_groups.items():
        if alias not in parameters:
            continue
        value = parameters.pop(alias)
        try:
            ratio = Decimal(str(value))
        except InvalidOperation:
            raise ValueError('parameters.'+alias+' must be a ratio between 0 and 1')
        if not ratio.is_finite() or not 0 <= ratio <= 1:
            raise ValueError('parameters.'+alias+' must be a ratio between 0 and 1')
        threshold = int((ratio * sample_count).to_integral_value(rounding=ROUND_FLOOR))
        for target in targets:
            if target in parameters and parameters[target] != threshold:
                raise ValueError('Conflicting frequency settings: '+alias+' and '+target)
            parameters[target] = threshold
        scaling[alias] = dict(ratio=str(ratio), sample_count=sample_count, threshold=threshold)
    cfg['support_scaling'] = scaling
    cfg['parameters'] = dict(DEFAULTS, **parameters)
    extra = set(cfg['parameters'])-set(DEFAULTS)
    if extra:
        raise ValueError('Unknown parameters: '+', '.join(sorted(extra)))
    for key,value in cfg['parameters'].items():
        if key == 'block_algorithm':
            if value not in ('legacy','chain'):
                raise ValueError('block_algorithm must be legacy or chain')
        elif not isinstance(value,int) or isinstance(value,bool) or value < (0 if key.endswith('_frequency') else 1):
            raise ValueError('parameters.'+key+' must be '+('a nonnegative' if key.endswith('_frequency') else 'a positive')+' integer')
    if cfg['parameters']['path_merge'] != cfg['parameters']['block_size']:
        raise ValueError('path_merge must equal block_size: downstream scripts read .filt.<block_size>')
    cfg['threads'] = dict(dict(paths=5, filter=30, downstream=30, refine=5, blocks=30, preprocess_alignment=4, preprocess_orientation=30),**raw.get('threads',{}))
    if any(not isinstance(v,int) or isinstance(v,bool) or v<1 for v in cfg['threads'].values()):
        raise ValueError('All thread counts must be positive integers')
    cfg['refine'] = dict(dict(enabled=True),**raw.get('refine',{}))
    if not isinstance(cfg['refine']['enabled'],bool):
        raise ValueError('refine.enabled must be true or false')
    cfg['execution'] = dict(dict(python='python',Rscript='Rscript',gfabase='gfabase',bcftools='bcftools'),**raw.get('execution',{}))
    cfg['bucket_chromosomes'] = list(raw.get('bucket_chromosomes',[]))
    sample_manifest = Path(cfg['inputs']['samples'])
    chrom_manifest = Path(cfg['inputs']['chromosomes'])
    samples = _rows[0] if _rows is not None else table(sample_manifest,['sample','role','w_name','regions','w_path'])
    for row in samples:
        row['sample'] = require_id(row['sample'],'sample')
        row['w_name'] = require_id(row['w_name'],'w_name')
        if row['role'] not in ('reference','sample'):
            raise ValueError('Sample role must be reference or sample: '+row['sample'])
        row['individual'] = require_id(row.get('individual') or row['sample'],'individual')
        row['regions'] = resolve(row['regions'],sample_manifest.parent)
        row['w_path'] = resolve(row['w_path'],sample_manifest.parent)
        if '{chrom}' not in row['w_path']:
            raise ValueError('Each w_path must include {chrom}: '+row['sample'])
        if set(re.findall(r'{([^{}]+)}',row['w_path'])) != {'chrom'}:
            raise ValueError('Only {chrom} is supported in w_path')
    for field in ('sample','w_name'):
        if len({r[field] for r in samples}) != len(samples):
            raise ValueError('Duplicate '+field+' in sample manifest')
    refs = [r for r in samples if r['role']=='reference']
    if len(refs)!=1:
        raise ValueError('Sample manifest must contain exactly one reference row')
    chromosomes = _rows[1] if _rows is not None else table(chrom_manifest,['chrom','ref_nodes','vcf'])
    for row in chromosomes:
        row['chrom'] = require_id(row['chrom'],'chrom')
        row['ref_nodes'] = resolve(row['ref_nodes'],chrom_manifest.parent)
        row['vcf'] = resolve(row['vcf'],chrom_manifest.parent)
    if len({r['chrom'] for r in chromosomes})!=len(chromosomes):
        raise ValueError('Duplicate chromosome in manifest')
    chroms = [r['chrom'] for r in chromosomes]
    if set(cfg['bucket_chromosomes'])-set(chroms):
        raise ValueError('bucket_chromosomes contains a chromosome absent from the manifest')
    cfg['samples'],cfg['chromosomes'] = samples,chromosomes
    cfg['index'] = dict(dict(sample_denominator=len(samples)),**raw.get('index',{}))
    denominator = cfg['index']['sample_denominator']
    if denominator is None:
        cfg['index']['sample_denominator'] = len(samples)
    elif not isinstance(denominator,int) or isinstance(denominator,bool) or denominator<1:
        raise ValueError('index.sample_denominator must be a positive integer or null')
    # Reject source files under this new output root, preventing accidental in-place runs.
    for source in input_files(cfg):
        if not _allow_generated and Path(source).is_relative_to(Path(cfg['output_dir'])):
            raise ValueError('Input data must be outside output_dir: '+source)
    return cfg


def input_files(cfg):
    result = [v for v in cfg['inputs'].values() if v]
    if cfg.get('preprocessing_ok'):
        result.append(cfg['preprocessing_ok'])
    for row in cfg['samples']:
        result.append(row['regions'])
        result.extend(row['w_path'].format(chrom=c['chrom']) for c in cfg['chromosomes'])
    for row in cfg['chromosomes']:
        result.extend([row['ref_nodes'],row['vcf']])
    return sorted(set(result))


def staged_files(cfg):
    pre=Path(cfg['output_dir'])/'work/01_preproc'
    return dict(
        samples=str(pre/'samples.lis'), names=str(pre/'cor_name.bed'), windows=str(pre/'cor_window.bed'),
        candidates=str(pre/'conti_path/al.can.pos.ori'),centromeres=str(pre/'mask.bed'),
        regions=[str(pre/'Wpath'/r['sample']/'temp') for r in cfg['samples']],
        wpaths=[str(pre/'Wpath'/r['sample']/(r['w_name']+'_'+c['chrom']+'.W')) for r in cfg['samples'] for c in cfg['chromosomes']],
        nodes=[str(pre/'spli_reg'/(c['chrom']+'.posCHM.txt')) for c in cfg['chromosomes']],
        vcfs=[str(pre/'spli_vcf'/c['chrom']/(c['chrom']+'.vcf')) for c in cfg['chromosomes']])


def link(source,target):
    source,target=Path(source),Path(target)
    target.parent.mkdir(parents=True,exist_ok=True)
    if target.is_symlink():
        if target.resolve()==source.resolve():
            return
        target.unlink()
    elif target.exists():
        raise ValueError('Refusing to replace a non-symlink input adapter: '+str(target))
    target.symlink_to(source)


def prepare(cfg):
    """Validate external data, normalize naming and expose legacy filenames by symlink."""
    for path in input_files(cfg):
        if not Path(path).is_file():
            raise ValueError('Missing input: '+path)
    out=Path(cfg['output_dir'])
    identity = dict(dataset=cfg['dataset'],reference=cfg['reference'],parameters=cfg['parameters'],
                    index=cfg['index'],refine=cfg['refine'],
                    inputs={p:dict(size=Path(p).stat().st_size,mtime_ns=Path(p).stat().st_mtime_ns) for p in source_files(cfg)})
    state = out/'.input_identity.json'
    if state.exists() and json.loads(state.read_text()) != identity:
        raise ValueError('Input data or analysis parameters changed: choose a new output_dir to avoid reusing legacy caches.')
    pre=out/'work/01_preproc';pre.mkdir(parents=True,exist_ok=True)
    paths=staged_files(cfg)
    ref=cfg['reference'];prefix=ref['name']+'#'+ref['haplotype']+'#'
    chroms={r['chrom'] for r in cfg['chromosomes']}
    if cfg['inputs'].get('reference_lengths'):
        from generate_windows import generate_windows
        generate_windows(cfg['inputs']['reference_lengths'], paths['windows'],
                         cfg['parameters']['window_size'], cfg['parameters']['window_step'],
                         chroms, regions=cfg.get('raw_inputs', {}).get('regions_bed'), prefix=prefix)
    else:
        windows=[];seen=set()
        for n,line in enumerate(Path(cfg['inputs']['windows']).read_text().splitlines(),1):
            if not line.strip() or line.startswith('#'):
                continue
            z=line.split()
            if len(z)<3:
                raise ValueError(f'windows:{n}: expected at least 3 columns')
            c=z[0][len(prefix):] if z[0].startswith(prefix) else z[0]
            if c not in chroms:
                continue
            a,b=map(int,z[1:3])
            if a<0 or b<a:
                raise ValueError(f'windows:{n}: invalid interval')
            z[0]=prefix+c;windows.append('\t'.join(z));seen.add(c)
        if chroms-seen:
            raise ValueError('No input windows for: '+', '.join(sorted(chroms-seen)))
        Path(paths['windows']).write_text('\n'.join(windows)+'\n')
    masks={}
    if cfg['inputs'].get('mask'):
        for n,line in enumerate(Path(cfg['inputs']['mask']).read_text().splitlines(),1):
            if not line.strip() or line.startswith('#'):
                continue
            z=line.split();c=z[0][len(prefix):] if z[0].startswith(prefix) else z[0]
            if c not in chroms:
                continue
            a,b=map(int,z[1:3])
            if c in masks or a<0 or b<=a:
                raise ValueError('Mask interface currently requires exactly one valid interval per chromosome: '+c)
            masks[c]=(a,b)
        if chroms-set(masks):
            raise ValueError('Missing mask interval for: '+', '.join(sorted(chroms-set(masks))))
    else:
        masks={c:(0,0) for c in chroms}
    Path(paths['centromeres']).write_text(''.join(f'{r["chrom"]}\t{masks[r["chrom"]][0]}\t{masks[r["chrom"]][1]}\n' for r in cfg['chromosomes']))
    Path(paths['samples']).write_text(''.join(f'{r["individual"]}\t{r["sample"]}\t'+('reference' if r['role']=='reference' else '.')+'\n' for r in cfg['samples']))
    Path(paths['names']).write_text(''.join(f'{r["sample"]}\t{r["w_name"]}\n' for r in cfg['samples']))
    link(cfg['inputs']['candidates'],paths['candidates'])
    for row,target in zip(cfg['samples'],paths['regions']):
        link(row['regions'],target)
    for sample in cfg['samples']:
        for chrom in cfg['chromosomes']:
            target=pre/'Wpath'/sample['sample']/(sample['w_name']+'_'+chrom['chrom']+'.W')
            link(sample['w_path'].format(chrom=chrom['chrom']),target)
    for row,target in zip(cfg['chromosomes'],paths['nodes']):
        link(row['ref_nodes'],target)
    for row,target in zip(cfg['chromosomes'],paths['vcfs']):
        link(row['vcf'],target)
    state.write_text(json.dumps(identity,indent=2)+'\n')
    (out/'effective_config.json').write_text(json.dumps(cfg,indent=2)+'\n')


def source_files(cfg):
    """External inputs only: generated intermediates must not invalidate identity."""
    if cfg.get('input_mode') != 'raw':
        return input_files(cfg)
    return sorted({v for v in cfg['raw_inputs'].values() if v})


def load_shared_config(raw, base, package):
    """Reuse completed shared preprocessing without external TSV manifests."""
    raw = normalize_mask_input(raw)
    import copy
    base = Path(base)
    automatic = raw.get('shared_preprocess_config')
    if automatic:
        from shared_preprocessing import load_shared_spec
        configfile = resolve(automatic, base)
        workflow = str(Path(package).resolve().parents[1] / 'graph_preparation/Snakefile')
        metadata, dependencies = load_shared_spec(configfile, workflow)
        root = Path(metadata['output_dir'])
        if raw.get('shared_preprocess') and resolve(raw['shared_preprocess'], base) != str(root):
            raise ValueError('shared_preprocess must match upstream output_dir')
    else:
        if not raw.get('shared_preprocess'):
            raise ValueError('Provide shared_preprocess_config or a completed shared_preprocess directory')
        root = Path(resolve(raw['shared_preprocess'], base))
    manifest = root/'graph_preprocess.json'
    snapshot = root/'preprocess/raw_config.json'
    if automatic:
        shared = {'coordinate_root': str(root/'preprocess/01_preproc')}
    else:
        metadata = json.loads(snapshot.read_text())
        shared = json.loads(manifest.read_text())
    if not shared.get('coordinate_root'):
        raise ValueError('Shared manifest has no coordinate_root')
    pre = root/'preprocess/01_preproc'
    normalized = copy.deepcopy(raw)
    normalized.pop('input_mode', None)
    normalized.pop('shared_preprocess', None)
    normalized.pop('shared_preprocess_config', None)
    marker = normalized.pop('preprocessing_ok', None)
    if marker is not None:
        marker = resolve(marker, base)
        if not Path(marker).is_file():
            raise ValueError('Preprocessing completion marker missing: '+marker)
    expected = metadata['reference']
    normalized.setdefault('reference', expected)
    ref = normalized['reference']
    if str(ref.get('name')) != str(expected['name']) or str(ref.get('haplotype', 0)) != str(expected['haplotype']):
        raise ValueError('Reference must match shared preprocessing reference')
    normalized.setdefault('dataset', metadata['dataset'])
    overrides = normalized.get('inputs', {})
    unknown = set(overrides)-{'graph_gfa','graph_gfab','mask'}
    if unknown:
        raise ValueError('Shared inputs are automatic; unsupported overrides: '+', '.join(sorted(unknown)))
    samples = copy.deepcopy(metadata['samples'])
    chromosomes = copy.deepcopy(metadata['chromosomes'])
    for row in samples:
        row['regions'] = str(pre/'Wpath'/row['sample']/'temp')
        row['w_path'] = str(pre/'Wpath'/row['sample']/(row['w_name']+'_{chrom}.W'))
    for row in chromosomes:
        row['ref_nodes'] = str(pre/'spli_reg'/(row['chrom']+'.posCHM.txt'))
        row['vcf'] = str(pre/'spli_vcf'/row['chrom']/(row['chrom']+'.vcf'))
    # These provenance files replace external sample/chromosome TSV dependencies.
    inputs = dict(samples=str(snapshot), chromosomes=str(manifest),
                  reference_lengths=shared.get('reference_lengths', str(pre/'reference.lengths.tsv')),
                  candidates=str(pre/'conti_path/al.can.pos.ori'),
                  mask=overrides.get('mask', metadata.get('inputs', {}).get('mask', metadata.get('inputs', {}).get('centromeres'))))
    if overrides.get('graph_gfa') or overrides.get('graph_gfab'):
        inputs.update({k: overrides[k] for k in ('graph_gfa','graph_gfab') if overrides.get(k)})
    else:
        original = metadata.get('raw_inputs', metadata.get('inputs', {}))
        key = 'graph_gfab' if original.get('graph_gfab') else 'graph_gfa'
        if not original.get(key):
            raise ValueError('Supply inputs.graph_gfa or inputs.graph_gfab')
        inputs[key] = original[key]
    normalized['inputs'] = inputs
    cfg = load_prepared_config(normalized, base, package, (samples, chromosomes))
    cfg['input_mode'] = 'shared'
    cfg['shared_preprocess'] = str(root)
    if automatic:
        cfg['shared_preprocess_config'] = configfile
        cfg['shared_workflow'] = workflow
        cfg['shared_dependencies'] = dependencies
        cfg['shared_plan'] = metadata
    if marker is not None:
        cfg['preprocessing_ok'] = marker
    return cfg


def load_config(raw, base, package):
    raw = normalize_mask_input(raw)
    if not isinstance(raw,dict):
        raise ValueError('Configuration YAML must contain a mapping')
    mode=raw.get('input_mode','shared' if (raw.get('shared_preprocess_config') or raw.get('shared_preprocess')) else ('raw' if raw.get('inputs',{}).get('vcf') else 'prepared'))
    if mode == 'shared':
        return load_shared_config(raw, base, package)
    if mode not in ('raw','prepared'):
        raise ValueError('input_mode must be raw, prepared or shared')
    normalized=dict(raw);normalized.pop('input_mode',None)
    if mode=='prepared':
        cfg=load_prepared_config(normalized,base,package)
        cfg['input_mode']='prepared'
        return cfg
    base=Path(base)
    inputs=raw.get('inputs',{})
    allowed={'graph_gfa','graph_gfab','vcf','samples','chromosomes','mask','regions_bed'}
    if set(inputs)-allowed:
        raise ValueError('Unknown raw inputs: '+', '.join(sorted(set(inputs)-allowed)))
    for key in ('graph_gfa','vcf','samples','chromosomes'):
        if not inputs.get(key):
            raise ValueError('Raw input mode requires inputs.'+key)
    external={k:resolve(v,base) if v is not None else None for k,v in inputs.items()}
    output=Path(resolve(raw.get('output_dir','results'),base))
    pre=output/'preprocess/01_preproc'
    samples=table(external['samples'],['sample','genome','haplotype','role'])
    for row in samples:
        row['genome']=require_id(row['genome'],'genome')
        row['haplotype']=str(row['haplotype'])
        if not row['haplotype'].isdigit():
            raise ValueError('Sample haplotype must be a nonnegative integer: '+row['sample'])
        row['individual']=row.get('individual') or row['genome']
        row['w_name']=row['genome']+'_'+row['haplotype']
        row['regions']=str(pre/'Wpath'/row['sample']/'temp')
        row['w_path']=str(pre/'Wpath'/row['sample']/(row['w_name']+'_{chrom}.W'))
    chromosomes=table(external['chromosomes'],['chrom'])
    for row in chromosomes:
        row['ref_nodes']=str(pre/'spli_reg'/(row['chrom']+'.posCHM.txt'))
        row['vcf']=str(pre/'spli_vcf'/row['chrom']/(row['chrom']+'.vcf'))
        row['vcf_chrom']=row.get('vcf_chrom') or row['chrom']
        if any(c.isspace() for c in row['vcf_chrom']):
            raise ValueError('VCF contig names may not contain whitespace')
    normalized['inputs']=dict(samples=external['samples'],chromosomes=external['chromosomes'],
        reference_lengths=str(pre/'reference.lengths.tsv'),candidates=str(pre/'conti_path/al.can.pos.ori'),
        mask=external.get('mask'))
    graph_key='graph_gfab' if external.get('graph_gfab') else 'graph_gfa'
    normalized['inputs'][graph_key]=external[graph_key]
    cfg=load_prepared_config(normalized,base,package,(samples,chromosomes),True)
    ref=next(r for r in cfg['samples'] if r['role']=='reference')
    if ref['genome']!=cfg['reference']['name'] or ref['haplotype']!=cfg['reference']['haplotype']:
        raise ValueError('Reference sample genome/haplotype must match reference.name/haplotype')
    cfg['input_mode']='raw';cfg['raw_inputs']=external
    for path in source_files(cfg):
        if Path(path).is_relative_to(output):
            raise ValueError('Raw source data must be outside output_dir: '+path)
    return cfg


def write_raw_spec(cfg):
    """Protect raw preprocessing from stale sample files before any task writes."""
    for source in source_files(cfg):
        if not Path(source).is_file():
            raise ValueError('Missing raw input: '+source)
    root=Path(cfg['output_dir'])/'preprocess';root.mkdir(parents=True,exist_ok=True)
    identity=dict(dataset=cfg['dataset'],reference=cfg['reference'],parameters=cfg['parameters'],
        index=cfg['index'],refine=cfg['refine'],
        inputs={p:dict(size=Path(p).stat().st_size,mtime_ns=Path(p).stat().st_mtime_ns) for p in source_files(cfg)})
    marker=root/'.source_identity.json'
    if marker.exists() and json.loads(marker.read_text())!=identity:
        raise ValueError('Raw inputs or analysis parameters changed: choose a new output_dir')
    marker.write_text(json.dumps(identity,indent=2)+'\n')
    (root/'raw_config.json').write_text(json.dumps(cfg,indent=2)+'\n')
    pre=root/'01_preproc';pre.mkdir(exist_ok=True)
    (pre/'cor_name.bed').write_text(''.join(f'{r["sample"]}\t{r["w_name"]}\n' for r in cfg['samples']))
