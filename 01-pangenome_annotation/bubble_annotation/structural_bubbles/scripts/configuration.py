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


def normalize_mask_input(raw):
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


def _validate_shared_config(raw, base, package, samples, chromosomes):
    raw = normalize_mask_input(raw)
    if not isinstance(raw,dict):
        raise ValueError('Configuration YAML must contain a mapping')
    base, package = Path(base), Path(package)
    unknown = set(raw)-{'dataset','output_dir','reference','inputs','parameters','threads','refine','index','execution','bucket_chromosomes'}
    if unknown:
        raise ValueError('Unknown config keys: '+', '.join(sorted(unknown)))
    sections = dict(reference={'name','haplotype'},inputs={'graph_gfa','graph_gfab','samples','chromosomes','reference_lengths','candidates','mask'},
                    threads={'paths','filter','downstream','refine','blocks'},refine={'enabled'},
                    index={'sample_denominator'},execution={'python','Rscript','gfabase'})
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
    for key in ('samples','chromosomes','candidates','reference_lengths'):
        if not inputs.get(key):
            raise ValueError('Missing inputs.'+key)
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
    from decimal import Decimal, InvalidOperation, ROUND_FLOOR
    ratio_groups = {'low_support': frequency_groups['low_frequency'],
                    'high_support': frequency_groups['high_frequency']}
    sample_count = len(samples)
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
    cfg['threads'] = dict(dict(paths=5, filter=30, downstream=30, refine=5, blocks=30),**raw.get('threads',{}))
    if any(not isinstance(v,int) or isinstance(v,bool) or v<1 for v in cfg['threads'].values()):
        raise ValueError('All thread counts must be positive integers')
    cfg['refine'] = dict(dict(enabled=True),**raw.get('refine',{}))
    if not isinstance(cfg['refine']['enabled'],bool):
        raise ValueError('refine.enabled must be true or false')
    cfg['execution'] = dict(dict(python='python',Rscript='Rscript',gfabase='gfabase'),**raw.get('execution',{}))
    cfg['bucket_chromosomes'] = list(raw.get('bucket_chromosomes',[]))
    sample_manifest = Path(cfg['inputs']['samples'])
    chrom_manifest = Path(cfg['inputs']['chromosomes'])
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
    for source in input_files(cfg):
        if Path(source).is_relative_to(Path(cfg['output_dir'])):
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
    for path in input_files(cfg):
        if not Path(path).is_file():
            raise ValueError('Missing input: '+path)
    out=Path(cfg['output_dir'])
    identity = dict(dataset=cfg['dataset'],reference=cfg['reference'],parameters=cfg['parameters'],
                    index=cfg['index'],refine=cfg['refine'],
                    inputs={})
    state = out/'.input_identity.json'
    if state.exists() and json.loads(state.read_text()) != identity:
        raise ValueError('Input data or analysis parameters changed: choose a new output_dir to avoid reusing legacy caches.')
    pre=out/'work/01_preproc';pre.mkdir(parents=True,exist_ok=True)
    paths=staged_files(cfg)
    ref=cfg['reference'];prefix=ref['name']+'#'+ref['haplotype']+'#'
    chroms={r['chrom'] for r in cfg['chromosomes']}
    from generate_windows import generate_windows
    generate_windows(cfg['inputs']['reference_lengths'], paths['windows'],
                     cfg['parameters']['window_size'], cfg['parameters']['window_step'],
                     chroms, prefix=prefix)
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


def load_shared_config(raw, base, package):
    raw = normalize_mask_input(raw)
    import copy
    base = Path(base)
    if not raw.get('shared_preprocess'):
        raise ValueError('Provide a completed shared_preprocess directory')
    root = Path(resolve(raw['shared_preprocess'], base))
    snapshot = root/'preprocess/raw_config.json'
    manifest = root/'graph_preprocess.json'
    metadata = json.loads(snapshot.read_text())
    shared = json.loads(manifest.read_text())
    if not shared.get('coordinate_root'):
        raise ValueError('Shared manifest has no coordinate_root')
    pre = root/'preprocess/01_preproc'
    normalized = copy.deepcopy(raw)
    normalized.pop('shared_preprocess', None)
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
    cfg = _validate_shared_config(normalized, base, package, samples, chromosomes)
    cfg['input_mode'] = 'shared'
    cfg['shared_preprocess'] = str(root)
    if marker is not None:
        cfg['preprocessing_ok'] = marker
    return cfg


def load_config(raw, base, package):
    raw = normalize_mask_input(raw)
    if not isinstance(raw,dict):
        raise ValueError('Configuration YAML must contain a mapping')
    raw = dict(raw)
    raw.pop('keep_core_intermediates', None)
    if raw.pop('input_mode', 'shared') != 'shared' or 'shared_preprocess_config' in raw or not raw.get('shared_preprocess'):
        raise ValueError('Only shared input is supported. Set shared_preprocess to the completed Graph Preparation output directory.')
    return load_shared_config(raw, base, package)
