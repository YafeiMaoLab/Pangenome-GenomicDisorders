import csv
import json
from pathlib import Path

import yaml


def read_settings(settings, config_dir):
    required = {'shared_output_dir', 'output_dir'}
    parallel_keys = {'chrom_parallel', 'sample_parallel'}
    allowed = required | {'te_parameters', 'te_base_config', 'samples', 'chromosomes', 'mask'} | parallel_keys
    missing, unknown = required - settings.keys(), settings.keys() - allowed
    if missing or unknown:
        raise ValueError(f'Missing fields: {sorted(missing)}. Unknown fields: {sorted(unknown)}.')
    algorithm_keys = {'te_parameters', 'te_base_config'} & settings.keys()
    if len(algorithm_keys) != 1:
        raise ValueError('Set exactly one of te_parameters or te_base_config.')
    if 'te_parameters' in settings and not isinstance(settings['te_parameters'], dict):
        raise ValueError('te_parameters must be a YAML mapping')
    resolved = {key: (config_dir / value).resolve() if key not in parallel_keys | {'te_parameters'}
                else value for key, value in settings.items() if value is not None}
    resolved['cohort'] = resolved['shared_output_dir'].name
    if not resolved['cohort']:
        raise ValueError('shared_output_dir must name a preprocessing results directory')
    for key in parallel_keys & resolved.keys():
        resolved[key] = int(resolved[key])
        if resolved[key] < 1:
            raise ValueError(f'{key} must be at least 1')
    return resolved


def require_file(path):
    if not path.is_file():
        raise FileNotFoundError(path)
    return path


def write_yaml(path, data):
    contents = yaml.safe_dump(data, sort_keys=False)
    if path.exists() and path.read_text() == contents:
        return
    tmp = path.with_suffix('.yaml.tmp')
    tmp.write_text(contents)
    tmp.replace(path)


def resolve_inputs(settings):
    shared = settings['shared_output_dir']
    output = settings['output_dir']
    if output.is_relative_to(shared) or shared.is_relative_to(output):
        raise ValueError('Choose an output_dir separate from shared_output_dir.')
    manifest_path = require_file(shared / 'graph_preprocess.json')
    manifest = json.loads(manifest_path.read_text())
    raw = manifest['raw_inputs'].copy()
    for key in ('samples', 'chromosomes'):
        if key in settings:
            raw[key] = str(settings[key])
    for key in ('assembly_fasta_dir', 'reference_repeatmasker', 'reference_trf'):
        if not raw.get(key):
            raise ValueError('Shared preprocessing manifest is missing inputs.' + key +
                             '; add it to the preprocessing YAML and update graph_preprocess.json')
        settings[key] = Path(raw[key])
    if not settings['assembly_fasta_dir'].is_dir():
        raise FileNotFoundError(settings['assembly_fasta_dir'])
    mask = settings.get('mask') or raw.get('mask') or raw.get('centromeres')
    settings['mask'] = require_file(Path(mask)) if mask else None
    samples = require_file(Path(raw['samples']))
    chromosomes = require_file(Path(raw['chromosomes']))
    with chromosomes.open(newline='') as handle:
        chroms = [row['chrom'] for row in csv.DictReader(handle, delimiter='\t')]
    with samples.open(newline='') as handle:
        sample_rows = list(csv.DictReader(handle, delimiter='\t'))
    sample_ids = [row['sample'] for row in sample_rows]
    expected = {(row['sample'], row['genome'] + '_' + row['haplotype'], chrom)
                for row in sample_rows for chrom in chroms}
    observed = {(row['sample'], row['sample_key'], row['chrom'])
                for row in manifest['sample_beds']}
    if len(sample_ids) != len(set(sample_ids)) or len(chroms) != len(set(chroms)) or expected != observed:
        raise ValueError('Sample and chromosome tables must match the shared manifest.')
    fasta = settings['assembly_fasta_dir']
    for name in sample_ids:
        require_file(fasta / f'{name}.fa')
        require_file(fasta / f'{name}.fa.fai')
    coords = shared / 'preprocess/01_preproc'
    pairwise = shared / 'pairwise'
    require_file(pairwise / 'pairwise.complete.json')
    require_file(settings['reference_repeatmasker'])
    require_file(settings['reference_trf'])
    if 'te_base_config' in settings:
        require_file(settings['te_base_config'])
    return {
        'samples': str(samples), 'chromosome_table': str(chromosomes),
        'chromosomes': chroms, 'sample_ids': sample_ids,
        'assembly_fasta_dir': str(fasta),
        'output_dir': str(output / 'te_preprocess'),
        'dup_candidates_dir': str(shared / 'dup'), 'wpath_dir': str(coords / 'Wpath'),
        'fasta_files': [str(fasta / f'{sample}{suffix}') for sample in sample_ids
                        for suffix in ('.fa', '.fa.fai')],
    }
