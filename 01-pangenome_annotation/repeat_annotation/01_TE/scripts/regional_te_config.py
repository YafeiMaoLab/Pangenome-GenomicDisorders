"""Materialize legacy-format inputs and point TE at the current regional run."""
import csv
import gzip
import json
import sys
from pathlib import Path
import yaml

manifest, base_file, sample_table, chrom_table, workdir, target, *overrides = sys.argv[1:]
work = Path(workdir).resolve()
work.mkdir(parents=True, exist_ok=True)
source = json.loads(Path(manifest).read_text())
cfg = yaml.safe_load(sys.stdin if base_file == '-' else Path(base_file).read_text())
for setting in overrides:
    key, sep, value = setting.partition('=')
    if not sep or key not in {'chrom_parallel','sample_parallel'} or int(value) < 1:
        raise ValueError(f'Invalid stage 03 parallel override: {setting}')
    cfg.setdefault('gene_path_parallel', {})[key] = int(value)

with open(sample_table) as stream:
    samples = list(csv.DictReader(stream, delimiter='\t'))
with open(chrom_table) as stream:
    chroms = [row['chrom'] for row in csv.DictReader(stream, delimiter='\t')]
if not chroms or len(chroms) != len(set(chroms)):
    raise ValueError('Invalid chromosome table')
with (work/'samlis.txt').open('w') as f:
    for row in samples:
        print(row.get('individual') or row['genome'],row['sample'],
              'reference' if row['role']=='reference' else '.',sep='\t',file=f)
graph = json.loads(Path(source['graph']).read_text())
pre = Path(graph['coordinate_root'])
reference_names = {}
with (pre/'reference.lengths.tsv').open() as lengths:
    for line in lengths:
        name, _ = line.split()
        reference_names[name.rsplit('#', 1)[-1]] = name

reference = work/'ref.repeatmasker.bed'
with gzip.open(source['ref_te'],'rt') if source['ref_te'].endswith('.gz') else open(source['ref_te']) as inp:
    with reference.open('w') as f:
        for line in inp:
            if line.strip() and not line.startswith('#'):
                contig, sep, annotation = line.partition('\t')
                f.write(reference_names.get(contig, contig) + sep + annotation)
# Normalize reference contig names to the graph paths used by TE annotations.
mask = work / 'reference.mask.bed'
with mask.open('w') as out:
    if source.get('mask'):
        with open(source['mask']) as inp:
            for number, line in enumerate(inp, 1):
                if not line.strip() or line.startswith('#'):
                    continue
                fields = line.split()
                if len(fields) != 3:
                    raise ValueError(f'mask:{number}: expected chromosome, start, end')
                chrom, start, end = fields
                if int(start) < 0 or int(end) <= int(start):
                    raise ValueError(f'mask:{number}: invalid interval')
                out.write(f"{reference_names.get(chrom, chrom)}\t{start}\t{end}\n")
missing = []
for entry in graph.get('sample_beds', []):
    walk = Path(graph['coordinate_root'])/'Wpath'/entry['sample']/(entry['sample_key']+'_'+entry['chrom']+'.W')
    if walk.stat().st_size and Path(entry['bed']).stat().st_size == 0:
        missing.append(entry['sample']+'/'+entry['chrom'])
if missing:
    raise ValueError(f'{len(missing)} sample chromosome W paths have no graph anchor BED: '
                     + ', '.join(missing[:12]))
anchors = Path(graph['anchor_root'])
flat = work/'graph_anchor'
flat.mkdir(exist_ok=True)
# The original TE anchor consumers expect a single directory of path BED files.
for chrom in chroms:
    for bed in sorted((anchors/chrom).glob('*.bed')):
        dest = flat/bed.name
        if dest.is_symlink() and dest.resolve() == bed.resolve():
            continue
        if dest.exists() or dest.is_symlink():
            raise ValueError(f'Anchor path appears in more than one chromosome: {bed.name}')
        dest.symlink_to(bed.resolve())
fasta = Path(source['assembly_fasta_dir']).resolve()
if fasta.name != 'FA':
    link = work/'FA'
    if not link.is_symlink():
        link.symlink_to(fasta, target_is_directory=True)
    elif link.resolve() != fasta:
        raise ValueError('FASTA directory changed; choose a new output directory')
    data_dir = work
else:
    data_dir = fasta.parent
cfg.pop('pairwise', None)
vendor = Path(__file__).resolve().parents[1] / 'vendor'
# Internal defaults for the original annotation scripts.
legacy_defaults = dict(name=Path(source['graph']).parent.name, threads=30,
                       reg='all', dup_coordinates='contig')
cfg['legacy'] = {**legacy_defaults, **cfg.get('legacy', {})}
cfg['legacy'].update(script_dir=str(vendor / 'sd_helpers'),
                     te_scripts=str(vendor / 'te_helpers'),
                     graph_te_script=str(vendor / 'te_extract/graph_TE_addDEL_panTE.py'),
                     sequence_script=str(vendor / 'te_extract/gene_seq.py'))
cfg['legacy'].update(candi_dir=str(pre.parent), base_dir=str(work/'legacy'),
                     data_dir=str(data_dir), sam_list=str(work/'samlis.txt'),
                     chromosomes=chroms, reg='all', RM=str(reference), TRF=source['ref_trf'],
                     cen=str(mask), acro=str(mask), graph_anchor=str(flat),
                     dup_file=source['dup_add'], dup_te=source['dup_te'])
parent_defaults = dict(python='python3', rscript='Rscript', feature_threads=2)
cfg['parent'] = {**parent_defaults, **cfg.get('parent', {})}
cfg['parent'].update(output_dir=str(work/'parent'), cor_name=str(pre/'cor_name.bed'),
                     dup_regions_in=source['dup_parent'])
cfg.setdefault('nonref', {})
cfg['nonref'].update(output_dir=str(work/'nonref'), pair_root=source['pair_root'],
                      cor_name_files=[str(pre/'cor_name.bed')],
                      source_graph_regions=str(pre/'conti_path/al.can.pos.ori'))
Path(target).write_text(yaml.safe_dump(cfg,sort_keys=False))
