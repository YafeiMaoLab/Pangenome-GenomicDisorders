"""Remove reproducible TE work files after successful matrix export."""
import argparse
import json
import os
from pathlib import Path
import shutil


def cleanup(output_dir, name):
    root = Path(output_dir).resolve()
    matrices = root / 'matrices' / name
    final = root / 'final_results'
    required = [final / (name + suffix) for suffix in (
        '.all_TE.matrix.tsv.gz', '.all_TE.AF.tsv.gz')]
    required += [final / (name + '.all_TE.annotations.tsv'),
                 matrices / (name + '.all_TE.annotations.full.tsv'),
                 root / 'te_compute/nonref/complete.json']
    for path in required:
        if not path.is_file():
            raise FileNotFoundError('Cleanup requires completed results: ' + str(path))
    compute = root / 'te_compute'
    spec = json.loads((compute / 'nonref/inputs.resolved.json').read_text())
    for sample in [*spec['targets'], spec.get('reference_sample') or spec['chm13_sample']]:
        required_annotation = compute / 'nonref/matrix_labeled_annotations' / (sample + '.bed')
        if not required_annotation.is_file():
            raise FileNotFoundError('Cleanup requires labeled sample annotation: ' + str(required_annotation))
    # Public annotation files can be links into work directories: preserve their data first.
    for sample in (compute / 'parent').glob('*'):
        if sample.is_dir() and not sample.is_symlink():
            for path in sample.iterdir():
                if path.is_symlink():
                    if not path.is_file():
                        raise FileNotFoundError('Broken annotation link: ' + str(path))
                    temporary = path.with_name(path.name + '.cleanup-copy')
                    shutil.copy2(path, temporary)
                    temporary.replace(path)
    removed = []

    def remove(path):
        if path.is_symlink() or path.is_file():
            path.unlink()
        elif path.is_dir():
            shutil.rmtree(path)
        else:
            return
        removed.append(str(path.relative_to(root)))

    for sample in (compute / 'parent').glob('*'):
        if sample.is_dir() and not sample.is_symlink():
            for name_ in ('parent_filter', 'feature_work', 'nonref_work', '_tmp'):
                remove(sample / name_)
    for name_ in ('feature', 'prepared', 'pairwise', 'raw', '_tmp'):
        remove(compute / 'nonref' / name_)
    # Retain the reference TE BED needed to interpret reference matrix IDs.
    legacy = compute / 'legacy'
    keep = legacy / '02_index_construction/TE_div/pre_data/RM_TE_final.bed'

    def prune(directory):
        for path in directory.iterdir():
            if path == keep:
                continue
            if path in keep.parents and path.is_dir() and not path.is_symlink():
                prune(path)
            else:
                remove(path)
    if legacy.is_dir() and not legacy.is_symlink():
        prune(legacy)
    for directory in (compute / 'prepared').glob('work_*'):
        remove(directory)
    for suffix in ('.all_TE.matrix.tsv.gz', '.all_TE.AF.tsv.gz', '.all_TE.annotations.tsv',
                   '.reference.matrix.tsv.gz', '.nonreference.matrix.tsv.gz'):
        remove(matrices / (name + suffix))
    for filename in ('reference.ID_mapping.tsv', 'nonreference.ID_mapping.tsv'):
        remove(matrices / filename)
    remove(matrices / '_cache')
    # Expose all target-sample annotations and the reference annotation together.
    spec = json.loads((compute / 'nonref/inputs.resolved.json').read_text())
    targets = [(sample, compute / 'nonref/matrix_labeled_annotations' / (sample + '.bed'))
               for sample in [*spec['targets'], spec.get('reference_sample') or spec['chm13_sample']]]
    links = final / 'sample_annotations'
    links.mkdir(exist_ok=True)
    for sample, source in targets:
        if not source.is_file():
            raise FileNotFoundError('Missing sample annotation: ' + str(source))
        destination = links / (sample + '.bed')
        if destination.is_symlink():
            if destination.resolve() == source.resolve():
                continue
            destination.unlink()
        elif destination.exists():
            raise FileExistsError('Expected annotation symlink: ' + str(destination))
        destination.symlink_to(os.path.relpath(source.resolve(), links))
    return removed


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output-dir', required=True)
    parser.add_argument('--name', required=True)
    args = parser.parse_args()
    removed = cleanup(args.output_dir, args.name)
    print('Removed {} intermediate paths'.format(len(removed)))
