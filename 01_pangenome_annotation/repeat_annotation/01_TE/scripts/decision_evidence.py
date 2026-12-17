"""Retain the selected feature decision and the annotation groups it actually used."""
import csv
import gzip
import shutil
from pathlib import Path

CALL_FIELDS = ['ID', 'Value', 'reason', 'comparison_group', 'target_contig', 'evaluation_ID', 'best_target_ID', 'comparison_target_IDs']
GROUP_FIELDS = ['group', 'source_IDs', 'target_IDs', 'source_rows', 'target_rows',
                'same_rows', 'same_ID_count', 'same_names', 'Value', 'target_contig',
                'background_source_IDs', 'excluded_target_IDs']


def save_decision_evidence(feature_dir, output_dir):
    feature_dir, output_dir = Path(feature_dir), Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    with (feature_dir / 'TE_status.tsv').open(newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        if not set(CALL_FIELDS).issubset(reader.fieldnames or []):
            raise ValueError('Feature status lacks decision fields: ' + str(feature_dir))
        calls = list(reader)
        call_fields = list(reader.fieldnames)
    group_path = feature_dir / 'comparison_groups.tsv'
    groups = []
    if group_path.is_file():
        with group_path.open(newline='') as stream:
            reader = csv.DictReader(stream, delimiter='\t')
            if not set(GROUP_FIELDS).issubset(reader.fieldnames or []):
                raise ValueError('Comparison groups lack evidence fields: ' + str(feature_dir))
            groups = list(reader)
    elif any(r['reason'] in ('ANNOTATION_MATCH', 'ANNOTATION_DIFFERENT') for r in calls):
        raise FileNotFoundError(group_path)
    for name, fields, rows in [('decision_calls.tsv.gz', call_fields, calls),
                               ('comparison_groups.tsv.gz', GROUP_FIELDS, groups)]:
        temporary = output_dir / (name + '.partial')
        with gzip.open(temporary, 'wt', newline='') as stream:
            writer = csv.DictWriter(stream, fields, delimiter='\t', extrasaction='ignore')
            writer.writeheader()
            writer.writerows(rows)
        temporary.replace(output_dir / name)

    # Retain competing target IDs and tie information after feature cleanup.
    candidates = feature_dir / 'annotation_candidates.tsv'
    if candidates.is_file():
        temporary = output_dir / 'annotation_candidates.tsv.gz.partial'
        with candidates.open('rb') as src, gzip.open(temporary, 'wb') as dest:
            shutil.copyfileobj(src, dest)
        temporary.replace(output_dir / 'annotation_candidates.tsv.gz')

    # These are the actual END mapping rows used for scoring, NOT annotation
    # intersections. Retain rows only on the contig selected by the decision.
    from te_orientation import Paths
    paths = Paths(output_dir.parents[2] / 'graph_anchor')
    selected = {(r['ID'], r['target_contig']) for r in calls}
    fields = ['source_ID', 'source_region', 'target_chr', 'target_start', 'target_end',
              'mapped_source_start', 'mapped_source_end', 'sim', 'anno']
    temporary = output_dir / 'score_anchors.tsv.gz.partial'
    with (feature_dir / 'anchor_links.tsv').open(newline='') as stream, \
            gzip.open(temporary, 'wt', newline='') as dest:
        reader = csv.DictReader(stream, delimiter='\t')
        if not set(fields).issubset(reader.fieldnames or []):
            raise ValueError('Missing native END anchor fields')
        writer = csv.DictWriter(dest, fields + ['path_orientation'], delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        for row in reader:
            if (row['source_ID'], row['target_chr']) in selected:
                row['path_orientation'] = paths.anchor(row)
                writer.writerow(row)
    temporary.replace(output_dir / 'score_anchors.tsv.gz')

    # Save native target identities for selected fast-pass mappings.
    fast = {(r['ID'], r['target_contig']) for r in calls
            if r['reason'] == 'SCORE_AND_LENGTH_PASS'}
    temporary = output_dir / 'graph_evidence.tsv.gz.partial'
    with (feature_dir / 'annotation_links.tsv').open(newline='') as stream, \
            gzip.open(temporary, 'wt', newline='') as dest:
        reader = csv.DictReader(stream, delimiter='\t')
        writer = csv.DictWriter(dest, reader.fieldnames, delimiter='\t')
        writer.writeheader()
        for row in reader:
            if (row['source_ID'], row['anchor_chr']) in fast:
                writer.writerow(row)
    temporary.replace(output_dir / 'graph_evidence.tsv.gz')
