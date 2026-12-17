"""Split GFA P records by region in one pass with bounded buffering.

Output columns match the legacy pandas implementation:
comma count, path ID, nodes, overlaps, region, sample, haplotype, sample_haplotype.
--p is retained for existing Snakefiles; this implementation uses one streaming
reader instead of worker processes repeatedly scanning the entire input table.
"""
import argparse
from collections import OrderedDict
import csv
from datetime import datetime
import os
from pathlib import Path
import sys
import tempfile
import time


def split_paths(input_file, output_dir='.', buffer_mb=64, max_open=64, progress_every=100000):
    if buffer_mb <= 0 or max_open < 1 or progress_every < 1:
        raise ValueError('buffer_mb, max_open and progress_every must be positive')
    csv.field_size_limit(sys.maxsize)
    output_dir = Path(output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    source = Path(input_file).resolve()
    regions = {}  # Insertion order preserves legacy .unique() order in the index.
    handles = OrderedDict()
    buffered = {}
    buffered_bytes = 0
    buffered_rows = 0
    rows = 0
    started = time.monotonic()

    with tempfile.TemporaryDirectory(prefix='.high_freseg_', dir=output_dir) as temporary:
        stage = Path(temporary)

        def flush():
            nonlocal buffered_bytes, buffered_rows
            for region, records in buffered.items():
                if region in handles:
                    handle = handles.pop(region)
                else:
                    if len(handles) >= max_open:
                        _, oldest = handles.popitem(last=False)
                        oldest.close()
                    handle = (stage / (region + '.path.dou.bef')).open('a', newline='')
                handles[region] = handle
                csv.writer(handle, delimiter='\t', lineterminator='\n').writerows(records)
            buffered.clear()
            buffered_bytes = buffered_rows = 0

        try:
            with source.open(newline='') as handle:
                reader = csv.reader(handle, delimiter='\t')
                for record in reader:
                    if not record or record == ['']:
                        continue
                    if len(record) != 4 or record[0] != 'P':
                        raise ValueError(f'{source}:{reader.line_num}: expected a four-column GFA P record')
                    parts = record[1].split('@', 3)
                    if len(parts) < 3 or not all(parts[:3]):
                        raise ValueError(f'{source}:{reader.line_num}: missing region/sample/haplotype in path ID')
                    region, sample, haplotype = parts[:3]
                    if region not in regions:
                        if Path(region).name != region or region in ('.', '..'):
                            raise ValueError(f'Unsafe region filename: {region}')
                        chromosome, separator, interval = region.partition(':')
                        coordinates = interval.split('-')
                        if not separator or len(coordinates) != 2 or not all(x.isdigit() for x in coordinates):
                            raise ValueError(f'{source}:{reader.line_num}: invalid region coordinates: {region}')
                        regions[region] = (chromosome, *coordinates)
                    # Missing path strings make legacy pandas comma counts ambiguous.
                    if record[2] in ('', 'NA', 'NaN', 'nan', 'NULL', 'null', 'None'):
                        raise ValueError(f'{source}:{reader.line_num}: missing node path')
                    overlaps = '' if record[3] in ('NA', 'NaN', 'nan', 'NULL', 'null', 'None') else record[3]
                    result = [record[2].count(','), record[1], record[2], overlaps,
                              region, sample, haplotype, sample + '_' + haplotype]
                    buffered.setdefault(region, []).append(result)
                    buffered_bytes += sum(len(value) for value in record) + len(region) + len(sample)*2 + len(haplotype)*2 + 256
                    buffered_rows += 1
                    rows += 1
                    if buffered_bytes >= buffer_mb * 1024 * 1024 or buffered_rows >= 100000:
                        flush()
                    if rows % progress_every == 0:
                        print(f'[{datetime.now().isoformat(timespec="seconds")}] rows={rows:,} regions={len(regions):,} elapsed={time.monotonic()-started:.1f}s', flush=True)
            flush()
        finally:
            for handle in handles.values():
                handle.close()

        index_name = 'pathin.1k.sim.END.init'
        with (stage / index_name).open('w', newline='') as handle:
            csv.writer(handle, delimiter='\t', lineterminator='\n').writerows(regions.values())
        # Publish only after the complete input has been parsed successfully.
        # The Snakefile's .OK marker is created only after this function returns.
        for region in regions:
            filename = region + '.path.dou.bef'
            os.replace(stage / filename, output_dir / filename)
        os.replace(stage / index_name, output_dir / index_name)

    print(f'DONE rows={rows:,} regions={len(regions):,} elapsed={time.monotonic()-started:.1f}s', flush=True)
    return rows, len(regions)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--i', required=True, help='Four-column GFA P path file')
    parser.add_argument('--p', type=int, default=1, help='Legacy compatibility parameter; streaming engine uses one reader')
    parser.add_argument('--buffer-mb', type=int, default=64)
    parser.add_argument('--max-open', type=int, default=64)
    parser.add_argument('--progress-every', type=int, default=100000)
    args = parser.parse_args()
    if args.p < 1:
        parser.error('--p must be positive')
    print(f'Streaming split: input={args.i} buffer={args.buffer_mb}MiB max_open={args.max_open}; --p={args.p} retained for compatibility', flush=True)
    split_paths(args.i, buffer_mb=args.buffer_mb, max_open=args.max_open,
                progress_every=args.progress_every)


if __name__ == '__main__':
    main()
