"""Convert phased BUBBLE VCF and reference windows to the legacy SD layout."""
from collections import deque
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from itertools import islice
import gzip
from pathlib import Path
import re


def write_vcf(source, chromosome, names_path, geno, reg, coordinates, header, threads=1):
    aliases = {}
    for line in Path(names_path).read_text().splitlines():
        if line.strip():
            _, graph_name, *_ = line.replace("#", "_").split("\t")
            individual, haplotype = graph_name.rsplit("_", 1)
            aliases.setdefault(individual, set()).add(haplotype)

    opener = gzip.open if str(source).endswith(".gz") else open
    with ExitStack() as stack:
        src = stack.enter_context(opener(source, "rt"))
        full, rows, coords, head = [
            stack.enter_context(open(path, "w")) for path in (geno, reg, coordinates, header)
        ]
        columns = None
        for line in src:
            if line.startswith("##"):
                full.write(line)
                continue
            fields = line.rstrip("\r\n").split("\t")
            if line.startswith("#CHROM\t"):
                columns = []
                labels = []
                for index, sample in enumerate(fields[9:], 9):
                    haps = sorted(aliases.get(sample, ()))
                    if haps == ["0"]:
                        columns.append((index, 1))
                        labels.append(sample)
                    elif haps == ["1", "2"]:
                        columns.append((index, 2))
                        labels.extend([sample + "_1", sample + "_2"])
                    else:
                        raise ValueError(f"Cannot resolve VCF sample {sample} using {names_path}")
                header_line = "\t".join(fields[:9] + labels) + "\n"
                full.write(header_line)
                head.write(header_line)
                break
            raise ValueError(f"Missing VCF header in {source}")
        if columns is None:
            raise ValueError(f"Missing VCF header in {source}")

        def batches():
            records = (line for line in src if line.split("\t", 1)[0] == chromosome)
            while batch := list(islice(records, 128)):
                yield batch

        if threads == 1:
            for batch in batches():
                records, positions = convert_batch(batch, columns)
                full.write(records)
                rows.write(records)
                coords.write(positions)
        else:
            with ProcessPoolExecutor(max_workers=threads) as pool:
                pending = deque()
                for batch in batches():
                    pending.append(pool.submit(convert_batch, batch, columns))
                    if len(pending) >= threads * 2:
                        records, positions = pending.popleft().result()
                        full.write(records)
                        rows.write(records)
                        coords.write(positions)
                while pending:
                    records, positions = pending.popleft().result()
                    full.write(records)
                    rows.write(records)
                    coords.write(positions)


def convert_batch(lines, columns):
    records = []
    coordinates = []
    for line in lines:
        fields = line.rstrip("\r\n").split("\t")
        formats = fields[8].split(":")
        gt_index = formats.index("GT") if "GT" in formats else None
        alleles = []
        for index, ploidy in columns:
            values = fields[index].split(":")
            gt = values[gt_index] if gt_index is not None and gt_index < len(values) else "."
            parts = gt.split("|")
            if gt == "." or "/" in gt:
                parts = ["."] * ploidy
            if len(parts) != ploidy or any(not re.fullmatch(r"\d+|\.", a) for a in parts):
                raise ValueError(f"Invalid GT {gt!r} for {fields[0]}:{fields[1]} column {index + 1}")
            alleles.extend(parts)
        record = "\t".join(fields[:8] + ["GT"] + alleles) + "\n"
        records.append(record)
        coordinates.append(f"{fields[0]}\t{fields[1]}\t{int(fields[1]) + len(fields[3]) - 1}\n")
    return "".join(records), "".join(coordinates)


def write_windows(sources, outputs, combined, marker):
    with open(combined, "w") as total:
        for chromosome, source in sources.items():
            count = 0
            with open(source) as src, open(outputs[chromosome], "w") as split:
                for line in src:
                    if line.split("\t", 1)[0].rsplit("#", 1)[-1] == chromosome:
                        record = line.rstrip("\r\n") + "\n"
                        split.write(record)
                        total.write(record)
                        count += 1
            if not count:
                raise ValueError(f"No {chromosome} windows in {source}")
    Path(marker).touch()
