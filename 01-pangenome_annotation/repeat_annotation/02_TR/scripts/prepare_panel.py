import argparse
from collections import defaultdict
import csv
from pathlib import Path
from tempfile import NamedTemporaryFile


def read(path):
    with Path(path).open(newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def main():
    parser = argparse.ArgumentParser(description='Build per-sample graph coverage BEDs and supplement a panel manifest.')
    for name in ("paths", "panel", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    panel = list(read(args.panel))
    if not panel:
        parser.error("Panel has no samples")
    coverage = defaultdict(lambda: defaultdict(list))
    for row in read(args.paths):
        sample, region = row["sample"], row["region"]
        _, _, contig, start, end = region.split("@")
        start, end = int(start), int(end)
        if not 0 <= start < end:
            raise ValueError(f"Invalid graph span: {region}")
        coverage[sample][contig].append((start, end))
    args.out.mkdir(parents=True, exist_ok=True)
    fields = list(panel[0])
    if "graph" not in fields:
        fields.append("graph")
    seen = set()
    for row in panel:
        sample = row["sample"]
        if sample in seen or Path(sample).name != sample or sample in {"", ".", ".."}:
            raise ValueError(f"Invalid or duplicate sample ID: {sample}")
        seen.add(sample)
        if row.get("graph", "") not in ("", "."):
            row["graph"] = str(Path(row["graph"]).resolve(strict=True))
            continue
        if sample not in coverage:
            raise ValueError(f"Sample missing from graph paths: {sample}")
        bed = args.out / (sample + ".graph.bed")
        with NamedTemporaryFile("w", dir=args.out, delete=False) as stream:
            temporary = Path(stream.name)
            for contig, intervals in sorted(coverage[sample].items()):
                merged = []
                for start, end in sorted(intervals):
                    if merged and start <= merged[-1][1]:
                        merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
                    else:
                        merged.append((start, end))
                for start, end in merged:
                    print(contig, start, end, sep="\t", file=stream)
        temporary.replace(bed)
        row["graph"] = str(bed.resolve())
    with (args.out / "panel.tsv.tmp").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(panel)
    (args.out / "panel.tsv.tmp").replace(args.out / "panel.tsv")


if __name__ == "__main__":
    main()
