"""Generate empty sample masks when no mask JSON is supplied."""
import argparse
import csv
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--mapping", type=Path)
    source.add_argument("--panel", type=Path)
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bed", type=Path, required=True)
    args = parser.parse_args()
    if args.panel:
        with args.panel.open() as stream:
            samples = [row["sample"] for row in csv.DictReader(stream, delimiter="\t")]
    else:
        samples = [line.split()[1] for line in args.mapping.read_text().splitlines() if line.strip()]
    if not samples or len(set(samples)) != len(samples):
        parser.error("Expected nonempty, unique sample aliases")
    args.bed.parent.mkdir(parents=True, exist_ok=True)
    args.bed.write_text("")
    masks = {sample: [str(args.bed.resolve()), str(args.bed.resolve())] for sample in samples}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({args.cohort: masks}, indent=2) + "\n")


if __name__ == "__main__":
    main()
