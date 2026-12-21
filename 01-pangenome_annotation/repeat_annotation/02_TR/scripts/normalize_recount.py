import argparse
import csv
from pathlib import Path
import sys

from assemble_matrix import table
from anchor_union_region import ANCHOR_FIELDS, DIRECT


def bounds(record, start, end, offset):
    a, b = record.get(start, ""), record.get(end, "")
    if a in ("", ".") or b in ("", "."):
        return ".", "."
    return max(0, int(a) - offset), int(b)


def main():
    parser = argparse.ArgumentParser(description='Convert native CN tables to the portable matrix input format.')
    parser.add_argument("tables", nargs="+", type=Path)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--window-coordinates", choices=("bed", "closed1"), required=True)
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(("TR_id", "status", "CN", "contig", "match_start", "match_end", "window_start", "window_end", *ANCHOR_FIELDS))
    seen = set()
    for path in args.tables:
        with table(path) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                uid = row["locus_id"]
                if uid in seen:
                    raise ValueError(f"Resolve duplicate source calls for {uid} before normalization")
                seen.add(uid)
                if row.get("sample", args.sample) != args.sample:
                    raise ValueError(f"Unexpected sample in {path}: {row['sample']}")
                cs = bounds(row, "legacy_called_start", "legacy_called_end", 1)
                ws = bounds(row, "window_start", "window_end", int(args.window_coordinates == "closed1"))
                writer.writerow((uid, row["status"], row.get("CN", row.get("ref_CN", ".")),
                                 row.get("sample_contig") or row.get("ref_contig") or ".", *cs, *ws,
                                 *(DIRECT if "ref_CN" in row else [row.get(k) or "." for k in ANCHOR_FIELDS])))


if __name__ == "__main__":
    main()
