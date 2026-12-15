"""Build one CN matrix from an ordered catalog and normalized sample calls."""
import argparse
from bisect import bisect_right
from array import array
import csv
import gzip
import math
from pathlib import Path

from ins_region_masks import Regions
from tr_overlap_filter import suppress


def table(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", newline="")
    return open(path, newline="")


def interval(row, columns):
    chrom, start, end = (row[key] for key in columns)
    if "." in (chrom, start, end):
        return None
    start, end = int(start), int(end)
    if not 0 <= start < end:
        raise ValueError(f"Invalid BED interval: {chrom}:{start}-{end}")
    return chrom, start, end


def contains(graph, coords):
    chrom, start, end = coords
    starts, ends = graph.index.get(chrom.rsplit("#", 1)[-1], ([], []))
    pos = bisect_right(starts, start) - 1
    return pos >= 0 and end <= ends[pos]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--catalog", required=True)
    p.add_argument("--samples", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--removed", required=True)
    p.add_argument("--overlap-filter", action="store_true")
    p.add_argument("--output-type", required=True, choices=["REF", "Other", "INS"])
    p.add_argument("--reference-mask", required=True)
    args = p.parse_args()
    with table(args.catalog) as f:
        reader = csv.DictReader(f, delimiter="\t")
        meta = reader.fieldnames
        rows = {}
        ref_intervals = {}
        ref_mask = Regions(args.reference_mask)
        for row in reader:
            uid = row["TR_id"]
            if uid in rows:
                raise ValueError(f"Duplicate TR_id: {uid}")
            if row["TR_type"] != args.output_type:
                raise ValueError(f"Unexpected TR type: {uid}")
            ref = interval(row, ("ref_chrom", "ref_start", "ref_end"))
            if row["ref_chrom"] == "chrY" or (ref and ref_mask.overlaps(*ref)):
                continue
            rows[uid] = row
            if ref:
                ref_intervals[uid] = ref
    manifest = Path(args.samples).resolve()
    with table(manifest) as f:
        samples = list(csv.DictReader(f, delimiter="\t"))
    names = [r["sample"] for r in samples]
    if not names or len(names) != len(set(names)) or set(names).intersection(meta):
        raise ValueError("Invalid or duplicate sample names")
    removals = []

    def prune(frame, hits):
        removed = suppress([(uid, *coords) for uid, coords in hits.items() if uid in rows])
        for entry in removed:
            rows.pop(entry["removed_TR"])
            removals.append((frame, entry["removed_TR"], entry["kept_TR"], entry["overlap_bp"]))

    if args.overlap_filter:
        prune("reference", ref_intervals)
    row_indices = {uid: i for i, uid in enumerate(rows)}
    value_codes = {".": 0}
    labels = ["."]
    values = {}
    for sample in samples:
        name = sample["sample"]
        mask = Regions(manifest.parent / sample["mask"])
        graph = Regions(manifest.parent / sample["graph"])
        calls = manifest.parent / sample["calls"]
        hits = {}
        column = array("I", [0]) * len(row_indices)
        values[name] = column
        seen = set()
        with table(calls) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                uid = row["TR_id"]
                if uid not in rows:
                    continue
                if uid in seen:
                    raise ValueError(f"Duplicate call: {name}, {uid}")
                seen.add(uid)
                if row["status"] not in {"called", "confirmed_absent"} or row["CN"] == ".":
                    continue
                cn = float(row["CN"])
                if not math.isfinite(cn) or cn < 0:
                    raise ValueError(f"Invalid CN: {name}, {uid}")
                if row["status"] == "confirmed_absent" and cn != 0:
                    raise ValueError(f"Expected zero for confirmed_absent: {name}, {uid}")
                window = interval(row, ("contig", "window_start", "window_end"))
                matched = interval(row, ("contig", "match_start", "match_end"))
                if window and window[2] - window[1] > 10000:
                    continue
                coords = matched or window
                if not coords or coords[0].rsplit("#", 1)[-1] == "chrY":
                    continue
                if mask.overlaps(*coords) or not contains(graph, coords):
                    continue
                label = row["CN"]
                code = value_codes.get(label)
                if code is None:
                    code = len(labels)
                    value_codes[label] = code
                    labels.append(label)
                column[row_indices[uid]] = code
                if cn > 0 and matched:
                    hits[uid] = matched
        if args.overlap_filter:
            prune(name, hits)
    for dest in (args.output, args.removed):
        Path(dest).parent.mkdir(parents=True, exist_ok=True)
    temp = Path(args.output + ".tmp")
    with gzip.open(temp, "wt", compresslevel=1) as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(meta + names)
        for uid, row in rows.items():
            writer.writerow([row[k] for k in meta] + [labels[values[n][row_indices[uid]]] for n in names])
    temp.replace(args.output)
    with open(args.removed, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["frame", "removed_TR", "kept_TR", "overlap_bp"])
        writer.writerows(removals)


if __name__ == "__main__":
    main()
