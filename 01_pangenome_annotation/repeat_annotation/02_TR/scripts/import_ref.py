"""Import the authoritative legacy REF matrix and its matched sample coordinates."""
import argparse
from collections import Counter
import csv
from pathlib import Path
import re

from anchor_union_region import ANCHOR_FIELDS, select_call
from matrix_inputs import CALL, META, rows, write

ID = re.compile(r"(.+)_(\d+)_(\d+)@\d+")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for field in ("matrix", "legacy-root", "panel", "output"):
        p.add_argument("--" + field, type=Path, required=True)
    p.add_argument("--chromosomes", nargs="+", required=True)
    args = p.parse_args()
    panel = {row.get("legacy_sample") or row["sample"]: row["sample"] for row in rows(args.panel)}
    ref, = [row["sample"] for row in rows(args.panel) if row["role"] == "reference"]
    motifs = {}
    for chrom in args.chromosomes:
        counter = Counter()
        path = args.legacy_root / chrom / "can.VNTR.pos"
        with path.open() as f:
            for contig, start, end, cn, motif, *_ in csv.reader(f, delimiter="\t"):
                prefix = "_".join((contig, start, end))
                counter[prefix] += 1
                motifs[f"{prefix}@{counter[prefix]}"] = motif
    catalog, values = [], {}
    with args.matrix.open() as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        columns = {i: panel[name] for i, name in enumerate(header) if i and name in panel}
        if set(columns.values()) != set(panel.values()):
            raise ValueError("The REF matrix lacks panel sample columns")
        for row in reader:
            uid = row[0]
            match = ID.fullmatch(uid)
            if match is None:
                raise ValueError(f"Invalid legacy REF ID: {uid}")
            contig, start, end = match.groups()
            chrom = contig.rsplit("#", 1)[-1]
            if chrom not in args.chromosomes:
                continue
            # Legacy TRF catalog coordinates are 1-based inclusive.
            catalog.append((uid, "REF", chrom, int(start) - 1, end, ".", motifs[uid], ref, ref, ".", "."))
            values[uid] = tuple((columns[i], row[i]) for i in columns if row[i] not in {"", ".", "NAN", "NaN", "nan"})
    args.output.mkdir(parents=True, exist_ok=True)
    write(args.output / "catalog.tsv", META, catalog)
    # Stream directly to the sample files and keep the original matrix CN.
    from contextlib import ExitStack
    with ExitStack() as stack:
        writers = {}
        for sample in panel.values():
            out = stack.enter_context((args.output / (sample + ".tsv.tmp")).open("w", newline=""))
            writers[sample] = csv.writer(out, delimiter="\t", lineterminator="\n")
            writers[sample].writerow([*CALL,*ANCHOR_FIELDS])
        for chrom in args.chromosomes:
            hits = {}
            for path in sorted((args.legacy_root / chrom).glob("*pos.csv")):
                for row in rows(path):
                    uid, sample = row["0"], panel.get(row["2"])
                    if not sample or uid not in values or row.get("status") == "invalid_window":
                        continue
                    a, b = row["4"], row["5"]
                    if not a.isdigit() or not b.isdigit() or int(a) < 1 or int(a) > int(b):
                        continue
                    hit = (row["3"], int(a) - 1, b)
                    key = uid, sample, row.get("status") == "confirmed_absent"
                    hits.setdefault(key,[]).append((hit[0],hit[1],int(b),float(row["1"]),(hit,[row.get(k,".") for k in ANCHOR_FIELDS])))
            for uid, item in values.items():
                if ID.fullmatch(uid)[1].rsplit("#", 1)[-1] != chrom:
                    continue
                for sample, cn in item:
                    try:
                        float(cn)
                    except ValueError:
                        continue
                    zero = float(cn) == 0
                    coords = select_call(hits.get((uid, sample, zero), []))
                    if coords and zero:
                        (contig, lo, hi), evidence = coords
                        writers[sample].writerow((uid, "confirmed_absent", 0, contig, ".", ".", lo, hi, *evidence))
                    elif coords:
                        hit, evidence = coords
                        writers[sample].writerow((uid, "called", cn, *hit, ".", ".", *evidence))
    for sample in panel.values():
        (args.output / (sample + ".tsv.tmp")).replace(args.output / (sample + ".tsv"))


if __name__ == "__main__":
    main()
