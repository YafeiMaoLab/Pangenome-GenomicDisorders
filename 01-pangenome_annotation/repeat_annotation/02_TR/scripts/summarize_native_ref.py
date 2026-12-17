"""Generate a REF.CN table from native REF shards, per chromosome."""
import argparse
import csv
import math
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("calls", "panel", "output"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--chromosomes", nargs="+", required=True)
    a = p.parse_args()
    with a.panel.open() as f:
        panel = list(csv.DictReader(f, delimiter="\t"))
    names = [r.get("legacy_sample") or r["sample"] for r in panel]
    reference, = [name for name, r in zip(names, panel) if r["role"] == "reference"]
    a.output.parent.mkdir(parents=True, exist_ok=True)
    temp = a.output.with_suffix(".tmp")
    with temp.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["", *names])
        for chrom in a.chromosomes:
            calls = {}
            unplaced = {}
            zeros, blocked = {}, set()
            for shard in sorted((a.calls / chrom).glob("*pos.csv")):
                with shard.open() as record:
                    for row in csv.DictReader(record, delimiter="\t"):
                        locus, name, raw = row["0"], row["2"], row["1"]
                        if row.get("status") == "invalid_window":
                            blocked.add((locus, name))
                            continue
                        try:
                            cn = float(raw)
                        except ValueError:
                            continue
                        if not math.isfinite(cn) or cn < 0:
                            continue
                        if not row.get("3"):
                            # Historical three-column summaries have no coordinates.
                            unplaced.setdefault(locus, {}).setdefault(name, set()).add(cn)
                            calls.setdefault(locus,{})
                            continue
                        entry = (row['3'],int(row['4'])-1,int(row['5']),cn,cn)
                        if cn > 0:
                            calls.setdefault(locus,{}).setdefault(name,[]).append(entry)
                        elif row.get("status") == "confirmed_absent":
                            zeros.setdefault(locus,{}).setdefault(name,[]).append(entry)
            from anchor_union_region import select_call
            for locus, candidates in calls.items():
                values = {sample:select_call(hits) for sample,hits in candidates.items()}
                values = {k:v for k,v in values.items() if v is not None}
                for sample, windows in zeros.get(locus, {}).items():
                    if sample not in candidates and (locus, sample) not in blocked and select_call(windows) is not None:
                        values[sample] = 0
                for sample, counts in unplaced.get(locus, {}).items():
                    if sample not in candidates and len(counts) == 1:
                        values[sample] = next(iter(counts))
                if values.get(reference, 0) > 1:
                    writer.writerow([locus, *(values.get(name, ".") for name in names)])
    temp.replace(a.output)


if __name__ == "__main__":
    main()
