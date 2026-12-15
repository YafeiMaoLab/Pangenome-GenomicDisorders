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
    p.add_argument("--reference-cn-above", type=float, required=True)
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
            for shard in sorted((a.calls / chrom).glob("*pos.csv")):
                with shard.open() as record:
                    for row in csv.DictReader(record, delimiter="\t"):
                        locus, name, raw = row["0"], row["2"], row["1"]
                        try:
                            cn = float(raw)
                        except ValueError:
                            continue
                        if not math.isfinite(cn) or cn < 0:
                            continue
                        values = calls.setdefault(locus, {})
                        if name in values and values[name] != cn:
                            values[name] = float("nan")
                            continue
                        values[name] = cn
            for locus, values in calls.items():
                if values.get(reference, 0) > a.reference_cn_above:
                    writer.writerow([locus, *(values.get(name, ".") for name in names)])
    temp.replace(a.output)


if __name__ == "__main__":
    main()
