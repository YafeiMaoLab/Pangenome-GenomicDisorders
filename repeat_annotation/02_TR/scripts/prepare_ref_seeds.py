"""Convert reference TRF calls to the native REF seed and Other exclusion formats."""
import argparse
import csv
import gzip
from contextlib import ExitStack
from pathlib import Path

from ins_region_masks import Regions


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trf", type=Path, required=True)
    p.add_argument("--mask", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--chromosomes", nargs="+", required=True)
    p.add_argument("--seed-cn-above", type=float, required=True)
    a = p.parse_args()
    mask = Regions(a.mask)
    a.output.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        seed = {chrom: stack.enter_context((a.output / f"{chrom}.tsv").open("w"))
                for chrom in a.chromosomes}
        annotation = stack.enter_context((a.output / "reference_annotation.tsv").open("w"))
        open_trf = gzip.open if a.trf.suffix == ".gz" else open
        source = stack.enter_context(open_trf(a.trf, "rt"))
        for row in csv.DictReader(source, delimiter="\t"):
            name = row["#chr"]
            chrom = name.rsplit("#", 1)[-1]
            if chrom not in seed:
                continue
            lo, hi = int(row["start"]), int(row["end"])
            cn = float(row["CopyNumber"])
            motif = row["Motif"]
            if len(motif) <= 1 or cn <= 1 or mask.overlaps(chrom, lo, hi):
                continue
            print(name, lo, hi, ".", ".", cn, sep="\t", file=annotation)
            if cn > a.seed_cn_above and hi - lo <= 10000:
                print(name, lo + 1, hi, cn, motif, sep="\t", file=seed[chrom])


if __name__ == "__main__":
    main()
