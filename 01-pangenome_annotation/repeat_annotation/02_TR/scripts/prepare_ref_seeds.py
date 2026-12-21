import argparse
import csv
import gzip
from contextlib import ExitStack
from pathlib import Path

from ins_region_masks import Regions
from repeat_counting.tr_motif import keep_tr


def main():
    p = argparse.ArgumentParser(description='Convert reference TRF calls to the native REF seed and Other exclusion formats.')
    p.add_argument("--trf", type=Path, required=True)
    p.add_argument("--mask", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--chromosomes", nargs="+", required=True)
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
            if not keep_tr(motif, hi - lo) or mask.overlaps(chrom, lo, hi):
                continue
            if cn > 1:
                print(name, lo, hi, ".", ".", cn, sep="\t", file=annotation)
                print(name, lo + 1, hi, cn, motif, sep="\t", file=seed[chrom])


if __name__ == "__main__":
    main()
