import argparse
import csv
from pathlib import Path

from ins_region_masks import Regions

OTHER_FIELDS = ("1", "2", "3", "5", "7", "12", "13")
INS_FIELDS = ("record_id", "sample", "bed", "motif", "nodes", "ins_id", "ref_chrom", "ref_position")


def main():
    p = argparse.ArgumentParser(description='Split native graph caller output without the historical CN==1 exclusion.')
    for name in ("source", "anchors", "output"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--chrom", required=True)
    p.add_argument("--reference-mask", type=Path, required=True)
    a = p.parse_args()
    mask = Regions(a.reference_mask)
    out = a.output
    (out / "records").mkdir(parents=True, exist_ok=True)
    with (out / "other.tsv").open("w") as ot, (out / "ins.tsv").open("w") as it:
        other = csv.DictWriter(ot, fieldnames=OTHER_FIELDS + ("trf_score",), delimiter="\t", extrasaction="ignore")
        ins = csv.DictWriter(it, fieldnames=INS_FIELDS, delimiter="\t")
        other.writeheader()
        ins.writeheader()
        samples = {}
        number = 0
        for shard in sorted(a.source.glob("*other.copynumber.csv")):
            with shard.open() as f:
                reader = csv.DictReader(f, delimiter="\t")
                columns = reader.fieldnames or []
                if columns in ([], [""]):
                    continue
                zero_based = all(str(i) in columns for i in range(13))
                required = OTHER_FIELDS
                if not zero_based and not all(key in columns for key in required):
                    raise ValueError(f"Unexpected candidate columns in {shard}: {columns}")
                for row in reader:
                    score = row.get("13" if zero_based else "14") or "."
                    if zero_based:
                        row = {key: row[str(int(key) - 1)] for key in required}
                    number += 1
                    chrom = row["1"].rsplit("#", 1)[-1]
                    if chrom != a.chrom:
                        raise ValueError(f"Unexpected contig {chrom} in {shard}")
                    position = int(float(row["2"]))
                    if row["3"] != "INS":
                        if not mask.overlaps(chrom, position, int(float(row["3"]))):
                            other.writerow(dict(row, trf_score=score))
                        continue
                    if mask.contains_point(chrom, position):
                        continue
                    region = row["7"]
                    sample = "_".join(region.split("@")[:2])
                    bed = a.anchors / f"{sample}_{region}.bed"
                    if not bed.is_file():
                        raise FileNotFoundError(bed)
                    record = dict(record_id=f"{a.chrom}:{number}", sample=sample,
                                  bed=str(bed.resolve()), motif=row["5"],
                                  nodes=",".join(sorted(set(row["13"].split(",")) | {row["12"]})),
                                  ins_id=f"INS::{chrom}::{position}", ref_chrom=chrom,
                                  ref_position=position)
                    ins.writerow(record)
                    samples.setdefault(sample, []).append(record)
        for sample, records in samples.items():
            with (out / "records" / (sample + ".tsv")).open("w") as f:
                writer = csv.DictWriter(f, fieldnames=INS_FIELDS, delimiter="\t")
                writer.writeheader()
                writer.writerows(records)


if __name__ == "__main__":
    main()
