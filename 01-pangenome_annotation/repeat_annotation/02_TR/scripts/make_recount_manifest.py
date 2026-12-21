import argparse
import csv
import json
import os
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description='Prepare the batch manifest from candidate workflow outputs.')
    for name in ("candidates", "samples", "pair-root", "bed-root", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--chromosomes", nargs="+", required=True)
    args = parser.parse_args()
    if "chrY" in args.chromosomes or len(set(args.chromosomes)) != len(args.chromosomes):
        parser.error("Chromosomes must be unique and exclude chrY")
    with args.samples.open() as f:
        samples = list(csv.DictReader(f, delimiter="\t"))
    names = [r["sample"] for r in samples]
    if not names or len(names) != len(set(names)):
        parser.error("Sample IDs must be unique")
    refs = [row["sample"] for row in samples if row.get("role") == "reference"]
    if len(refs) != 1 or Path(refs[0]).name != refs[0]:
        parser.error("Expected exactly one reference sample")
    pair = (args.pair_root / (refs[0] + ".tsv")).resolve(strict=True)
    beds = args.bed_root.resolve(strict=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    old = args.output.parent / "empty_prior_calls.tsv"
    with old.open("w") as f:
        f.write("locus_id\tstatus\tCN\tsample_contig\tlegacy_called_start\tlegacy_called_end\n")
    jobs = []
    for chrom in args.chromosomes:
        root = args.candidates.resolve(strict=True)
        other = (root / "Other" / chrom / "catalog.tsv").resolve(strict=True)
        ins = (root / "INS" / chrom / "catalog" / "catalog.tsv").resolve(strict=True)
        with ins.open() as f:
            has_ins = len(f.readline().strip()) > 0
        prepared = args.output.parent / "empty_other_prepared" / chrom
        prepared.mkdir(parents=True, exist_ok=True)
        (prepared / "lengths.json").write_text("{}\n")
        for row in samples:
            sample = row["sample"]
            fasta = Path(row["fasta"]).resolve(strict=True)
            Path(str(fasta) + ".fai").resolve(strict=True)
            common = dict(motif_settings=os.environ.get("PANVNTR_MOTIF", ""), chrom=chrom, sample=sample, fasta=str(fasta), old=str(old.resolve()))
            if has_ins:
                target = (root / "INS" / chrom / "targets" / "samples" / (sample + ".tsv")).resolve(strict=True)
                jobs.append(dict(common, kind="INS", catalog=str(ins), targets=str(target)))
            if sample != refs[0]:
                jobs.append(dict(common, kind="Other", catalog=str(other), prepared=str(prepared.resolve()),
                                 pair=str(pair), bed_root=str(beds)))
    temp = args.output.with_suffix(".tmp")
    temp.write_text(json.dumps(jobs, indent=2) + "\n")
    temp.replace(args.output)


if __name__ == "__main__":
    main()
