"""Single-pass genotype classification and parallel per-sample BED operations."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import islice
from pathlib import Path
import re
import subprocess


def classify(vcf, reference):
    with open(vcf, "rb") as stream:
        for line in stream:
            if line.startswith(b"#CHROM\t"):
                samples = line.decode().rstrip("\r\n").split("\t")[9:]
                break
        else:
            raise ValueError(f"Missing VCF header: {vcf}")
        if len(samples) != len(set(samples)) or any(
            not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", sample) for sample in samples
        ):
            raise ValueError("Duplicate or unsupported genotype sample name")
        paths = [[Path(sample + suffix) for suffix in (".init", ".dot", ".nonref.tmp")]
                 for sample in samples]
        for sample_paths in paths:
            for path in sample_paths:
                path.write_bytes(b"")
        reference = reference.encode()
        while batch := list(islice(stream, 2048)):
            buffers = [[bytearray(), bytearray(), bytearray()] for _ in samples]
            for line in batch:
                fields = line.rstrip(b"\r\n").split(b"\t")
                if fields[8] != b"GT" or len(fields) != len(samples) + 9:
                    raise ValueError(f"Expected split GT columns at {fields[0]}:{fields[1]}")
                start = int(fields[1])
                end = str(start + len(fields[3]) - 1).encode()
                span = b"\t".join((reference, fields[1], end)) + b"\t"
                for gt, output in zip(fields[9:], buffers):
                    output[0 if gt == b"0" else 1 if gt == b"." else 2].extend(span + gt + b"\n")
            for sample_paths, output in zip(paths, buffers):
                for path, data in zip(sample_paths, output):
                    if data:
                        with path.open("ab") as destination:
                            destination.write(data)
    Path("sam.in").write_text("".join(sample + "\n" for sample in samples))
    return samples


VARIANTS = """
bedtools merge -i "$1.nonref.tmp" > "$1.var"
bedtools intersect -a "$2" -b "$1.var" -wa -wb > "$1.var.inter"
rm -- "$1.nonref.tmp"
"""
COVERAGE = """
bedtools coverage -a "$2" -b "$1.var" | awk '$7==0' | cut -f 1-3 > "$1.no.inter"
bedtools coverage -a "$1.no.inter" -b "$1.init" | awk '$7>0' | cut -f 1-3 > "$1.ref_covered"
bedtools coverage -a "$1.ref_covered" -b "$1.dot" | awk '$7==0' | cut -f 1-3 > "$1.cores_ref"
rm -- "$1.ref_covered"
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("variants", "coverage"))
    parser.add_argument("--windows", required=True)
    parser.add_argument("--vcf")
    parser.add_argument("--reference")
    parser.add_argument("--threads", type=int, required=True)
    args = parser.parse_args()
    variants = args.mode == "variants"
    samples = classify(args.vcf, args.reference) if variants else Path("sam.in").read_text().splitlines()
    command = VARIANTS if variants else COVERAGE

    def run(sample):
        subprocess.run(["bash", "-euo", "pipefail", "-c", command, "_", sample, args.windows], check=True)

    with ThreadPoolExecutor(max_workers=args.threads) as pool:
        for _ in pool.map(run, samples):
            pass
    if not variants:
        with open("ref_cor.al", "w") as output:
            for sample in sorted(samples):
                with open(sample + ".cores_ref") as source:
                    for line in source:
                        chrom, start, end = line.split()
                        output.write(f"{sample}\t{chrom}:{start}-{end}\n")


if __name__ == "__main__":
    main()
