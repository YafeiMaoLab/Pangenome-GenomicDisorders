"""Build the TR panel from a shared graph's sample mapping."""
import argparse
import csv
import json
from pathlib import Path
import shutil

p = argparse.ArgumentParser(description=__doc__)
for arg in ("mapping", "assembly-dir", "masks", "mask-output", "output"):
    p.add_argument("--" + arg, required=True, type=Path)
p.add_argument("--cohort", required=True)
p.add_argument("--reference-sample", required=True)
a = p.parse_args()
masks = json.loads(a.masks.read_text())[a.cohort]
mapping = [line.split()[:2] for line in a.mapping.read_text().splitlines() if line.strip()]
aliases = [sample for _, sample in mapping]
if len(aliases) != len(set(aliases)) or aliases.count(a.reference_sample) != 1:
    raise ValueError("Expected unique aliases and one reference in the sample mapping")
a.mask_output.mkdir(parents=True, exist_ok=True)
a.output.parent.mkdir(parents=True, exist_ok=True)
with a.output.open("w", newline="") as stream:
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(("sample", "genome", "haplotype", "role", "fasta", "mask", "legacy_sample"))
    for assembly, alias in mapping:
        genome, haplotype = alias.rsplit("_", 1)
        fasta = (a.assembly_dir / (assembly + ".fa")).resolve(strict=True)
        Path(str(fasta) + ".fai").resolve(strict=True)
        mask = a.mask_output / (alias + ".bed")
        with mask.open("wb") as out:
            for filename in masks[alias]:
                with (a.masks.parent / filename).open("rb") as source:
                    shutil.copyfileobj(source, out)
        writer.writerow((alias, genome, haplotype, "reference" if alias == a.reference_sample else "sample",
                         fasta, mask.resolve(), assembly))
