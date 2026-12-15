#!/usr/bin/env python3
"""
Validate >10 kb candidate expansions by computing normalized alignment coverage
in human versus a non-human primate (chimpanzee or gorilla) from minimap2 PAFs.

Filtering criteria:
  - Candidate length > 10 kb
  - Alignment covers > 20% of candidate length with sequence divergence (de) <= 10%
  - Normalized coverage = total merged non-overlapping aligned bp / candidate length

Inputs:
  --fasta       Candidate sequences FASTA
  --human-paf   minimap2 PAF against human locus sequence
  --qry-paf     minimap2 PAF against query species (chimp or gorilla) locus sequence
  --qry-name    Query species label ("chimp" or "gorilla")

Outputs (prefix given by -o / --output):
  <output>.coverage.tsv        Human vs query normalized coverage summary
  <output>.human_copies.tsv    Merged homologous intervals in human
  <output>.<qry>_copies.tsv    Merged homologous intervals in query species
"""

import argparse
from collections import defaultdict
import pandas as pd


def norm_name(name):
    """Strip bedtools getfasta coordinate suffix if present."""
    return name.split("::")[0]


def fasta_lengths(fasta):
    """Return {candidate_id: length} from FASTA."""
    lengths = {}
    name, length = None, 0
    with open(fasta) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = length
                name = norm_name(line[1:].split()[0])
                length = 0
            else:
                length += len(line)
    if name is not None:
        lengths[name] = length
    return lengths


def get_de(fields):
    """Extract minimap2 gap-compressed per-base divergence (de:f tag)."""
    for tag in fields[12:]:
        if tag.startswith("de:f:"):
            return float(tag[5:])
    return None


def merge_intervals(intervals):
    """Merge overlapping target intervals."""
    if not intervals:
        return []
    intervals = sorted(intervals)
    merged = [list(intervals[0])]
    for start, end in intervals[1:]:
        if start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return merged


def calc_coverage(paf, lengths, min_fraction=1 / 5, max_de=0.10):
    """Filter PAF alignments and compute normalized target coverage per candidate."""
    hits = defaultdict(lambda: defaultdict(list))
    with open(paf) as f:
        for line in f:
            x = line.rstrip().split("\t")
            hsd = norm_name(x[0])
            if hsd not in lengths:
                continue

            qlen = int(x[1])
            qcov = (int(x[3]) - int(x[2])) / qlen
            de = get_de(x)
            if de is not None and qcov > min_fraction and de <= max_de:
                hits[hsd][x[5]].append((int(x[7]), int(x[8])))

    summary = {}
    copies = []
    for hsd, length in lengths.items():
        aligned_bp = 0
        n_regions = 0
        for target, intervals in hits[hsd].items():
            for start, end in merge_intervals(intervals):
                region_len = end - start
                aligned_bp += region_len
                n_regions += 1
                copies.append({
                    "HSD": hsd,
                    "copy_id": n_regions,
                    "HSD_length": length,
                    "target": target,
                    "start": start,
                    "end": end,
                    "length": region_len,
                    "normalized_coverage": region_len / length,
                })
        summary[hsd] = {"n_regions": n_regions, "aligned_bp": aligned_bp, "coverage": aligned_bp / length}

    return summary, pd.DataFrame(copies)


def main():
    p = argparse.ArgumentParser(description="Validate candidate expansions from minimap2 PAF alignments.")
    p.add_argument("--fasta", required=True)
    p.add_argument("--human-paf", required=True)
    p.add_argument("--qry-paf", required=True)
    p.add_argument("--qry-name", required=True)
    p.add_argument("-o", "--output", required=True)
    p.add_argument("--min-length", type=int, default=10000)
    p.add_argument("--min-fraction", type=float, default=1 / 5)
    p.add_argument("--max-de", type=float, default=0.10)
    args = p.parse_args()

    # Keep candidates >10 kb
    lengths = {name: length for name, length in fasta_lengths(args.fasta).items() if length > args.min_length}
    if not lengths:
        raise ValueError(f"No candidates > {args.min_length} bp in {args.fasta}")

    human, human_copies = calc_coverage(args.human_paf, lengths, args.min_fraction, args.max_de)
    qry, qry_copies = calc_coverage(args.qry_paf, lengths, args.min_fraction, args.max_de)

    # Coverage summary table
    rows = []
    for hsd, length in lengths.items():
        h, q = human[hsd], qry[hsd]
        rows.append({
            "HSD": hsd,
            "length": length,
            "human_n_regions": h["n_regions"],
            "human_aligned_bp": h["aligned_bp"],
            "human_coverage": h["coverage"],
            "qry_n_regions": q["n_regions"],
            "qry_aligned_bp": q["aligned_bp"],
            "qry_coverage": q["coverage"],
            "coverage_difference": h["coverage"] - q["coverage"],
            "coverage_ratio": h["coverage"] / q["coverage"] if q["coverage"] > 0 else pd.NA,
        })

    pd.DataFrame(rows).to_csv(f"{args.output}.coverage.tsv", sep="\t", index=False, na_rep="NA", float_format="%.4f")

    copy_cols = ["HSD", "copy_id", "HSD_length", "target", "start", "end", "length", "normalized_coverage"]
    pd.DataFrame(human_copies, columns=copy_cols).to_csv(
        f"{args.output}.human_copies.tsv", sep="\t", index=False, float_format="%.4f"
    )
    pd.DataFrame(qry_copies, columns=copy_cols).to_csv(
        f"{args.output}.{args.qry_name}_copies.tsv", sep="\t", index=False, float_format="%.4f"
    )


if __name__ == "__main__":
    main()
