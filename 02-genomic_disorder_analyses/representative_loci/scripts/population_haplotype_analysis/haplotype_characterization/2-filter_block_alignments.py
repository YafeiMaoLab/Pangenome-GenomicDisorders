#!/usr/bin/env python3
"""
Filter minimap2 PAF alignments of homologous SD/syntenic blocks by sequence
divergence and block coverage to reconstruct per-haplotype block order (SI 4.4).

Inputs:
  paf_file        minimap2 PAF (block FASTA as query, haplotype FASTA as target)
  block_len_tsv   Two-column TSV: block_id<TAB>full_length_bp

Output (stdout):
  hap, target_contig, tstart, tend, strand, block_id, qstart, qend, divergence, block_cov, gap_bp
"""

import argparse
import re
import sys


def load_block_lengths(path: str) -> dict:
    lengths = {}
    with open(path) as f:
        for line in f:
            if not line.strip():
                continue
            bid, blen = line.strip().split("\t")[:2]
            lengths[bid] = int(blen)
    return lengths


def parse_divergence(tags: list) -> float:
    for tag in tags:
        if tag.startswith("dv:f:"):
            return float(tag[5:])
        if tag.startswith("de:f:"):
            return float(tag[5:])
    return 0.0


def main():
    p = argparse.ArgumentParser(description="Filter PAF block alignments for structural haplotype annotation.")
    p.add_argument("paf_file", help="Input minimap2 PAF file")
    p.add_argument("block_len_tsv", help="Reference block lengths TSV (block_id, length)")
    p.add_argument("--hap", required=True, help="Haplotype identifier")
    p.add_argument("--max-div", type=float, default=0.02, help="Maximum alignment divergence (default: 0.02)")
    p.add_argument("--min-cov", type=float, default=0.90, help="Minimum fraction of block length aligned (default: 0.90)")
    args = p.parse_args()

    block_lens = load_block_lengths(args.block_len_tsv)
    kept = []

    with open(args.paf_file) as f:
        for line in f:
            if not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            block_id = re.sub(r"\([+-]\)$", "", cols[0])
            qstart, qend = int(cols[2]), int(cols[3])
            strand = cols[4]
            target, tstart, tend = cols[5], int(cols[7]), int(cols[8])
            div = parse_divergence(cols[12:])

            full_len = block_lens.get(block_id, int(cols[1]))
            block_cov = (qend - qstart) / full_len if full_len > 0 else 0.0

            if div <= args.max_div and block_cov > args.min_cov:
                kept.append((target, tstart, tend, strand, block_id, qstart, qend, div, block_cov))

    kept.sort(key=lambda x: (x[0], x[1], x[2]))
    prev_end = None
    for row in kept:
        target, tstart, tend, strand, block_id, qstart, qend, div, block_cov = row
        gap = "NaN" if prev_end is None else str(tstart - prev_end)
        prev_end = tend
        sys.stdout.write(
            f"{args.hap}\t{target}\t{tstart}\t{tend}\t{strand}\t{block_id}\t"
            f"{qstart}\t{qend}\t{div:.5f}\t{block_cov:.4f}\t{gap}\n"
        )


if __name__ == "__main__":
    main()
