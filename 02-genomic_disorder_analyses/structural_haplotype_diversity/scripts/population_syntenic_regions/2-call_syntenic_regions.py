#!/usr/bin/env python3
"""
Evaluate haplotype assembly completeness across target genomic disorder (GD) loci
and call syntenic coordinates from gap-split rustybam liftover PAFs.

Completeness criteria (SI Section 3.3.1):
  - Keep alignments with alen >= 50 kb and MAPQ >= 30
  - Primary contig: span_cov >= 0.90 and align_cov >= 0.30
  - Secondary contig: secondary_cov <= 0.10
  - Both flanks: flank_align_cov >= 0.90 or 100-kb boundary window cov >= 0.90
  - Consistent alignment strand at region boundaries

Inputs:
  --hap          Haplotype ID
  --paf          Gap-split extend-region PAF TSV (col1 = region_id, cols 2.. = PAF)
  --flank1-paf   Gap-split upstream flank PAF TSV
  --flank2-paf   Gap-split downstream flank PAF TSV
  --regions      Reference regions TSV (resources/17_GD_loci.reference_regions.T2T-CHM13.tsv)

Outputs:
  --out-metrics  Per-region completeness metrics TSV
  --out-coords   Passing syntenic region coordinates TSV
"""

import argparse
from collections import defaultdict
import csv


def load_regions(path):
    """Load reference region metadata indexed in file order."""
    regions = []
    with open(path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            regions.append({
                "region_id": row["region_id"],
                "chrom": row["chrom"],
                "extend_start": int(row["extend_start"]),
                "extend_end": int(row["extend_end"]),
                "extend_len": int(row["extend_len"]),
                "flank1_len": int(row["flank1_len"]),
                "flank2_len": int(row["flank2_len"]),
            })
    return regions


def load_paf(path):
    """Load gap-split PAF TSV grouped by region_id."""
    by_region = defaultdict(list)
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            x = line.split("\t")
            uid = ""
            for tag in x[13:]:
                if tag.startswith("id:Z:"):
                    uid = tag[5:]
                    break
            by_region[x[0]].append({
                "qname": x[1],
                "qstart": int(x[3]),
                "qend": int(x[4]),
                "strand": x[5],
                "tname": x[6],
                "tstart": int(x[8]),
                "tend": int(x[9]),
                "alen": int(x[11]),
                "qual": float(x[12]),
                "uid": uid or x[6],
            })
    return by_region


def merge_intervals(intervals):
    """Merge overlapping [start, end) intervals."""
    if not intervals:
        return []
    intervals = sorted(intervals)
    merged = [list(intervals[0])]
    for s, e in intervals[1:]:
        if s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return merged


def merged_ref_length(records):
    """Total merged alignment length on reference (qstart..qend)."""
    if not records:
        return 0
    return sum(e - s for s, e in merge_intervals([(r["qstart"], r["qend"]) for r in records]))


def edge_window_cov(records, win_start, win_end):
    """Fraction of [win_start, win_end) covered by merged reference alignments."""
    win_len = win_end - win_start
    if not records or win_len <= 0:
        return 0.0
    covered = 0
    for s, e in merge_intervals([(r["qstart"], r["qend"]) for r in records]):
        ov = min(e, win_end) - max(s, win_start)
        if ov > 0:
            covered += ov
    return covered / win_len


def longest_uid(records):
    """Return contig piece uid with largest total alignment length."""
    if not records:
        return None
    totals = defaultdict(int)
    for r in records:
        totals[r["uid"]] += r["alen"]
    return max(totals, key=totals.get)


def evaluate_region(reg, paf_rows, f1_rows, f2_rows, args):
    """Compute completeness metrics and call syntenic coordinates for one region."""
    rid = reg["region_id"]
    metrics = {
        "region_id": rid,
        "span_cov": 0.0,
        "align_cov": 0.0,
        "secondary_cov": 0.0,
        "flank1_align_cov": 0.0,
        "flank1_win_cov": 0.0,
        "flank2_align_cov": 0.0,
        "flank2_win_cov": 0.0,
        "strand_consistent": None,
    }

    # 1. Filter low-quality alignments
    valid = [r for r in paf_rows if r["alen"] >= args.alen and r["qual"] >= args.qual]
    if not valid:
        return metrics, None

    # 2. Primary contig coverage and span
    main_uid = longest_uid(valid)
    main = [r for r in valid if r["uid"] == main_uid]
    qspan = max(r["qend"] for r in main) - min(r["qstart"] for r in main)
    metrics["span_cov"] = qspan / reg["extend_len"]
    metrics["align_cov"] = merged_ref_length(main) / reg["extend_len"]

    # 3. Secondary contig coverage
    sec_candidates = [r for r in valid if r["uid"] != main_uid]
    if sec_candidates:
        sec_uid = longest_uid(sec_candidates)
        sec = [r for r in sec_candidates if r["uid"] == sec_uid]
        metrics["secondary_cov"] = merged_ref_length(sec) / reg["extend_len"]

    # 4. Upstream and downstream flank coverage (full flank or 100-kb boundary window)
    f1_main = [r for r in f1_rows if r["uid"] == main_uid]
    if f1_main:
        metrics["flank1_align_cov"] = merged_ref_length(f1_main) / reg["flank1_len"]
        metrics["flank1_win_cov"] = edge_window_cov(
            f1_main, reg["extend_start"], reg["extend_start"] + args.boundary
        )

    f2_main = [r for r in f2_rows if r["uid"] == main_uid]
    if f2_main:
        metrics["flank2_align_cov"] = merged_ref_length(f2_main) / reg["flank2_len"]
        metrics["flank2_win_cov"] = edge_window_cov(
            f2_main, reg["extend_end"] - args.boundary, reg["extend_end"]
        )

    # 5. Boundary strand consistency
    start_row = min(main, key=lambda r: r["qstart"])
    end_row = max(main, key=lambda r: r["qend"])
    metrics["strand_consistent"] = start_row["strand"] == end_row["strand"]

    # 6. Apply completeness thresholds
    f1_pass = max(metrics["flank1_align_cov"], metrics["flank1_win_cov"]) >= args.flank_align_cov
    f2_pass = max(metrics["flank2_align_cov"], metrics["flank2_win_cov"]) >= args.flank_align_cov
    if (
        metrics["span_cov"] < args.span_cov
        or metrics["align_cov"] < args.align_cov
        or metrics["secondary_cov"] > args.secondary_align_cov
        or not (f1_pass and f2_pass)
    ):
        return metrics, None

    if not metrics["strand_consistent"]:
        return metrics, f"{args.hap}\t{rid}\tinconsistent"

    strand = start_row["strand"]
    if strand == "+":
        tstart, tend = start_row["tstart"], end_row["tend"]
    else:
        tstart, tend = end_row["tstart"], start_row["tend"]

    qstart_min, qend_max = start_row["qstart"], end_row["qend"]
    coord_line = (
        f"{args.hap}\t{rid}\t{start_row['tname']}\t{tstart}\t{tend}\t{strand}\t"
        f"{start_row['qname']}\t{qstart_min}\t{qend_max}\t{tend - tstart}\t{qend_max - qstart_min}"
    )
    return metrics, coord_line


def main():
    p = argparse.ArgumentParser(description="Evaluate assembly completeness and call syntenic coordinates.")
    p.add_argument("--hap", required=True, help="Haplotype ID")
    p.add_argument("--paf", required=True, help="Gap-split extend-region PAF TSV")
    p.add_argument("--flank1-paf", required=True, help="Gap-split flank1 PAF TSV")
    p.add_argument("--flank2-paf", required=True, help="Gap-split flank2 PAF TSV")
    p.add_argument("--regions", required=True, help="Reference regions TSV")
    p.add_argument("--out-metrics", required=True, help="Output metrics TSV")
    p.add_argument("--out-coords", required=True, help="Output syntenic coordinates TSV")

    p.add_argument("--span-cov", type=float, default=0.90)
    p.add_argument("--align-cov", type=float, default=0.30)
    p.add_argument("--secondary-align-cov", type=float, default=0.10)
    p.add_argument("--flank-align-cov", type=float, default=0.90)
    p.add_argument("--qual", type=float, default=30.0)
    p.add_argument("--alen", type=int, default=50000)
    p.add_argument("--boundary", type=int, default=100000)
    args = p.parse_args()

    regions = load_regions(args.regions)
    paf_dict = load_paf(args.paf)
    f1_dict = load_paf(args.flank1_paf)
    f2_dict = load_paf(args.flank2_paf)

    metric_lines, coord_lines = [], []
    for reg in regions:
        rid = reg["region_id"]
        m, coord = evaluate_region(reg, paf_dict.get(rid, []), f1_dict.get(rid, []), f2_dict.get(rid, []), args)
        metric_lines.append("\t".join(f"{v:.4f}" if isinstance(v, float) else str(v) for v in m.values()))
        if coord is not None:
            coord_lines.append(coord)

    with open(args.out_metrics, "w") as f:
        f.write("\n".join(metric_lines) + ("\n" if metric_lines else ""))

    with open(args.out_coords, "w") as f:
        f.write("\n".join(coord_lines) + ("\n" if coord_lines else ""))


if __name__ == "__main__":
    main()
