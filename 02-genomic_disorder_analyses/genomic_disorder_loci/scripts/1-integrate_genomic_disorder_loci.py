#!/usr/bin/env python3
"""
Integrate curated genomic disorder (GD) loci on T2T-CHM13.

Pipeline:
  1. Combine three source datasets (290 records)
  2. Merge loci with >=75% reciprocal overlap -> 215 non-redundant GDs
  3. Cluster adjacent GDs (<500 kb) and annotate cytobands -> 132 GD clusters
  4. Extract GD breakpoints and extend +/-100 kb -> 430 breakpoint intervals
"""

from collections import Counter, defaultdict
import os
import re

# ---- Inputs ----
SOURCE_BEDS = [
    ("resources/datasets/2011_Cooper_NG.T2T-CHM13.bed", "2011-NG"),
    ("resources/datasets/2022_Collins_Cell.T2T-CHM13.bed", "2022-Cell"),
    ("resources/datasets/2023_DECIPHER.T2T-CHM13.bed", "2023-DECIPHER"),
]
CYTOBAND_BED = "resources/reference/T2T-CHM13.cytobands.bed"
CHROM_SIZES_FILE = "resources/reference/T2T-CHM13.autosomes.chrom.sizes"

# ---- Parameters ----
MIN_RECIPROCAL_OVERLAP = 0.75
CLUSTER_DISTANCE = 500_000
BREAKPOINT_FLANK = 100_000

# ---- Outputs ----
OUTDIR = "results/curation"
OUT_GDS = os.path.join(OUTDIR, "215_GD_regions.T2T-CHM13.bed")
OUT_CLUSTERS = os.path.join(OUTDIR, "132_GD_clusters.T2T-CHM13.bed")
OUT_BREAKPOINTS = os.path.join(OUTDIR, "430_GD_breakpoints_100kb.T2T-CHM13.bed")


def chrom_key(chrom: str):
    """Natural chromosome sort key (chr1..chr22)."""
    m = re.match(r"^chr(\d+)$", chrom)
    return (0, int(m.group(1))) if m else (1, chrom)


def load_bed3(path: str):
    """Read (chrom, start, end) intervals from a BED file."""
    intervals = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            chrom, start, end = line.split("\t")[:3]
            intervals.append((chrom, int(start), int(end)))
    return intervals


def load_cytobands(path: str):
    """Load T2T-CHM13 cytobands grouped by chromosome."""
    by_chrom = defaultdict(list)
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            chrom, start, end, band = line.split("\t")[:4]
            by_chrom[chrom].append((int(start), int(end), band))
    for chrom in by_chrom:
        by_chrom[chrom].sort()
    return by_chrom


def load_chrom_sizes(path: str):
    """Load chromosome lengths as {chrom: length}."""
    sizes = {}
    with open(path) as f:
        for line in f:
            if line.strip():
                chrom, length = line.split("\t")[:2]
                sizes[chrom] = int(length)
    return sizes


def merge_reciprocal_overlap(records, min_ratio: float):
    """Merge loci sharing >= min_ratio reciprocal overlap via connected components."""
    parent = list(range(len(records)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    by_chrom = defaultdict(list)
    for idx, (chrom, start, end, _) in enumerate(records):
        by_chrom[chrom].append((idx, start, end))

    for items in by_chrom.values():
        for i in range(len(items)):
            idx1, s1, e1 = items[i]
            len1 = e1 - s1
            for j in range(i + 1, len(items)):
                idx2, s2, e2 = items[j]
                ov = min(e1, e2) - max(s1, s2)
                if ov > 0 and ov / len1 >= min_ratio and ov / (e2 - s2) >= min_ratio:
                    union(idx1, idx2)

    groups = defaultdict(list)
    for idx, rec in enumerate(records):
        groups[find(idx)].append(rec)

    merged = []
    for members in groups.values():
        chrom = members[0][0]
        start = min(r[1] for r in members)
        end = max(r[2] for r in members)
        merged.append((chrom, start, end))

    merged.sort(key=lambda r: (chrom_key(r[0]), r[1], r[2]))
    return [(c, s, e, f"GD-{i}") for i, (c, s, e) in enumerate(merged, 1)]


def get_cytoband_label(chrom: str, start: int, end: int, cytobands):
    """Assign cytoband label (e.g., 1p36.33-p36.21) spanning an interval."""
    hits = [band for bs, be, band in cytobands[chrom] if min(end, be) > max(start, bs)]
    num = chrom.replace("chr", "")
    if not hits:
        return num
    return f"{num}{hits[0]}" if hits[0] == hits[-1] else f"{num}{hits[0]}-{hits[-1]}"


def cluster_gds(gds, cytobands, max_dist: int):
    """Cluster adjacent GDs within max_dist bp and assign unique cytoband names."""
    clusters = []
    for chrom, start, end, gd_id in gds:
        if clusters and clusters[-1]["chrom"] == chrom and start - clusters[-1]["end"] <= max_dist:
            clusters[-1]["end"] = max(clusters[-1]["end"], end)
            clusters[-1]["gds"].append(gd_id)
        else:
            clusters.append({"chrom": chrom, "start": start, "end": end, "gds": [gd_id]})

    for cl in clusters:
        cl["band"] = get_cytoband_label(cl["chrom"], cl["start"], cl["end"], cytobands)

    # Curated merge for adjacent 7q11.23 intervals (gap ~518 kb)
    refined = []
    for cl in clusters:
        if refined and refined[-1]["band"] == "7q11.23" and cl["band"] == "7q11.23":
            refined[-1]["end"] = max(refined[-1]["end"], cl["end"])
            refined[-1]["gds"].extend(cl["gds"])
        else:
            refined.append(cl)

    # Disambiguate separate loci sharing the same cytoband (a, b, ...)
    counts = Counter(cl["band"] for cl in refined)
    seen = Counter()
    gd_to_cluster = {}
    for cl in refined:
        band = cl["band"]
        if counts[band] > 1:
            cl["cluster_id"] = f"{band}{chr(ord('a') + seen[band])}"
            seen[band] += 1
        else:
            cl["cluster_id"] = band
        for gd_id in cl["gds"]:
            gd_to_cluster[gd_id] = cl["cluster_id"]

    return refined, gd_to_cluster


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    cytobands = load_cytobands(CYTOBAND_BED)
    chrom_sizes = load_chrom_sizes(CHROM_SIZES_FILE)

    # 1. Combine source datasets
    sources = []
    for path, tag in SOURCE_BEDS:
        for idx, (chrom, start, end) in enumerate(sorted(load_bed3(path)), 1):
            sources.append((chrom, start, end, f"CNV-{idx}.{tag}"))

    # 2. Merge >=75% reciprocal overlap loci -> 215 GDs
    gds = merge_reciprocal_overlap(sources, MIN_RECIPROCAL_OVERLAP)

    # 3. Cluster adjacent GDs (<500 kb) -> 132 clusters
    clusters, gd_to_cluster = cluster_gds(gds, cytobands, CLUSTER_DISTANCE)

    with open(OUT_GDS, "w") as f:
        for chrom, start, end, gd_id in gds:
            f.write(f"{chrom}\t{start}\t{end}\t{gd_id}\t{gd_to_cluster[gd_id]}\n")

    with open(OUT_CLUSTERS, "w") as f:
        for cl in clusters:
            f.write(f"{cl['chrom']}\t{cl['start']}\t{cl['end']}\t{cl['cluster_id']}\n")

    # 4. Extract +/-100 kb breakpoint intervals -> 430 breakpoints
    with open(OUT_BREAKPOINTS, "w") as f:
        for chrom, start, end, gd_id in gds:
            cl_id = gd_to_cluster[gd_id]
            clen = chrom_sizes[chrom]
            for pos, suffix in [(start, "bp1"), (end, "bp2")]:
                bp_s = max(0, pos - BREAKPOINT_FLANK)
                bp_e = min(clen, pos + 1 + BREAKPOINT_FLANK)
                f.write(f"{chrom}\t{bp_s}\t{bp_e}\t{gd_id}_{suffix}\t{cl_id}\n")

    print(f"Done: {len(sources)} sources -> {len(gds)} GDs -> {len(clusters)} clusters -> {len(gds) * 2} breakpoints.")


if __name__ == "__main__":
    main()
