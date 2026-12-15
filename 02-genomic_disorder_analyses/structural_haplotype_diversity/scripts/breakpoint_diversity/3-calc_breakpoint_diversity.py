#!/usr/bin/env python3
"""
Quantify structural diversity for all 49 breakpoint regions across 17 GD loci (Table S20).

Metrics (SI Section 3.3.2):
  - Shannon_Entropy:  Shannon entropy (base e) of haplotype clusters from average-linkage
                      hierarchical clustering of ODGI path Jaccard distances (threshold = 0.05)
  - Diversity_Status: "High" if Shannon_Entropy > 1.0 else "Low"
  - CMAD:             Normal-scaled median absolute deviation of haplotype lengths / median length
"""

import os
import numpy as np
import pandas as pd
import scipy.cluster.hierarchy as hc
from scipy.spatial.distance import squareform
from scipy.stats import entropy, median_abs_deviation

# ---- Inputs ----
BP_BED = "resources/17_GD_loci.49_breakpoints.T2T-CHM13.bed"
FAI_DIR = "results/breakpoint_diversity/1-breakpoint_fasta"   # <bp_id>.PanSN.fasta.fai
DIST_DIR = "results/breakpoint_diversity/3-odgi_distance"     # <bp_id>.odgi_jaccard_distance.tsv

# ---- Parameters ----
DIST_THRESHOLD = 0.05
HIGH_ENTROPY_CUTOFF = 1.0

# ---- Outputs ----
OUT_TSV = "results/breakpoint_diversity/4-diversity_summary/49_breakpoints.diversity_summary.tsv"


def calc_graph_diversity(dist_path: str, threshold: float):
    """Run average-linkage clustering on ODGI Jaccard distances and compute Shannon entropy."""
    df = pd.read_csv(dist_path, sep="\t")
    mat = df.pivot(index="group.a", columns="group.b", values="jaccard.distance")
    dist_mat = mat.combine_first(mat.T).fillna(0.0)

    condensed = squareform(dist_mat.to_numpy())
    linkage = hc.average(condensed)
    labels = hc.fcluster(linkage, t=threshold, criterion="distance")

    _, cluster_counts = np.unique(labels, return_counts=True)
    shannon = float(entropy(cluster_counts, base=np.e))
    return len(dist_mat), len(cluster_counts), float(condensed.mean()), shannon


def calc_length_cmad(fai_path: str):
    """Compute normal-scaled MAD normalized by median haplotype length (CMAD)."""
    lengths = pd.read_csv(fai_path, sep="\t", header=None, usecols=[1]).iloc[:, 0].dropna()
    med = float(lengths.median())
    if med == 0:
        return np.nan
    mad = float(median_abs_deviation(lengths, scale="normal"))
    return mad / med


def main():
    bp_df = pd.read_csv(BP_BED, sep="\t", header=None, names=["chrom", "start", "end", "bp_id"])

    rows = []
    for bp_id in bp_df["bp_id"]:
        dist_path = os.path.join(DIST_DIR, f"{bp_id}.odgi_jaccard_distance.tsv")
        fai_path = os.path.join(FAI_DIR, f"{bp_id}.PanSN.fasta.fai")

        n_haps, n_clusters, mean_dist, shannon = calc_graph_diversity(dist_path, DIST_THRESHOLD)
        cmad = calc_length_cmad(fai_path)
        status = "High" if shannon > HIGH_ENTROPY_CUTOFF else "Low"

        rows.append({
            "Breakpoint_ID": bp_id,
            "N_Haplotypes": n_haps,
            "N_Clusters": n_clusters,
            "Mean_Jaccard_Distance": mean_dist,
            "Shannon_Entropy": shannon,
            "Diversity_Status": status,
            "CMAD": cmad,
        })

    out_df = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(os.path.abspath(OUT_TSV)), exist_ok=True)
    out_df.to_csv(OUT_TSV, sep="\t", index=False, float_format="%.6f")
    print(f"Done. Summarized {len(out_df)} breakpoints -> {OUT_TSV}")


if __name__ == "__main__":
    main()
