#!/usr/bin/env python3
"""
Fit a linear regression relating normalized short-read coverage to assembly-based
22q11.2 block 3 copy number in modern humans (truth set) and predict block 3 copy
number in archaic (Denisovan and Neanderthal) genomes (SI Section 4.6.4; Fig. 4e).
"""

import os
import pandas as pd
from scipy.stats import linregress

# ---- Inputs ----
# Truth set: sample, assembly_copynum, relative_cov (modern humans with paired assemblies & short reads)
TRUTH_SET_TSV = "/path/to/modern_truth_set.block3_cov_cn.tsv"

# Query samples (e.g., Denisovan, Neanderthal): sample, relative_cov
QUERY_COV_TSV = "results/3-archaic_copy_number/samples.block3_relative_coverage.tsv"

# ---- Outputs ----
OUTDIR = "results/3-archaic_copy_number"
OUT_PRED_TSV = os.path.join(OUTDIR, "archaic.block3_predicted_copy_number.tsv")


def main():
    os.makedirs(OUTDIR, exist_ok=True)

    truth_df = pd.read_csv(TRUTH_SET_TSV, sep="\t")
    query_df = pd.read_csv(QUERY_COV_TSV, sep="\t")

    # Fit linear model: relative_cov = slope * assembly_copynum + intercept
    fit = linregress(truth_df["assembly_copynum"], truth_df["relative_cov"])
    print(
        f"Linear fit: relative_cov = {fit.slope:.5f} * CN + {fit.intercept:.5f} "
        f"(r = {fit.rvalue:.4f}, R^2 = {fit.rvalue ** 2:.4f}, P = {fit.pvalue:.3e})"
    )

    # Invert regression to estimate diploid copy number for query genomes
    out_df = query_df[["sample", "relative_cov"]].copy()
    out_df["predicted_copynum"] = (out_df["relative_cov"] - fit.intercept) / fit.slope
    out_df.to_csv(OUT_PRED_TSV, sep="\t", index=False)

    print(f"Done. Predictions written to {OUT_PRED_TSV}")


if __name__ == "__main__":
    main()
