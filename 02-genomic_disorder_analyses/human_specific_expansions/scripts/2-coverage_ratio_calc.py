#!/usr/bin/env python3
"""
Compute 100-bp windowed human-to-chimpanzee k-mer coverage ratios normalized
against the robust locus-wide background.

Inputs:
  --human       Human per-base depth bedGraph (from step 1)
  --chimp       Chimpanzee per-base depth bedGraph (from step 1)
  --repeat-bed  Repeat mask BED file(s) on T2T-CHM13 (TRF, RepeatMasker; repeatable)

Outputs:
  <output>.tsv                 100-bp windowed depth, repeat fraction, and log2 ratios
  <output>.corrected.bedGraph  Baseline-corrected log2(human/chimp) signal bedGraph
"""

import argparse
import numpy as np
import pandas as pd


def read_bedgraph(path):
    """Read single-chromosome bedGraph into DataFrame."""
    df = pd.read_csv(path, sep="\t", header=None, names=["chrom", "start", "end", "depth"])
    if df.chrom.nunique() != 1:
        raise ValueError(f"{path}: expected one chromosome")
    return df


def to_array(df, chrom, start, end):
    """Expand bedGraph intervals into a per-base depth array."""
    arr = np.full(end - start, np.nan)
    for s, e, depth in df.loc[df.chrom == chrom, ["start", "end", "depth"]].itertuples(index=False):
        s, e = max(s, start), min(e, end)
        if e > s:
            arr[s - start:e - start] = depth
    return arr


def repeat_mask(paths, chrom, start, end):
    """Merge repeat BED files into a per-base boolean mask."""
    mask = np.zeros(end - start, dtype=bool)
    for path in paths:
        bed = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
        for s, e in bed.loc[bed.chrom == chrom, ["start", "end"]].itertuples(index=False):
            s, e = max(s, start), min(e, end)
            if e > s:
                mask[s - start:e - start] = True
    return mask


def make_bins(human, chimp, repeats, start, bin_size):
    """Summarize depth and repeat fraction into fixed-size windows."""
    rows = []
    for i in range(0, len(human), bin_size):
        j = min(i + bin_size, len(human))
        h, c = human[i:j], chimp[i:j]
        valid = np.isfinite(h) & np.isfinite(c)
        rows.append({
            "start": start + i,
            "end": start + j,
            "length": j - i,
            "valid_bp": valid.sum(),
            "repeat_fraction": repeats[i:j].mean(),
            "human_depth": np.nanmean(h[valid]) if valid.any() else np.nan,
            "chimp_depth": np.nanmean(c[valid]) if valid.any() else np.nan,
        })
    return pd.DataFrame(rows)


def estimate_baseline(x, n_iter=3):
    """Iterative median/MAD baseline excluding large outliers."""
    x = np.asarray(x)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        raise ValueError("No values available for baseline estimation")

    for _ in range(n_iter):
        center = np.median(x)
        mad = np.median(np.abs(x - center))
        cutoff = max(0.5, 4 * 1.4826 * mad)
        keep = np.abs(x - center) <= cutoff
        if keep.all():
            break
        x = x[keep]
    return float(np.median(x))


def write_bedgraph(df, column, chrom, path):
    """Write non-NA window values as bedGraph."""
    with open(path, "w") as out:
        for r in df[df[column].notna()].itertuples():
            out.write(f"{chrom}\t{r.start}\t{r.end}\t{getattr(r, column):.6f}\n")


def main():
    p = argparse.ArgumentParser(description="Compute baseline-corrected log2(human/chimp) coverage ratios.")
    p.add_argument("--human", required=True)
    p.add_argument("--chimp", required=True)
    p.add_argument("--repeat-bed", action="append", default=[])
    p.add_argument("--bin-size", type=int, default=100)
    p.add_argument("--baseline-repeat-max", type=float, default=0.5)
    p.add_argument("--edge-bp", type=int, default=500)
    p.add_argument("--epsilon-frac", type=float, default=0.01)
    p.add_argument("-o", "--output", required=True)
    args = p.parse_args()

    hdf = read_bedgraph(args.human)
    cdf = read_bedgraph(args.chimp)

    chrom = hdf.chrom.iloc[0]
    if cdf.chrom.iloc[0] != chrom:
        raise ValueError("Human and chimp bedGraphs use different chromosomes")

    start = max(hdf.start.min(), cdf.start.min())
    end = min(hdf.end.max(), cdf.end.max())

    human = to_array(hdf, chrom, start, end)
    chimp = to_array(cdf, chrom, start, end)
    repeats = repeat_mask(args.repeat_bed, chrom, start, end)

    df = make_bins(human, chimp, repeats, start, args.bin_size)

    # Raw log2(human / chimp) ratio with pseudocount
    chimp_positive = df.loc[df.chimp_depth > 0, "chimp_depth"]
    if chimp_positive.empty:
        raise ValueError("No positive chimp coverage")

    epsilon = chimp_positive.median() * args.epsilon_frac
    df["raw_log2_ratio"] = np.log2((df.human_depth + epsilon) / (df.chimp_depth + epsilon))

    # Subtract robust locus-wide baseline estimated from interior non-repeat bins
    baseline_bins = (
        (df.repeat_fraction <= args.baseline_repeat_max)
        & (df.human_depth > 0)
        & (df.chimp_depth > 0)
        & (df.start >= start + args.edge_bp)
        & (df.end <= end - args.edge_bp)
    )
    baseline = estimate_baseline(df.loc[baseline_bins, "raw_log2_ratio"])
    df["corrected_log2_ratio"] = df.raw_log2_ratio - baseline

    # Write outputs
    df.insert(0, "chrom", chrom)
    df.to_csv(f"{args.output}.tsv", sep="\t", index=False, na_rep="NA")
    write_bedgraph(df, "corrected_log2_ratio", chrom, f"{args.output}.corrected.bedGraph")

    print(f"Region: {chrom}:{start}-{end} | Bins: {len(df)} | Baseline log2(H/C): {baseline:.4f}")


if __name__ == "__main__":
    main()
