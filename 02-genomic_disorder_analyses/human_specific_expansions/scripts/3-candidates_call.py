#!/usr/bin/env python3
"""
Call candidate human-specific expansion intervals from baseline-corrected
100-bp log2(human/chimp) coverage ratios using MAD-based thresholds,
bidirectional signal extension, and two-round gap bridging.

Inputs:
  -i, --input   Windowed coverage table (<region>.k36-s1-e2.depth.tsv from step 2)

Outputs (prefix given by -o / --output):
  <output>.candidates.bed  Candidate expansion intervals (BED4)
  <output>.candidates.tsv  Candidate QC summary table
  <output>.signal.tsv      Per-window annotated signal table
"""

import argparse
import numpy as np
import pandas as pd

OUT_COLS = [
    "chrom", "start", "end", "candidate_id",
    "local_start", "local_end", "length",
    "informative_bp", "repeat_fraction",
    "bridge_only_fraction", "chimp_zero_fraction",
    "median_signal", "max_signal", "support_fraction",
    "median_human_depth", "median_chimp_depth",
]


def robust_stats(x, min_scale=0.1):
    """Return median and MAD-based scale estimate."""
    x = np.asarray(x)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        raise ValueError("No values available for background estimation")
    center = np.median(x)
    mad = np.median(np.abs(x - center))
    scale = max(1.4826 * mad, min_scale)
    return center, scale


def get_runs(mask, min_bins=1):
    """Convert contiguous True runs into [left, right] bin index pairs."""
    idx = np.flatnonzero(mask)
    if len(idx) == 0:
        return []
    groups = np.split(idx, np.where(np.diff(idx) > 1)[0] + 1)
    return [[g[0], g[-1]] for g in groups if len(g) >= min_bins]


def write_runs(df, runs, path, prefix):
    """Write index-based runs as BED4."""
    with open(path, "w") as out:
        for i, (left, right) in enumerate(runs, 1):
            out.write(f"{df.iloc[left].chrom}\t{int(df.iloc[left].start)}\t{int(df.iloc[right].end)}\t{prefix}_{i}\n")


def expand_runs(signal, runs, threshold):
    """Extend seeds bilaterally through adjacent bins >= threshold."""
    out = []
    for left, right in runs:
        while left > 0 and np.isfinite(signal[left - 1]) and signal[left - 1] >= threshold:
            left -= 1
        while right + 1 < len(signal) and np.isfinite(signal[right + 1]) and signal[right + 1] >= threshold:
            right += 1

        if out and left <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], right)
        else:
            out.append([left, right])
    return out


def longest_true_bp(mask, widths):
    """Longest continuous True span in bp."""
    best = current = 0
    for flag, width in zip(mask, widths):
        if flag:
            current += int(width)
            best = max(best, current)
        else:
            current = 0
    return best


def gap_stats(gap, normal_thr):
    """Compute normal-signal and missing/repeat fractions across an inter-run gap."""
    bp = (gap.end - gap.start).to_numpy()
    total = bp.sum()
    normal = (gap.callable & gap.smooth_signal.notna() & (gap.smooth_signal <= normal_thr)).to_numpy()
    missing = gap.bridge_only.to_numpy()
    return {
        "missing_fraction": bp[missing].sum() / total,
        "normal_fraction": bp[normal].sum() / total,
        "longest_normal": longest_true_bp(normal, bp),
    }


def bridge_runs(df, runs, normal_thr, max_gap, max_normal_fraction, max_normal_run, min_missing_fraction=0):
    """Merge neighboring runs when intervening gap meets bridging criteria."""
    if not runs:
        return []

    out = [runs[0]]
    for left, right in runs[1:]:
        prev_right = out[-1][1]
        gap = df.iloc[prev_right + 1:left]
        if gap.empty:
            out[-1][1] = right
            continue

        gap_bp = int(df.iloc[left].start - df.iloc[prev_right].end)
        s = gap_stats(gap, normal_thr)
        if (
            gap_bp <= max_gap
            and s["normal_fraction"] <= max_normal_fraction
            and s["longest_normal"] <= max_normal_run
            and s["missing_fraction"] >= min_missing_fraction
        ):
            out[-1][1] = right
        else:
            out.append([left, right])
    return out


def summarize(df, runs, threshold, min_length, min_info_bp, min_support):
    """Filter candidate intervals and compute summary metrics."""
    rows = []
    region_start = df.start.min()

    for left, right in runs:
        x = df.iloc[left:right + 1]
        start, end = int(x.start.iloc[0]), int(x.end.iloc[-1])
        length = end - start
        bp = x.end - x.start

        informative = x.callable & x.corrected_log2_ratio.notna()
        if not informative.any():
            continue

        # Weight informative bins by non-repeat fraction
        weights = bp * (1 - x.repeat_fraction)
        w = weights[informative]
        signal = x.loc[informative, "corrected_log2_ratio"]
        info_bp = w.sum()
        support = w[signal >= threshold].sum() / info_bp

        if length < min_length or info_bp < min_info_bp or support < min_support or signal.median() < threshold:
            continue

        rows.append({
            "chrom": x.chrom.iloc[0],
            "start": start,
            "end": end,
            "local_start": start - region_start,
            "local_end": end - region_start,
            "length": length,
            "informative_bp": int(info_bp),
            "repeat_fraction": np.average(x.repeat_fraction, weights=bp),
            "bridge_only_fraction": bp[x.bridge_only].sum() / length,
            "chimp_zero_fraction": bp[x.chimp_zero].sum() / length,
            "median_signal": signal.median(),
            "max_signal": signal.max(),
            "support_fraction": support,
            "median_human_depth": x.loc[informative, "human_depth"].median(),
            "median_chimp_depth": x.loc[informative, "chimp_depth"].median(),
        })

    out = pd.DataFrame(rows)
    if out.empty:
        return pd.DataFrame(columns=OUT_COLS)

    out.insert(3, "candidate_id", [f"HSD_{i}" for i in range(1, len(out) + 1)])
    return out[OUT_COLS]


def main():
    p = argparse.ArgumentParser(description="Call candidate human-specific expansion regions.")
    p.add_argument("-i", "--input", required=True)
    p.add_argument("-o", "--output", required=True)

    # Signal and calling thresholds
    p.add_argument("--smooth-bins", type=int, default=5)
    p.add_argument("--repeat-cutoff", type=float, default=0.8)
    p.add_argument("--background-repeat-max", type=float, default=0.2)
    p.add_argument("--seed-mad", type=float, default=3)
    p.add_argument("--extend-mad", type=float, default=1.5)
    p.add_argument("--normal-mad", type=float, default=0.5)
    p.add_argument("--min-scale", type=float, default=0.1)
    p.add_argument("--min-seed-bins", type=int, default=3)

    # Short-gap and rescue bridging parameters
    p.add_argument("--short-gap", type=int, default=3000)
    p.add_argument("--short-normal-frac", type=float, default=0.30)
    p.add_argument("--short-normal-run", type=int, default=500)
    p.add_argument("--rescue-gap", type=int, default=10000)
    p.add_argument("--rescue-missing-frac", type=float, default=0.60)
    p.add_argument("--rescue-normal-frac", type=float, default=0.20)
    p.add_argument("--rescue-normal-run", type=int, default=1000)

    # Candidate QC filters
    p.add_argument("--min-length", type=int, default=5000)
    p.add_argument("--min-info-bp", type=int, default=2000)
    p.add_argument("--min-support", type=float, default=0.70)
    args = p.parse_args()

    df = pd.read_csv(args.input, sep="\t")

    # 1. Partition callable vs bridge-only bins (repeat-heavy or chimp depth == 0)
    df["chimp_zero"] = df.chimp_depth.isna() | (df.chimp_depth <= 0)
    df["bridge_only"] = (df.repeat_fraction >= args.repeat_cutoff) | df.chimp_zero
    df["callable"] = ~df.bridge_only & df.corrected_log2_ratio.notna()

    # 2. Smooth signal across callable bins and compute MAD thresholds
    df["smooth_signal"] = df.corrected_log2_ratio
    df.loc[~df.callable, "smooth_signal"] = np.nan
    df["smooth_signal"] = df.smooth_signal.rolling(args.smooth_bins, center=True, min_periods=2).median()
    df.loc[~df.callable, "smooth_signal"] = np.nan

    background = df.loc[
        df.callable & (df.repeat_fraction < args.background_repeat_max) & (df.human_depth > 0) & (df.chimp_depth > 0),
        "smooth_signal",
    ].dropna()
    center, scale = robust_stats(background, args.min_scale)
    seed_thr = center + args.seed_mad * scale
    extend_thr = center + args.extend_mad * scale
    normal_thr = center + args.normal_mad * scale

    # 3. Seed detection and bilateral extension
    seeds = get_runs(df.smooth_signal.ge(seed_thr).fillna(False).to_numpy(), args.min_seed_bins)
    initial_runs = expand_runs(df.smooth_signal.to_numpy(), seeds, extend_thr)

    # 4. Two-round gap bridging (short gaps, then repeat/missing-dominated gaps)
    short_runs = bridge_runs(df, initial_runs, normal_thr, args.short_gap, args.short_normal_frac, args.short_normal_run)
    rescue_runs = bridge_runs(
        df, short_runs, normal_thr,
        args.rescue_gap, args.rescue_normal_frac, args.rescue_normal_run,
        min_missing_fraction=args.rescue_missing_frac,
    )

    # 5. Candidate QC and output writing
    candidates = summarize(df, rescue_runs, extend_thr, args.min_length, args.min_info_bp, args.min_support)
    candidates[["chrom", "start", "end", "candidate_id"]].to_csv(
        f"{args.output}.candidates.bed", sep="\t", header=False, index=False
    )
    candidates.to_csv(f"{args.output}.candidates.tsv", sep="\t", index=False, na_rep="NA")

    df["candidate_id"] = "."
    for c in candidates.itertuples():
        mask = (df.chrom == c.chrom) & (df.start < c.end) & (df.end > c.start)
        df.loc[mask, "candidate_id"] = c.candidate_id
    df.to_csv(f"{args.output}.signal.tsv", sep="\t", index=False, na_rep="NA")

    print(f"Background: center={center:.4f}, scale={scale:.4f} | Candidates: {len(candidates)}")


if __name__ == "__main__":
    main()
