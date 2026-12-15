#!/usr/bin/env python3
"""
Summarize genome-wide enrichment and plot fold enrichment with empirical P values (Fig. 3a).

Statistics:
  - expected        = median(control)
  - fold_enrichment = observed / expected
  - empirical_p     = (count(control >= observed) + 1) / (N_perm + 1)  [one-sided]
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---- Inputs ----
OBSERVED_TSV = "results/enrichment/observed_metrics.tsv"
CONTROL_DIR = "results/enrichment"
FEATURES = ["TE", "TR", "SD", "simple_bubbles", "structural_bubbles"]

# ---- Outputs ----
OUT_TABLE = "results/enrichment/genome_wide_enrichment.summary.tsv"
OUT_PDF = "results/enrichment/genome_wide_enrichment.pdf"


def format_pvalue(p: float, n_perm: int) -> str:
    """Format empirical P value for plot annotation."""
    if p <= 1.0 / (n_perm + 1):
        return f"P < {1.0 / n_perm:.0e}"
    if p < 0.001:
        return f"P = {p:.1e}"
    return f"P = {p:.3f}"


def main():
    obs_df = pd.read_csv(OBSERVED_TSV, sep="\t")
    obs_map = dict(zip(obs_df["feature"], obs_df["observed"]))

    # 1. Compute fold enrichment and one-sided empirical P values
    rows = []
    n_perm = 0
    for feat in FEATURES:
        control = np.loadtxt(os.path.join(CONTROL_DIR, f"{feat}.control.txt"), ndmin=1)
        n_perm = len(control)

        obs = float(obs_map[feat])
        expected = float(np.median(control))
        fold = obs / expected
        emp_p = (int(np.sum(control >= obs)) + 1) / (n_perm + 1)
        rows.append([feat, obs, expected, fold, emp_p])

    res_df = pd.DataFrame(
        rows,
        columns=["feature", "observed", "expected", "fold_enrichment", "empirical_p"],
    )

    os.makedirs(os.path.dirname(os.path.abspath(OUT_TABLE)), exist_ok=True)
    res_df.to_csv(OUT_TABLE, sep="\t", index=False)
    print(res_df.to_string(index=False))

    # 2. Plot fold enrichment dot plot
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, ax = plt.subplots(figsize=(5, 3))
    y = np.arange(len(res_df))
    x = res_df["fold_enrichment"].values

    ax.plot(x, y, "s", ms=8)
    ax.axvline(1.0, ls="--", lw=1, color="grey")
    ax.set(
        yticks=y,
        yticklabels=res_df["feature"],
        xlabel="Fold enrichment (observed / expected)",
    )
    ax.invert_yaxis()
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)

    x_min = min(1.0, float(x.min()))
    x_max = max(1.0, float(x.max()))
    span = x_max - x_min if x_max > x_min else 1.0
    label_x = x_max + span * 0.08

    for i, p in enumerate(res_df["empirical_p"]):
        ax.text(label_x, i, format_pvalue(p, n_perm), va="center", fontsize=10)

    ax.set_xlim(x_min - span * 0.08, label_x + span * 0.35)

    os.makedirs(os.path.dirname(os.path.abspath(OUT_PDF)), exist_ok=True)
    plt.savefig(OUT_PDF, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
