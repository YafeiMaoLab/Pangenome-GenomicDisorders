#!/usr/bin/env python3
"""
Poisson maximum-likelihood read-depth genotyper for structural variants (SI 2.5.3).

Inputs:
  site_cov_file     Per-base coverage TSV (chrom, pos, depth)
  --sample          Sample ID
  --background-cov  Genome-wide background coverage
  --region-length   Total mappable length of target region (bp)
  --type            Variant type: DEL, DUP, or COMPLEX

Output (stdout):
  <sample><TAB><best_genotype>
"""

import argparse
import numpy as np
from scipy.stats import poisson


class PoissonGenotyper:
    """Assign SV genotype by maximizing Poisson log-likelihood over per-base depth."""

    def __init__(self, site_cov, bg_cov: float, variant_type: str, eps: float = 0.001):
        self.site_cov = np.asarray(site_cov)
        if variant_type == "DEL":
            self.genotype_means = {"0/0": bg_cov, "1/0": bg_cov / 2.0, "1/1": eps}
        elif variant_type == "DUP":
            self.genotype_means = {"0/0": bg_cov, "1/0": bg_cov * 1.5, "1/1": bg_cov * 2.0}
        elif variant_type == "COMPLEX":
            self.genotype_means = {
                "DEL|DEL": eps,
                "DEL|REF": bg_cov / 2.0,
                "REF|REF": bg_cov,
                "DUP|REF": bg_cov * 1.5,
                "DUP|DUP": bg_cov * 2.0,
            }
        else:
            raise ValueError(f"Unsupported variant type: {variant_type}")

    def genotype(self):
        """Return genotype with maximum Poisson log-likelihood."""
        scores = {}
        for gt, mu in self.genotype_means.items():
            ll = poisson.logpmf(self.site_cov, mu)
            scores[gt] = float(np.sum(np.nan_to_num(ll, nan=-np.inf, posinf=-np.inf, neginf=-np.inf)))
        return max(scores, key=scores.get), scores


def main():
    p = argparse.ArgumentParser(description="Poisson read-depth genotyper.")
    p.add_argument("site_cov_file", help="Per-base coverage file (chrom, pos, depth)")
    p.add_argument("-s", "--sample", required=True, help="Sample ID")
    p.add_argument("-c", "--background-cov", type=float, required=True, help="Genome-wide average coverage")
    p.add_argument("-l", "--region-length", type=int, required=True, help="Total mappable length (bp)")
    p.add_argument("-t", "--type", choices=["DEL", "DUP", "COMPLEX"], default="DEL")
    p.add_argument("-e", "--eps", type=float, default=0.001, help="Expected depth for homozygous deletion")
    args = p.parse_args()

    cov = np.loadtxt(args.site_cov_file, usecols=2, delimiter="\t", ndmin=1)
    if len(cov) < args.region_length:
        cov = np.pad(cov, (0, args.region_length - len(cov)), mode="constant")

    gt, _ = PoissonGenotyper(cov, args.background_cov, args.type, args.eps).genotype()
    print(f"{args.sample}\t{gt}")


if __name__ == "__main__":
    main()
