#!/usr/bin/env python3
"""
Integrate read-depth genotypes (DEL1-DEL3) with PanGenie genotypes (INS1, INS2)
to infer diploid APOBEC3 structural haplotypes (hap1-hap6) from short reads (SI 2.5.3).

External input note:
  - 1KGP PanGenie callset (T2T-CHM13, HGSVC3 Release 1.0):
    pangenie_chm13_all_decomposed_lenient.vcf.gz (extract chr22:39518970 insertions)
    Download: https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC3/release/Genotyping_1kGP/PanGenie-genotypes/1.0/
    Pipeline: https://github.com/eblerjana/hgsvc3/tree/main/experiments/genotyping
  - PanGenie software: https://github.com/eblerjana/pangenie
"""

from itertools import combinations_with_replacement
import os
import pandas as pd

# ---- Inputs ----
HAP_SV_MAP = "resources/APOBEC3_haplotypes_sv_map.tsv"
DEL1_TSV = "results/3-haplotype_inference/genotypes/DEL1.genotyping.tsv"
DEL2_TSV = "results/3-haplotype_inference/genotypes/DEL2.genotyping.tsv"
DEL3_TSV = "results/3-haplotype_inference/genotypes/DEL3.genotyping.tsv"

# PanGenie raw genotype table at chr22:39518970 (extracted from pangenie_chm13_all_decomposed_lenient.vcf.gz)
PANGENIE_RAW_TSV = "/path/to/APOBEC3_INS.PanGenie_results.tsv"

# PanGenie variant IDs corresponding to INS1 (~17.2 kb, two allele branches) and INS2 (~20.0 kb)
INS1_COLS = ["chr22-39518970-SV-INS-17277-1", "chr22-39518970-SV-INS-17277-3"]
INS2_COL = "chr22-39518970-SV-INS-20085-2"

# ---- Outputs ----
OUTDIR = "results/3-haplotype_inference"
OUT_MERGED_SVS = os.path.join(OUTDIR, "all_samples.5_SVs.genotyping.tsv")
OUT_HAPLOTYPES = os.path.join(OUTDIR, "samples.APOBEC3_haplotypes.tsv")

SV_COLS = ["DEL1", "DEL2", "DEL3", "INS1", "INS2"]


def normalize_gt(gt: str) -> str:
    """Normalize unphased genotype string (e.g., 0/1 -> 1/0)."""
    gt = str(gt).strip().split(":")[0].replace("|", "/")
    if gt == "0/1":
        return "1/0"
    return gt


def parse_pangenie_insertions(path: str) -> pd.DataFrame:
    """Parse PanGenie genotypes for INS1 (merge two allele branches) and INS2."""
    pg = pd.read_csv(path, sep="\t", index_col="ID")
    for col in INS1_COLS + [INS2_COL]:
        pg[col] = pg[col].map(normalize_gt)

    def merge_ins1(row):
        g1, g2 = row[INS1_COLS[0]], row[INS1_COLS[1]]
        if g1 == "0/0" and g2 == "0/0":
            return "0/0"
        if {g1, g2} == {"0/0", "1/0"}:
            return "1/0"
        if {g1, g2} == {"0/0", "1/1"} or (g1 == "1/0" and g2 == "1/0"):
            return "1/1"
        return "uncertain"

    out = pd.DataFrame(index=pg.index)
    out.index.name = "sample"
    out["INS1"] = pg.apply(merge_ins1, axis=1)
    out["INS2"] = pg[INS2_COL]
    return out.reset_index()


def build_diploid_lookup(hap_map_path: str) -> dict:
    """Enumerate all 21 diploid haplotype combinations and their 5-SV genotype signatures."""
    hap_df = pd.read_csv(hap_map_path, sep="\t", index_col="hap_type")
    lookup = {}
    for h1, h2 in combinations_with_replacement(hap_df.index, 2):
        sig = []
        for sv in SV_COLS:
            g1, g2 = str(hap_df.loc[h1, sv]), str(hap_df.loc[h2, sv])
            sig.append("/".join(sorted([g1, g2], reverse=True)))
        lookup[tuple(sig)] = f"{h1}/{h2}"
    return lookup


def main():
    os.makedirs(OUTDIR, exist_ok=True)

    # 1. Load read-depth deletion genotypes (DEL1-DEL3)
    d1 = pd.read_csv(DEL1_TSV, sep="\t", header=None, names=["sample", "DEL1"])
    d2 = pd.read_csv(DEL2_TSV, sep="\t", header=None, names=["sample", "DEL2"])
    d3 = pd.read_csv(DEL3_TSV, sep="\t", header=None, names=["sample", "DEL3"])
    for df, col in [(d1, "DEL1"), (d2, "DEL2"), (d3, "DEL3")]:
        df[col] = df[col].map(normalize_gt)

    # 2. Parse PanGenie insertion genotypes (INS1, INS2) and merge all 5 SVs
    ins_df = parse_pangenie_insertions(PANGENIE_RAW_TSV)
    merged = d1.merge(d2, on="sample").merge(d3, on="sample").merge(ins_df, on="sample")
    merged.to_csv(OUT_MERGED_SVS, sep="\t", index=False)

    # 3. Match 5-SV signatures against the 21 diploid haplotype combinations
    lookup = build_diploid_lookup(HAP_SV_MAP)
    inferred = [
        {"sample": r["sample"], "diplotype": lookup.get(tuple(r[sv] for sv in SV_COLS), "uncertain")}
        for _, r in merged.iterrows()
    ]
    out_df = pd.DataFrame(inferred)
    out_df.to_csv(OUT_HAPLOTYPES, sep="\t", index=False)

    n_resolved = int((out_df["diplotype"] != "uncertain").sum())
    n_uncertain = int((out_df["diplotype"] == "uncertain").sum())
    print(f"Done. Resolved: {n_resolved}, Uncertain: {n_uncertain} -> {OUT_HAPLOTYPES}")


if __name__ == "__main__":
    main()
