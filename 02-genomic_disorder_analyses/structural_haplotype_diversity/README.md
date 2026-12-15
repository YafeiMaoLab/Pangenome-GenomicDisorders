# Structural Haplotype Diversity at Genomic Disorder Loci

Code and curated coordinates for (1) extracting fully resolved syntenic sequences across 908 human haplotypes (APGp1, HGSVC3, HPRC2) for the 17 genomic disorder (GD) loci carrying human-specific expansions on **T2T-CHM13**, and (2) constructing local pangenome graphs (PGGB) to quantify breakpoint structural diversity (Shannon entropy and relative length variation CMAD).

## External Inputs Required

Edit the paths at the top of `scripts/population_syntenic_regions/1-fetch_syntenic_regions.sh` and `scripts/breakpoint_diversity/1-extract_breakpoint_sequences.sh` before running:
- `HAP_LIST`: Haplotype ID list.
- `PAF_DIR`: Whole-genome haplotype-to-T2T-CHM13 PAF alignments (`<hap>.asm5_non-secondary.paf`, generated with `minimap2 -a -x asm5 --eqx -c --cs -K 3G --secondary=no`).
- `NONGAP_DIR`: Per-haplotype non-gap BED files (`<hap>.non-gaps.bed`, non-N intervals) for splitting alignments at assembly gaps.
- `ASSEMBLY_DIR`: Per-haplotype assembly FASTA files (`<hap>.fasta`).
- `T2T_CHM13_FASTA`: T2T-CHM13 reference genome FASTA.

## Requirements

- `minimap2` (v2.30), `rustybam` (`rb`, v0.1.34), `bedtools` (v2.31.1), `samtools` (v1.22.1), `bgzip`, GNU `parallel`
- `pggb` (commit 5134732), `odgi` (v0.9.4)
- `python3` (`numpy`, `pandas`, `scipy` for breakpoint diversity summary)

## Usage

Run sequentially from `structural_haplotype_diversity/`:

```bash
# Part 1: Population syntenic sequence extraction
bash scripts/population_syntenic_regions/1-fetch_syntenic_regions.sh

# Part 2: Breakpoint structural diversity evaluation
bash scripts/breakpoint_diversity/1-extract_breakpoint_sequences.sh
bash scripts/breakpoint_diversity/2-build_pggb_and_odgi_distance.sh
python3 scripts/breakpoint_diversity/3-calc_breakpoint_diversity.py
```

**Main outputs:**
- `results/population_syntenic_regions/4-final_results/`: `pass/<locus>.syntenic_regions.tsv`, `sequences/<locus>_extend.fasta`
- `results/breakpoint_diversity/1-breakpoint_fasta/`: `<bp_id>.PanSN.fasta` and `.fai`
- `results/breakpoint_diversity/2-pggb_graphs/` & `3-odgi_distance/`: local PGGB graphs (`.og`) and ODGI pairwise path Jaccard distance tables
- `results/breakpoint_diversity/4-diversity_summary/49_breakpoints.diversity_summary.tsv`: Shannon entropy, diversity status, and CMAD across all 49 breakpoints

## Notes

- Curated reference files in `resources/`: `17_GD_loci.reference_regions.T2T-CHM13.tsv` (17 loci core and extended coordinates) and `17_GD_loci.49_breakpoints.T2T-CHM13.bed` (49 refined breakpoints matching Supplementary Table 20).
- Assembly completeness thresholds: `alen >= 50 kb`, `MAPQ >= 30`, primary `span_cov >= 0.90` and `align_cov >= 0.30`, secondary `<= 0.10`, flanks or 100-kb edges `>= 0.90`; high structural diversity threshold: `Shannon_Entropy > 1.0` at clustering threshold `t = 0.05`.
