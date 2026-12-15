# Structural Haplotype Analysis at the APOBEC3 Locus

Code and curated resources for characterizing structural haplotypes (`hap1`–`hap6`), evolutionary clustering, and short-read genotyping at the **APOBEC3** gene cluster on **T2T-CHM13**.

## External Inputs Required

Edit the paths at the top of each workflow script before running:
- **Haplotype characterization (`scripts/haplotype_characterization/`):** T2T-CHM13 reference FASTA and representative haplotype assemblies.
- **Evolutionary analysis (`scripts/evolutionary_analysis/`):** T2T-CHM13 FASTA & TE/TR hard-masked FASTA, chimpanzee reference FASTA, human haplotype assemblies, and sample list.
- **Short-read genotyping (`scripts/haplotype_inference/`):** Short-read BAM alignments to T2T-CHM13, per-sample genome-wide background coverage table, and **PanGenie** raw genotypes for `INS1` and `INS2` (1KGP callset `pangenie_chm13_all_decomposed_lenient.vcf.gz` from HGSVC3 Release 1.0: https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC3/release/Genotyping_1kGP/PanGenie-genotypes/1.0/ ; pipeline: https://github.com/eblerjana/hgsvc3 ; software: https://github.com/eblerjana/pangenie).
- **Supplementary analyses (`scripts/supplementary_analyses/`):** Reference gene GFF (`APOBEC3_genes.gff`), ONT reads & FAST5 for methylation calling, `hap2` breakpoint MSA, and 1000 Genomes Project population count tables.

## Requirements

- `samtools` (v1.16+), `minimap2`, `bedtools`, `MUMmer` (v3.23+), `MAFFT` (v7.525), `rustybam`, `PanGenie` (v3.0.1+), GNU `parallel`
- `python3` (`numpy`, `pandas`, `scipy`)
- Optional (supplementary analyses): `liftoff`, `gffread`, `nanopolish`, `R` (`ggplot2`, `scatterpie`, `maps`, `kgp`, `tidyr`, `dplyr`, `ggrepel`)

## Usage

Run from `APOBEC3_analysis/`:

```bash
# 1. Haplotype characterization
bash scripts/haplotype_characterization/1-haplotype_comparison.sh

# 2. Evolutionary analysis of flanking sequences
bash scripts/evolutionary_analysis/1-flanking_alignment.sh
python3 scripts/evolutionary_analysis/2-snv_clustering.py

# 3. Short-read structural haplotype inference
bash scripts/haplotype_inference/1-deletion_genotyping.sh
python3 scripts/haplotype_inference/3-haplotype_inference.py
```

Supplementary analyses (gene annotation, CpG methylation, `hap2` breakpoint sliding-window identity, 1KGP Fisher's exact test, and world map) are consolidated in `scripts/supplementary_analyses/APOBEC3_supplementary_analyses.ipynb`.

**Main outputs:**
- `results/1-haplotype_characterization/`: representative haplotype `.fasta` and MUMmer `.nucmer.tsv`
- `results/2-evolutionary_analysis/2-snv_clustering/`: filtered flanking MSAs, chimpanzee-polarized `SNV_matrix.tsv`, and `hclust.nwk`
- `results/3-haplotype_inference/`: `DEL1`–`DEL3` depth genotypes, merged `all_samples.5_SVs.genotyping.tsv`, and `samples.APOBEC3_haplotypes.tsv`

## Notes

- Graph-based haplotype decomposition methodology is detailed in `01-pangenome_annotation/haplotype_decomposition`.
- Curated reference resources in `resources/` align with Supplementary Tables 15–16 and Supplementary Figure 14: `APOBEC3_syntenic_blocks.T2T-CHM13.bed` (`APOBEC3_block1`–`block9`), `APOBEC3_haplotypes_sv_map.tsv` (`hap1`–`hap6` × `DEL1`–`DEL3`, `INS1`–`INS2`), and mappable BEDs for `DEL1` and `DEL3` (single-line intervals such as `DEL2` and flanking coordinates are defined directly in scripts).
