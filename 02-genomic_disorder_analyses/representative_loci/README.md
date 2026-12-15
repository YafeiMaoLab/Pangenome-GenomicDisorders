# Structural Haplotype, Evolutionary, and Patient Genome Analyses at Representative Loci (2q13, 22q11.2, 3q29)

Code and curated syntenic block resources for population structural haplotype characterization, evolutionary phylogeny, archaic copy-number estimation, and clinical patient genome assembly/breakpoint analysis at **2q13**, **22q11.2**, and **3q29** on **T2T-CHM13** (Figs. 4–6).

## External Inputs Required

Edit the file paths and target regions at the top of each workflow script before running:
- **Reference genome:** T2T-CHM13 reference FASTA (`chr3.fasta` and breakpoint gene GFF for *ITPR1* and *NLGN1*).
- **Population & primate assemblies (`scripts/population_haplotype_analysis/`):** Complete locus haplotype assemblies from APGp1, HGSVC3, HPRC1/HPRC2, and great apes; modern truth-set and archaic (Denisovan, Neanderthal) short-read BAMs + mappable BEDs for 22q11.2 block 3 copy-number estimation.
- **Clinical & published patient datasets (`scripts/patient_genome_analysis/`):**
  - Newly generated clinical patient sequencing data (2q13 deletion, 3q29 deletion/duplication, and concomitant deletion–duplication families) are under controlled access and available upon institutional approval.
  - Published 3q29 recurrent deletion trio (Family 15): Yilmaz et al., *Genome Medicine* 15 (2023), https://doi.org/10.1186/s13073-023-01184-5.
  - Published 22q11.2 microdeletion long-read datasets: Zhou et al., *PNAS* 121 (2024), https://doi.org/10.1073/pnas.2322834121.

## Requirements

- Assembly & phasing: `hifiasm` (v0.25.0-r726), `verkko` (v2.2.1), `yak`, `meryl`, `merqury`, `gfatools`, `GraphAligner` (v1.0.20)
- Alignment, block annotation & breakpoint analysis: `minimap2` (v2.30), `MUMmer` (v4.0.0), `samtools` (v1.22.1), `bedtools` (v2.31.1), `rustybam` (v0.1.34), `bcftools`, `liftoff` (v1.6.3), `gffread`, `motifence` (v0.1.1), GNU `parallel`
- Phylogeny & regression: `mafft` (v7.525+), `trimal` (v1.5), `iqtree2` (v2.4.0), `beast` (BEAST2 v2.7.7), `python3` (`pandas`, `scipy`)

## Usage

Run all scripts from `representative_loci/`:

```bash
# A. Population haplotype characterization, phylogeny & archaic copy number
bash scripts/population_haplotype_analysis/haplotype_characterization/1-block_refinement_and_annotation.sh
bash scripts/population_haplotype_analysis/evolutionary_phylogeny/1-22q11_block3_phylogeny.sh
bash scripts/population_haplotype_analysis/evolutionary_phylogeny/2-3q29_subbubble2_phylogeny.sh
bash scripts/population_haplotype_analysis/archaic_copy_number/1-calc_block3_coverage.sh
python3 scripts/population_haplotype_analysis/archaic_copy_number/2-estimate_archaic_cn.py

# B. Clinical patient genome assembly & rearrangement analysis
bash scripts/patient_genome_analysis/genome_assembly/1-patient_genome_assembly.sh
bash scripts/patient_genome_analysis/rearrangement_analysis/1-locus_alignment_and_annotation.sh
bash scripts/patient_genome_analysis/rearrangement_analysis/2-breakpoint_refinement.sh
bash scripts/patient_genome_analysis/inversion_recombination/1-inversion_and_gene_disruption.sh
bash scripts/patient_genome_analysis/inversion_recombination/2-recombination_and_prdm9_test.sh
```

**Main outputs:**
- `results/1-haplotype_characterization/`: NUCmer validation tables and filtered homologous block annotations per haplotype
- `results/2-evolutionary_phylogeny/`: trimmed MSAs, `IQ-TREE2` ML trees, and `BEAST2` divergence-time runs
- `results/3-archaic_copy_number/`: control-normalized relative coverage and predicted archaic 22q11.2 block 3 copy numbers
- `results/1-genome_assembly/`, `results/2-rearrangement_analysis/`, `results/3-inversion_recombination/`: phased patient assemblies, rearrangement/breakpoint alignments, informative SNV VCFs, *ITPR1*/*NLGN1* annotations, and PRDM9 motif permutation summary

## Notes

- **Syntenic block decomposition strategy:** Local PGGB graph construction follows `structural_haplotype_diversity/`. For structurally straightforward loci such as **2q13**, graph-based haplotype decomposition (`01-pangenome_annotation/haplotype_decomposition`) alone resolves homologous blocks and structural haplotypes. For structurally complex loci (**22q11.2** and **3q29**), graph decomposition was combined with pairwise `NUCmer` (`--maxmatch -l 100`) validation and extensive manual curation of block boundaries before mapping the refined blocks onto all assemblies with `minimap2`.
- Shared reference block coordinates in `resources/` match Supplementary Tables 21 (`2q13`), 24 (`22q11.2`), and 25 (`3q29`) on **T2T-CHM13**.
