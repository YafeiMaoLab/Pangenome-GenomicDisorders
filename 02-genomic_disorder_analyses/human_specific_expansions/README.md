# Detection of Human-Specific Expansions at Genomic Disorder Loci

Pipeline and curated resources for detecting and validating human-specific sequence expansions (>10 kb) across human genomic disorder loci on T2T-CHM13 relative to chimpanzee (T2T-mPanTro3) and gorilla (T2T-mGorGor1).

## External Inputs Required

Edit the paths at the top of `run_human_specific_expansions.sh` before running:
- `SYNTENIC_FASTA_DIR`: Per-locus syntenic sequences (`<region>_extend.{human,chimp,gorilla}.fasta`) extracted from T2T-CHM13, T2T-mPanTro3, and T2T-mGorGor1 using `resources/disease_regions.126_syntenic.{human,chimp,gorilla}.bed`.
- `T2T_CHM13_FASTA`: T2T-CHM13 reference genome FASTA.
- `TRF_MASK_BED` & `RM_MASK_BED`: T2T-CHM13 TRF simple-repeat and RepeatMasker BED annotations.

## Requirements

- `seqkit`
- `mrsfast` (v3.4.2)
- `samtools` (v1.22.1)
- `bedtools` (v2.31.1)
- `minimap2` (v2.30)
- GNU `parallel`
- `python3` (`numpy`, `pandas`)

## Usage

Run from `human_specific_expansions/`:

```bash
bash run_human_specific_expansions.sh
```

**Main outputs (`results/4-merged_results/`):**
- `HSD_candidates.coverage.tsv`: Normalized human, chimp, and gorilla coverage for all >10 kb candidates
- `HSD_validated.H1.5-5_HC0.5.{tsv,bed}`: Validated human-specific expansions
- `HSD_validated.breakpoints_500kb.bed`: Validated expansions within +/-500 kb of GD breakpoints

## Notes

- Two large pericentromeric loci (`1p12-p11.2--1q21.1-q21.2` and `15q11.2-q13.3`) follow the same 4-step workflow after masking centromeric/satellite repeats with `bedtools maskfasta`.
- The final validated expansion coordinates across 17 GD loci (after manual inspection) are provided in `resources/17_GD_loci.human_specific_expansions.bed`.
