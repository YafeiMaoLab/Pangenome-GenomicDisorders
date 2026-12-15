# Genomic Disorder Loci Curation and Enrichment Analysis

Pipeline and curated resources for integrating human genomic disorder (GD) loci on T2T-CHM13 and testing genome-wide enrichment of repetitive sequences and pangenome graph bubbles at GD breakpoints.

## External Inputs Required

Repeat annotations (SD, TR, TE) and pangenome graph bubble annotations (simple bubbles, structurally complex bubbles) are provided by the upstream annotation pipeline and can be downloaded from **https://synplotter.sjtu.edu.cn/complex_regions/**. Place the downloaded BED files in `annotations/` (or edit `ANNOTATION_DIR` at the top of `scripts/2-run_enrichment_permutation.sh`).

## Requirements

- `python3` (`numpy`, `pandas`, `matplotlib`)
- `bedtools` (v2.31.1)
- GNU `parallel`

## Usage

Run sequentially from `genomic_disorder_loci/`:

```bash
# 1. Integrate 3 source datasets -> 215 GDs and 132 clusters
python3 scripts/1-integrate_genomic_disorder_loci.py

# 2. Run 10,000x permutation test for repeats (SD, TR, TE) and graph bubbles
bash scripts/2-run_enrichment_permutation.sh

# 3. Summarize fold enrichment, empirical P values, and generate summary plot
python3 scripts/3-summarize_enrichment.py
```

**Main outputs:**
- `results/curation/`: `215_GD_regions.T2T-CHM13.bed`, `132_GD_clusters.T2T-CHM13.bed`, `430_GD_breakpoints_100kb.T2T-CHM13.bed`
- `results/enrichment/`: `observed_metrics.tsv`, `<feature>.control.txt`, `genome_wide_enrichment.summary.tsv`, `genome_wide_enrichment.pdf`

## Notes

- Source GD coordinates in `resources/datasets/` were converted to T2T-CHM13 using `liftOver` (v482), with unmapped DECIPHER records anchored via protein-coding genes.
- Pre-generated `215_GD_regions.T2T-CHM13.bed` and `132_GD_clusters.T2T-CHM13.bed` are also provided in `resources/datasets/`.
