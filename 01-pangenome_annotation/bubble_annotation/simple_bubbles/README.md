# Annotation of Simple Bubbles

This workflow uses completed [graph preparation](../../graph_preparation/README.md#outputs) results to identify simple bubbles in a pangenome graph. Inversions are excluded as independent bubble events, whereas sequence variants within inverted regions are retained.

## 1. Environment


```bash
conda create -n simple_bubbles -c conda-forge -c bioconda \
    python=3.11 snakemake samtools bcftools htslib bedtools minimap2 \
    vcflib pysam edlib
conda activate simple_bubbles
```


## 2. Configuration and run

In [simple.config.yaml](simple.config.yaml), set `shared_output_dir` to the absolute path of the `output_dir` from graph preparation. 

```yaml
shared_output_dir: /path/to/completed/preprocessing
output_dir: results/00_sim_bub
var_size: 1000
```

Run Snakemake from this directory. Relative paths are resolved from the working directory.

```bash
snakemake -s Snakefile --configfile simple.config.yaml --cores 8 --rerun-incomplete
```

## 3. Parameters

| Parameter | Default | Description |
| --- | --- | --- |
| `shared_output_dir` | `preprocess` | Completed graph preparation output directory. |
| `output_dir` | `results/00_sim_bub` | Directory for simple bubble results. |
| `var_size` | `1000` | Minimum variant length in bp. |

## 4. Output

The workflow writes a single compressed VCF to `<output_dir>/final_results/merged.vcf.gz`. It contains sequence variants and symbolic `<DUP>` records, with one genotype column per non-reference haplotype.
