# HPRC Pangenome TE Analysis

This workflow reads completed Pan-Preprocessing outputs, annotates DUP candidates, calls reference and nonreference TEs in each sample, and exports cohort matrices and allele frequencies. It uses the W paths, graph anchors, DUP candidates, and directional pairwise tables from the same graph run.

## Run the Workflow

Activate the TE environment. Snakemake, Python, Rscript, RepeatMasker, samtools, bedtools, and pigz must be available.

```bash
cd /home/jmhan/project/APG/github/06_Pan-TE_RUN/pipeline_v2
conda activate com_decom
snakemake -s Snakefile --configfile te.config.yaml --cores 80 --rerun-incomplete
```

The current 20-haplotype example can also be run from the `test` directory:

```bash
cd /home/jmhan/project/APG/github/test
conda activate com_decom
snakemake -s ../06_Pan-TE_RUN/pipeline_v2/Snakefile \
  --configfile te.v2.config.yaml --cores 80 --rerun-incomplete
```

Add `--dry-run` to inspect the job schedule. Select the `preprocess_only` target to stop after checking shared inputs and generating TE-specific DUP annotations. The default target continues through per-sample TE analysis, matrices, and AF. Resume a partially completed run with the same command and `--rerun-incomplete`.

In stage 01, each FASTA batch is a one-core job. In stage 05, each sample is a one-core job. `--cores` sets the scheduling budget across those jobs. Use `--config chrom_parallel=2 sample_parallel=20` to override the stage 03 limits.

## Configure a Run

Start from [te.config.yaml](te.config.yaml). Relative paths are resolved against the YAML file's directory. Use a separate `output_dir` for a new graph or sample set. Keep all coordinate-based inputs in the same reference and assembly coordinate systems.

| YAML field | Setting |
| --- | --- |
| `cohort` | Label used in output directories and filenames, such as `HPRC2_haplotypes20`. |
| `shared_output_dir` | Completed [Pan-Preprocessing](../../00_Pan-Preprocessing/) directory. It must contain `graph_preprocess.json`, node and path coordinates, graph anchors, DUP candidates, and `pairwise/pairwise.complete.json` with its per-sample tables. |
| `samples`, `chromosomes` | Optional overrides for the sample and chromosome TSV paths recorded in the shared manifest. Use them if the original tables have moved. The sample table can use `sample`, `genome`, `haplotype`, and `role`. The optional `individual` field defaults to `genome`. |
| `output_dir` | Directory for this run. The current example writes to `test/results/02_TE`. |
| `assembly_fasta_dir` | Directory of original assembly FASTAs and their indexes, named `<sample>.fa` and `<sample>.fa.fai`. Contig names and offsets must match the W paths. |
| `reference_repeatmasker`, `reference_trf` | Reference RepeatMasker and TRF annotations for the selected intervals. Plain or gzip-compressed BED inputs can be configured. The RepeatMasker input may use chromosome names such as `chr7`; the workflow maps these to the reference path names in the shared coordinate table. |
| `centromere_mask`, `acrocentric_mask` | Reference mask inputs for the shared graph's reference assembly. |
| `chrom_parallel`, `sample_parallel` | Optional top-level overrides for the chromosome and sample worker limits of stage 03. |
| `te_parameters` | Algorithm settings. Copy this section from the example when defining a new run. Use `te_base_config` to supply these settings in a separate YAML. |

The workflow uses the sample IDs and coordinate paths from the current run. It keeps the original REF and nonref catalogue categories in the matrix. CHM13 calls for nonref catalogue entries are reported separately with their frequency evidence.

## Outputs

All paths below are relative to `output_dir`. Logs are in `logs/`, including `shared.log`, `te.log`, `te_compute.log`, and `matrix.log`. `regional_preprocess.json` records the shared and TE-specific input paths. `te_preprocess/` contains `dup.TE` and the two DUP masks. Those files can be empty when the run has no DUP candidates.

### Per-sample TE Results

| Output path | Contents |
| --- | --- |
| `te_compute/parent/<sample>/RM_TE_clean.bed` | Cleaned TE annotation on the sample assembly, one row per TE block. |
| `te_compute/parent/<sample>/nonref_candidate.bed` | Sample blocks that entered the nonref candidate set before cohort representative selection. Same BED format as the cleaned annotation. |
| `te_compute/parent/<sample>/ref_related_ids.tsv` | Links between sample TE groups and reference TE IDs, with overlapping sample and mapped coordinates. |
| `te_compute/parent/<sample>/anno.out_n` | Headered TSV with `ID` and `Value`. This is the sample's reference TE call table. The matrix exporter reads `Value`. |
| `te_compute/nonref/refined/<sample>/TE_status.refined.tsv.gz` | Headered gzip TSV with one call per nonref catalogue ID in the target sample. Key fields include `ID`, `target_sample`, `raw_value`, `pair_check`, `covered_union_bp`, `refined_value`, and `refined_reason`. The matrix exporter reads `refined_value`. |
| `te_compute/nonref/catalogue/nonref.representatives.bed` | Source-assembly blocks for the selected nonref representatives. The last column is the catalogue ID. |

The BED tables are tab-separated, without a header. The 12 columns are:

```text
contig  start  end  repeat_name  length  strand  class  family  divergence  annotation_ID  annotation_source  TE_ID
```

Coordinates use 0-based, half-open intervals on the contig named in column 1. A TE group can have several blocks. Use both the contig and the TE ID when grouping sample BED records. Common sources include `REF` (projected reference annotation), `SV_TE` (reannotated sample sequence), and `DUP_TE` (DUP annotation).

Nonref statuses use pairwise coverage evidence through `require_pair_full` in the example. For the source sample itself, the workflow checks whether every representative block is contained in that sample's actual graph path intervals from `al.can.pos.ori`. This produces `SOURCE_C_FULL` or `SOURCE_C_NOT_FULL` in `refined_reason`.

### Matrices and Frequency Tables

Final files are in `matrices/<cohort>/`:

| Filename | Contents |
| --- | --- |
| `<cohort>.reference.matrix.tsv.gz` | Reference TE calls. IDs have the form `REF::<chrom>::<reference_ID>`. |
| `<cohort>.nonreference.matrix.tsv.gz` | Nonref representative calls. IDs have the form `NONREF::<source_sample>::<source_contig>::<source_TE_ID>`. |
| `<cohort>.all_TE.matrix.tsv.gz` | Reference and nonref rows in one matrix. |
| `<cohort>.all_TE.AF.tsv.gz` | One frequency row per matrix TE ID. Columns are `ID`, `N_present`, `N_called`, and `AF`. |
| `reference.ID_mapping.tsv`, `nonreference.ID_mapping.tsv` | Links from exported matrix IDs to source IDs and contigs. |

Each compressed matrix is a TSV with a header. Column 1 is `ID`; the remaining columns are the target sample haplotypes in the run manifest. The exported state encoding is:

| Value | Meaning |
| --- | --- |
| `1` | TE presence call. |
| `-1` | Called negative. Upstream states `0` and `-1` both export as `-1`. |
| `.` | Missing or uncallable. Missing rows and reference state `-2` export as `.`. |

`N_present` counts `1`, while `N_called` counts `1` and `-1`. Thus `AF = N_present / N_called`. When no sample is callable, AF is `.`.

The separate `te_compute/nonref/frequency/nonref.frequency.with_CHM13.tsv.gz` table includes nonref frequency counts and the `CHM13_Value`, `CHM13_reason`, and `CHM13_PASS` evidence. CHM13 is assessed outside the cohort sample columns in this example.

A previous completed chr7 and chr10 example run produced calls for 20 target haplotypes across 2,969 reference TE rows and 60 nonref TE rows.
