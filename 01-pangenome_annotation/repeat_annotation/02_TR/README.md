# Annotation of Tandem Repeats

Starting from existing graph preprocessing outputs, this workflow locates and counts reference TR loci, identifies INS/Other candidates, recounts and filters calls across samples, and generates three copy-number (CN) matrices. `Snakefile` is the workflow entry point. `rules/` contains native scanning and candidate-processing rules. `scripts/` contains their scripts and shared modules; `scripts/legacy/` provides the original counting implementation, and `scripts/anchor_union_v3/` provides recounting batches and validation. Dependencies are listed in `environment.yaml`.

Inputs include the shared preprocessing directory, per-sample pairwise tables from the same graph, a sample panel, reference TRF annotations, reference FASTA and optional masks, an optional sample-mask JSON, chromosomes, a cohort label, and an output directory. The panel columns are `sample`, `genome`, `haplotype`, `role`, `fasta`, `mask`, and `legacy_sample`. Assemblies require FAI indexes and must retain the original coordinates used by the graph. Reference TRF annotations use a headered table with BED coordinates; restrict them to the target intervals before a regional test.

The small example configuration is `config/TR_exam.yaml`, corresponding to the prepared chr7/chr10 example in `test` with 20 nonreference haplotypes. The configuration description refers to absolute data paths on Nimbus. The example generates a sample panel from shared preprocessing and reads the reference TRF annotations supplied with the preprocessing example at `00_Pan-Preprocessing/examples/data/annotations/CHM13.trf.ALL.bed.gz`. Run:

```bash
cd /home/jmhan/project/APG/github/test
/home/jmhan/miniconda3/envs/com_decom/bin/snakemake \
  -s ../06_Pan-VNTR/pipeline_v2/Snakefile \
  --configfile ../06_Pan-VNTR/pipeline_v2/config/TR_exam.yaml --cores 40 --rerun-incomplete
```

Add `-n` to preview the DAG. Sample recounting batches are expanded after candidate generation completes. The three matrices, filtering records, and logs are written to `results/03_TR`, with intermediate files under `work/`. CHM13 projection backfilling for the TR_v3 release remains a separate step.

## Configuration fields

Copy `config/TR_exam.yaml` to your run directory and replace the following paths. Absolute input paths are recommended.

| Field | Description |
|---|---|
| `shared` | Shared preprocessing root. The workflow reads `preprocess/01_preproc/{seg_db,cor_name.bed,Wpath,spli_reg,conti_path}` and `graph_anchor/<chr>/`. |
| `pairwise` | Directional pairwise tables from the same preprocessing run and samples, with one `<sample>.tsv` per sample. Filenames use graph aliases. |
| `panel` | Optional headered sample TSV containing exactly one `role=reference` row. If omitted, the `build_input_panel` rule generates it. |
| `assembly_fasta_dir` | Required when generating the panel automatically. FASTAs are named `<assembly>.fa`, using the first column of `cor_name.bed`, and require FAI indexes. |
| `reference_trf` | Reference TRF table, plain text or `.gz`, with at least `#chr,start,end,CopyNumber,Motif`. Start/end use BED coordinates. |
| `reference_fasta` | Reference FASTA with an adjacent `.fai` index. |
| `reference_mask` | Optional reference-mask BED. Omit or set to `null` to generate an empty BED and disable reference masking. |
| `sample_masks` | Optional JSON structured as `{cohort: {sample_alias: [acro_BED, satellite_BED]}}`. Relative paths are resolved against the JSON directory. Omit or set to `null` to generate empty masks and disable sample-specific acrocentric and satellite masking. A supplied `reference_mask` still applies. |
| `chromosomes` | Chromosomes for this run, e.g. `[chr7, chr10]`. |
| `output` | Output directory for matrices and logs. |
| `cohort` | Cohort name; must match the top-level key in the mask JSON. |
| `batch_size` | Number of samples per recounting task; batches can run concurrently. |

In the panel, `sample` is the graph alias, `genome` is the genome name in the graph, `haplotype` is the graph haplotype identifier, and `role` is `reference` or `sample`. `fasta` and `mask` specify the assembly FASTA and sample-mask BED. `legacy_sample` provides filename compatibility with the original counter. Run using the Snakemake command above; add `-n` to preview, or reuse the same configuration with `--rerun-incomplete` to resume after interruption.

## Outputs and completed example

The completed small-example outputs are under `/home/jmhan/project/APG/github/test/results/03_TR`. Paths below are relative to the configured `output`.

| File | Contents |
|---|---|
| `REF.CN.tsv.gz` | CN matrix for reference TR seeds across samples; 1,149 rows in the small example. |
| `Other.CN.tsv.gz` | Matrix for Other candidates with reference positions; 34 example rows. |
| `INS.CN.tsv.gz` | Matrix grouped by insertion candidates; 39 example rows. |
| `{REF,Other,INS}.removed.tsv` | Overlap deduplication records: coordinate frame `frame`, removed locus `removed_TR`, retained locus `kept_TR`, and overlap length `overlap_bp`. |
| `work/{REF,Other,INS}/samples.tsv` | Per-sample index for each matrix class. `sample` is the alias, `calls` points to sample results, and `mask` and `graph` point to the sample-mask and graph-coverage BEDs. |
| `work/recount/logs/batches/` | INS and Other recounting batch logs. |

Inspect the completed outputs:

```bash
cd /home/jmhan/project/APG/github/test/results/03_TR
zcat REF.CN.tsv.gz | head -n 3
zcat Other.CN.tsv.gz | head -n 3
zcat INS.CN.tsv.gz | head -n 3
head -n 3 work/Other/HG00097_1.tsv
```

## CN matrix columns

| Column | Meaning |
|---|---|
| `TR_id` | Locus identifier joining the matrix to per-sample tables. REF IDs retain the original calling format. |
| `TR_type` | `REF`, `Other`, or `INS`. |
| `ref_chrom` | Reference chromosome or chromosome associated with an insertion. |
| `ref_start`, `ref_end` | Reference interval for REF/Other, using 0-based, half-open coordinates. Usually `.` for INS. Other retains the catalogue interval. |
| `INS_ids` | Original insertion IDs assigned to this INS locus. |
| `motif` | Representative repeat-unit sequence. |
| `motif_source_samples` | Samples contributing the motif; `.` when the source is not populated. |
| `anchor_source_sample` | Sample providing the localization anchors or source interval. |
| `source_start`, `source_end` | Representative interval on the source sample assembly, using 0-based, half-open coordinates. For INS, this interval can be compared with the per-sample table. |
| `CHM13_0` and subsequent sample columns | CN for each haplotype. `.` indicates no reportable value due to missing data, exceeded limits, masking, or insufficient graph coverage. `0` is a retained zero-copy call. |

Overlap filtering is applied separately to REF, Other, and INS. Catalogue loci can remain in the matrix even when all CN values are `.`. To count loci supported by samples, check whether at least one sample column has a positive CN.

## Per-sample results

| Class | Normalized result path | Example |
|---|---|---|
| REF | `work/imported_ref/<sample>.tsv` | `work/imported_ref/HG00097_1.tsv` |
| Other | `work/Other/<sample>.tsv` | `work/Other/HG00097_1.tsv` |
| INS | `work/INS/<sample>.tsv` | `work/INS/HG00097_1.tsv` |

Normalized tables are used to assemble the matrices; sample names appear in filenames. Original recounting results are under `work/recount/{INS,Other}/<cohort>/<chr>/<sample>.tsv`, e.g. `work/recount/INS/HPRC2/chr7/HG00097_1.tsv`. Separate CHM13 counts for Other are under `work/candidates/Other/<chr>/reference.tsv`.

| Normalized column | Meaning |
|---|---|
| `TR_id` | Locus identifier. |
| `status` | CN call status. Common values include `called`, `confirmed_absent`, and `iteration_window_exceeds_10kb`. |
| `CN` | Sample copy number or missing value `.`. |
| `contig` | Contig in the sample assembly. |
| `match_start`, `match_end` | Matched interval, using 0-based, half-open coordinates. Interpret together with `status` to identify valid TR calls. |
| `window_start`, `window_end` | Sample window used for localization and counting, represented in BED coordinates in the normalized table. `.` when unknown. |

Original recounting tables additionally record `unified_motif` (unified motif), `anchor_budget_bp` (localization search budget), `left_node/right_node` (graph anchors), `legacy_called_start/end` (1-based, closed intervals from the original counter), and `forward_CN/reverse_CN` (candidate counts in the two orientations). INS may also record `raw_CN` and `matched_source_TR_nodes`; Other records matched motifs in `called_motifs`.

To run without sample-mask JSON, omit `sample_masks` or set it to `null`. The workflow generates internal compatibility files at `output/work/unmasked_samples.json` and `unmasked_samples.bed`; no user-supplied files are needed. If an existing `panel` is supplied, matrix assembly still uses the BED files in its `mask` column.

`reference_mask` can also be omitted or set to `null`; the workflow generates `output/work/unmasked_reference.bed`. When both mask fields are `null`, these two masking steps are skipped while other filters remain unchanged.

Shared preprocessing uses `inputs.mask`. TR-specific `reference_mask` and `sample_masks` are independent filtering inputs and do not inherit that field automatically.
