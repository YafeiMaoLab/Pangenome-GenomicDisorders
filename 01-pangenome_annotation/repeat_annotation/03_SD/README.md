# Pan-SD pipeline v2

Pan-SD identifies segmental duplication (SD) pairs and reports their status across a cohort of assemblies or haplotypes. The workflow can run SD discovery from prepared graph inputs or use an existing discovery run. It then classifies the evidence, completes the pair-by-sample matrix using directional pairwise mappings, refines eligible candidates, applies region masks, and exports the final calls and coordinates.

## Automatic shared preprocessing

Set `shared_preprocess_config` in [sd.config.json](sd.config.json) to the shared preprocessing YAML:

```json
{
  "shared_preprocess_config": "../../graph_preparation/config.example.yaml",
  "parameters": {"window_size": 1000, "window_step": 500}
}
```

Relative `shared_preprocess_config` paths are resolved from this SD code directory.
Keep the other SD settings, including assemblies, annotation databases, and masks.
The SD sample list must match the upstream sample table. Run from this directory:

```bash
gzip -dk ../../graph_preparation/examples/data/graph.gfa.gz
snakemake -s Snakefile --configfile sd.config.json --cores 8 --rerun-incomplete
```

`workflow/shared_config_preprocess.smk` invokes `graph_preparation/Snakefile all`,
then exposes the graph products in the SD work directory. SD generates its own windows
before similarity and discovery. No existing shared results or manual OK file is required.
The path mapping, sample list, reference lengths, and VCF paths are obtained automatically.

The older `shared_preprocess` regional-input adapter and completed-input reuse remain
available; do not combine them with `shared_preprocess_config`.

## Run the HPRC2 example

The [test/sd.config.json](../../test/sd.config.json) example uses CHM13 and 20 HPRC2 haplotypes across the **chr7 and chr10 test regions**. Its project paths are relative to the test directory. The configured tools, k-mer database, and region masks are external dependencies. Run it from the repository's `test/` directory on the configured machine.

~~~bash
cd ~/project/APG/github/test
conda activate com_decom

~/miniconda3/bin/snakemake \
  -s ../05_Pan-SD_RUN/pipeline_v2/Snakefile \
  --configfile sd.config.json \
  --cores 200 --rerun-incomplete
~~~

Add `--dry-run` to inspect the schedule. `--cores 200` sets the total scheduling budget. Use `--cores all` to use all CPU cores available to Snakemake. `max_job_threads: 1` in the supplied config sets the per-rule thread cap for the computational jobs in the nested workflows. A run through this copy can reschedule `similarity` because Snakemake tracks the path to its workflow file.

[environment.yaml](environment.yaml) lists the software dependencies. For another installation, set `tool_bin`, `python`, and `snakemake` to the local tool paths. Use a Snakemake version that supports `--max-threads` when using `max_job_threads`. Discovery and similarity also require the external databases and graph inputs referenced by the config. For a separate run, choose a new `outdir`, set `run` to `<outdir>/discovery` when discovery is enabled, and give similarity a separate writable `discovery.config.candi_dir` if you plan to recompute it.

## Inputs and reuse of shared preprocessing

The example **reuses outputs of [00_Pan-Preprocessing](../../00_Pan-Preprocessing/README.md)**. It runs SD-specific similarity and discovery when Snakemake schedules them.

Paths in the table are relative to the repository root.

| Input | Config key | Example and format |
| --- | --- | --- |
| Cohort and reference | `samples`, `reference_samples` | Sample identifiers such as `CHM13` and `HG00097_hap1`. The reference identifiers must also occur in `samples`. |
| Discovery sample list | `discovery.config.sample_list` | `test/results/01_SD_example_inputs/discovery.samples.tsv`. A headerless, three-column TSV with individual ID, sample or haplotype ID, and role. Examples are `CHM13<TAB>CHM13<TAB>reference` and `HG00097<TAB>HG00097_hap1<TAB>.`. |
| Assembly sequences | `fasta_dir`, `discovery.config.data_dir` | The indexed FASTAs in `test/results/01_SD_example_inputs/FA/` link to the regional sample sequences in `00_Pan-Preprocessing/examples/data/fasta/`. For discovery, `<data_dir>/FA` must point to the same assemblies. |
| Shared graph products | `discovery.config.candi_dir`, `discovery.config.graph_anchor` | `test/results/01_SD/sd_work/` exposes shared outputs under `01_preproc/` and anchor BEDs under `graph_anchor/`. The shared inputs include `Wpath`, `seg_db`, `spli_reg`, `conti_path`, and per-chromosome `geno.vcf`, `reg.vcf`, `reg.vcfcor`, and `headern`. |
| Source graph and variants | `discovery.config.gfa`, `discovery.config.vcf`, `discovery.config.chromosomes` | The regional `00_Pan-Preprocessing/examples/data/graph.gfa` and the shared regional `preprocess/01_preproc/vcf/input.vcf.gz`. This example selects `chr7` and `chr10`. |
| Sample name mapping | `cor_name_files` | `test/results/hprc2_chr7_chr10_haplotypes20/preprocess/01_preproc/cor_name.bed`. The first two tab-separated fields map a display sample name to a workflow key, for example `HG00097_hap1<TAB>HG00097_1`. |
| Directional pairwise mappings | `pair_roots` | `test/results/hprc2_chr7_chr10_haplotypes20/pairwise/region_pairs_by_sample/`. Each `<source_key>.tsv` describes mappings from its source sample to target samples. Keep source and target in their original order. |
| Repeat and region annotations | `discovery.config.RM`, `TRF`, `cen`, `acro`, `satellite_bed`; `region_root` | RepeatMasker and tandem-repeat annotations plus the configured satellite and acrocentric annotations. Final filtering uses per-sample `A.acrocentric_nodes.bed`, `B.chrY_pair_regions.bed`, and `C.graph_anchor.bed` under `<region_root>/<region_cohort or cohort>/results/samples/<sample_key>/`. |
| Similarity code and database | `discovery.similarity.script_dir`, `discovery.similarity.kmer_db_dir` | The external `complex_decom` code and the directory containing `inter_seg_kmer.pkl`. Required when similarity is enabled. |

The directional pairwise TSV uses `sample_A`, `region_A`, `sample_B`, and `region_B` for the source and target sample keys and region IDs. `A_chr`, `A_start`, `A_end`, `B_chr`, `B_start`, and `B_end` give the corresponding contig and interval for each end. These source/target fields describe a directional input mapping. The `A` and `B` columns in the final matrix identify the two anchors of an SD pair.

For a new dataset, use the upstream default `all` target to build the prepared inputs, then update the paths in a copy of `sd.config.json`. To reuse an existing discovery run instead, set `discovery.enabled` to `false` and point `run` to that run. It must supply `04_STA/<sample>/ALL.SD.init`, `ALL.SD.filt`, and `header` for each sample. Keep the original REF, ITER, and DUP mapping and alignment files when reusing a run so refinement and region checks can use that evidence.

## Main outputs and example results

The example was written to [test/results/01_SD](../../test/results/01_SD/). Its completed matrix has **104 SD pairs and 21 sample columns**. All five tables below are comma-separated, including the two files named `.matrix`.

| Output under `outdir` | Example | Row represents |
| --- | --- | --- |
| `matrix/SD.matrix` | [SD.matrix](../../test/results/01_SD/matrix/SD.matrix) | One SD pair with a status for every sample. |
| `matrix/SD.with_AF.matrix` | [SD.with_AF.matrix](../../test/results/01_SD/matrix/SD.with_AF.matrix) | The same pair and statuses, with cohort AF. |
| `matrix/status_counts.csv` | [status_counts.csv](../../test/results/01_SD/matrix/status_counts.csv) | One sample with counts of pairs in each final status. |
| `matrix/pair_status_counts.csv` | [pair_status_counts.csv](../../test/results/01_SD/matrix/pair_status_counts.csv) | One SD pair with counts of samples in each final status. Reference samples are included in these counts. |
| `samples/<sample>/PASS.coordinates.csv` | [HG00097_hap1 coordinates](../../test/results/01_SD/samples/HG00097_hap1/PASS.coordinates.csv) | One retained candidate coordinate pair for a sample whose final pair status is `PASS`. |

The workflow also writes [matrix/summary.json](../../test/results/01_SD/matrix/summary.json). Its fields are `pairs` (number of matrix rows), `samples` (ordered sample columns), `reference_samples` (samples excluded from AF), `AF` (formula), and `zero_denominator_AF` (fallback value). Stage logs are in `logs/`.

### Example output rows

The following excerpts come from the completed chr7 and chr10 test run. The matrix excerpt shows only three of the sample columns for readability.

**Cohort matrix with AF**

~~~csv
A,B,CHM13,HG00097_hap1,HG00097_hap2,AF
CHM13#0#chr10:1218255-1220496,CHM13#0#chr10:1243865-1246095,PASS,PASS,PASS,0.7
~~~

**Sample PASS coordinates**

~~~csv
A,B,sample,A_chr,A_start,A_end,B_chr,B_start,B_end,candidate_passing
CHM13#0#chr10:339377-340403,CHM13#0#chr10:340517-341690,HG00097_hap1,HG00097#1#CM094066.1,343845,344827,HG00097#1#CM094066.1,344942,345952,1
~~~

**Final merged SD evidence for one sample. The first line is from the separate header file**

~~~tsv
ref_chr	ref_start	ref_end	que_chr	que_start	que_end	match_base	mismatch_base	orient	identity	align_len	matchindel	id	SAT_cov	TR_len	len	refsou	quesou	reflenratio	quelenratio	B	A	A_sim	B_sim	pair_frequency	id2
HG00097#1#CM094066.1	1252672	1254859	HG00097#1#CM094066.1	1267470	1269653	2079	96	-	0.955862068965517	2197	0.946290395994538	18	0	0	2183	HG00097#1#CM094066.1:1267469-1270650	HG00097#1#CM094066.1:1252672-1254859	0.686262181703867	1	CHM13#0#chr10:1258712-1261884	CHM13#0#chr10:1243915-1246102	1	0.996857322438718	1	18
~~~

### Matrix and count columns

| Column | Meaning |
| --- | --- |
| `A`, `B` | The two SD anchor IDs. In the example each is written as `assembly#haplotype#contig:start-end`. |
| Each named sample column | Final status of this SD pair in the named sample or haplotype. |
| `AF` | Non-reference `PASS / (PASS + FAIL + MERGED + DUP)`. The calculation skips `.` and `REGION_EXCLUDED` and reports `0` when the denominator is zero. For example, 14 non-reference PASS calls out of 20 eligible samples give `0.7`. |
| `sample` | Sample identifier in `status_counts.csv`. |
| `PASS`, `FAIL`, `MERGED`, `DUP`, `.`, `REGION_EXCLUDED` | Number of entries with that status. The entries are pairs in `status_counts.csv` and samples in `pair_status_counts.csv`. |

| Status | Meaning |
| --- | --- |
| `PASS` | At least one selected candidate satisfies the SD classifier and the final status is a passing call. |
| `FAIL` | The available evidence does not meet the passing criteria. |
| `MERGED` | Multiple evidence rows are present, but no selected candidate passes classification. |
| `DUP` | The classifier finds independent passing loci for the pair. |
| `.` | No status call is available for the pair in that sample. |
| `REGION_EXCLUDED` | All available SD candidates or, for a pair without SD rows, all available mappings failed the final region-mask checks. |

### PASS coordinate columns

| Column | Meaning |
| --- | --- |
| `A`, `B` | The SD anchor IDs used to join to the matrix. Match both together. |
| `sample` | Sample or haplotype in which these candidate coordinates were measured. |
| `A_chr`, `A_start`, `A_end` | Sample contig and interval boundaries for the candidate's A end. |
| `B_chr`, `B_start`, `B_end` | Sample contig and interval boundaries for the candidate's B end. |
| `candidate_passing` | `1` if this individual candidate passed the classifier, `0` otherwise. A `PASS` pair can retain multiple candidates, each with its own flag. |

Candidate coordinates use half-open interval arithmetic and describe the span of each candidate end on the sample assembly. A span can include internal gaps between evidence fragments.

### Per-sample SD outputs

Each sample has its own directory at `<outdir>/samples/<sample>/`. The [HG00097_hap1 example directory](../../test/results/01_SD/samples/HG00097_hap1/) contains the following files.

| File | Contents |
| --- | --- |
| [ALL.SD.init](../../test/results/01_SD/samples/HG00097_hap1/ALL.SD.init) | Final retained SD evidence after refinement and region filtering. This is a headerless, 26-column TSV, with one row per retained evidence record. It can include evidence for pairs with statuses other than `PASS`. |
| [header](../../test/results/01_SD/samples/HG00097_hap1/header) | One tab-separated line giving the 26 column names for the SD evidence TSVs. |
| [ALL.SD.refined.init](../../test/results/01_SD/samples/HG00097_hap1/ALL.SD.refined.init) | Refined SD evidence before final region filtering. It uses the same TSV schema. |
| [completed.csv](../../test/results/01_SD/samples/HG00097_hap1/completed.csv) | One final status row for every matrix pair in this sample, with evidence, backfill, refinement, and region-filter fields. |
| [PASS.coordinates.csv](../../test/results/01_SD/samples/HG00097_hap1/PASS.coordinates.csv) | Sample-assembly coordinates for retained candidates of final `PASS` pairs. See the coordinate columns above. |
| [candidate_region_audit.jsonl.gz](../../test/results/01_SD/samples/HG00097_hap1/candidate_region_audit.jsonl.gz) | One JSON record per candidate assessed for region filtering, with both end checks, the keep decision, and any exclusion reasons. |
| [complete.json](../../test/results/01_SD/samples/HG00097_hap1/complete.json) | Sample completion flag, number of recovered pairs, count of retained SD rows, and counts by final status. |

In `completed.csv`, `A` and `B` identify the pair and `status` gives its final call. `n_rows` is the original evidence row count. `original_A_len` and `original_B_len` are the anchor lengths. `merged_sample_A_len` and `merged_sample_B_len` are the union-covered sample lengths reported for an original `MERGED` call. `record_origin` distinguishes original and backfilled calls, and `fill_A_check` and `fill_B_check` record the corresponding backfill checks. `region_original_status` is the call immediately before region filtering. `region_assessment` and `region_reason` record the filter decision and reason, `region_SD_rows` counts retained evidence rows, and `refine_recovered_pair` flags pairs recovered by refinement.

Shared preprocessing uses `inputs.mask`. SD-specific mask settings remain separate; configure them in the SD workflow as needed.

## SD window generation

SD generates its own reference windows before similarity and discovery using
[generate_windows.py](workflow/scripts/generate_windows.py) and
[reference_windows.smk](workflow/reference_windows.smk). Configure independently of bubble:

```json
{
  "reference_lengths": "/path/to/shared/preprocess/01_preproc/reference.lengths.tsv",
  "parameters": {"window_size": 1000, "window_step": 500}
}
```

When `shared_preprocess_config` or `shared_preprocess` runs upstream preprocessing automatically, the length file is
located automatically. For reused shared inputs, set `reference_lengths` explicitly.
Windows are written under the SD-specific `discovery.config.candi_dir/01_preproc/`
as `cor_window.bed` and `spli_win/<chrom>_cor_window.bed`. Use a separate writable
SD work directory, not the shared preprocessing root. The original bedtools
window generation and start+1 coordinate convention are unchanged.
