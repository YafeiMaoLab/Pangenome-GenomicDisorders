# Tandem repeat annotation with internal anchors

This workflow uses [graph preparation](../../graph_preparation/README.md) outputs to identify tandem repeats (TRs) and estimate copy number (CN) across haplotypes.

## 1. Installation

Use the `kkaab/com_decom` image, as in [graph preparation](../../graph_preparation/README.md#environment).

```bash
docker pull kkaab/com_decom:latest
docker run --rm -it \
  -v /path/to/Pangenome-GenomicDisorders:/work \
  -v /path/to/data:/data \
  -w /work/01_pangenome_annotation/repeat_annotation/02_TR \
  kkaab/com_decom:latest bash

# Inside the container:
source /opt/conda/etc/profile.d/conda.sh
conda activate com_decom
```

Use container paths in the configuration. Alternatively, use Singularity with the same repository and data mounts.

## 2. Configuration and run

Edit [tr.config.yaml](tr.config.yaml) to set the completed preprocessing directory and output directory. Replace the paths below and retain the `tr_parameters` section from the configuration file:

```yaml
shared_output_dir: /path/to/graph_preparation_output
output_dir: results/03_TR
```

The workflow reads assembly FASTAs, reference TRF annotations and the optional reference mask from the [preprocessing inputs](../../graph_preparation/config.example.yaml) recorded in `graph_preprocess.json`. It derives the chromosomes, reference FASTA, sample panel and pairwise tables from the same run. Keep the original indexed FASTAs and TRF file accessible at their recorded paths.

Run the workflow from this directory with the environment active:

```bash
snakemake -s Snakefile --configfile tr.config.yaml --cores 40 --rerun-incomplete
```

## 3. Parameters

Edit `tr_parameters` in [tr.config.yaml](tr.config.yaml). Parameter names below are relative to this section; omitted settings use the listed defaults.

### 3.1. TR identification and CN counting

| Parameter | Default | Description |
| --- | --- | --- |
| `motif.min_motif_bp` | `2` | Minimum motif length in bp. |
| `motif.max_tr_bp` | `10000` | Candidate TR length must be below this limit; CN search windows may reach this limit, in bp. |
| `motif.max_edit_ratio` | `0.2` | Maximum normalized edit distance for motif matching during CN counting. |
| `motif.gap_tolerance` | `0.3` | Gap tolerance when merging repeat runs. |
| `trf` | See YAML | TRF scanning settings for candidate discovery and INS localization. |


### 3.2. Overlap and deduplication

Overlapping TR candidates can arise from TR loci with low motif-match proportions, discovery in different haplotypes, or differences in graph-based localization.

`overlap.min_fraction` (default `0.5`) defines overlap as intersection length / shorter interval length >50%.

Overlaps in any sample are recorded in `overlap_flag` and `overlap_group`. Deduplicate overlapping candidates when their CN profiles preserve sample ordering: higher CN in one profile must not become lower CN in the other. Exact values and ratios may differ; ties are allowed. Ignore missing calls. Both constant profiles are comparable, but a constant profile is not merged with a varying one. Include CN=1, and require the overlap threshold in every sample where both CNs are positive. Retain the candidate with the greater median matched length.

### 3.3. Parallelism and memory

`parallel` controls concurrent jobs, worker counts and batch size. `memory` sets Snakemake memory reservations in MB. Adjust these settings in [tr.config.yaml](tr.config.yaml); total CPU use is limited by `--cores`.

## 4. Outputs

Results are in `<output_dir>/final_results/`. See [example outputs](examples/output/), including the full CN matrix and one sample BED (`HG00097_hap1`). 

| File | Contents |
| --- | --- |
| `all_TR.CN.tsv.gz` | One row per retained TR, with reference placement and CN for each haplotype. |
| `sample_annotations/<sample>.bed` | Matched TR intervals with CN ≥ 2, including a separate reference BED. |

### TR IDs and reference status

Use `TR_id` to join the matrix and sample BEDs. IDs use `TR000001`, `TR000002`, etc., in matrix row order.

| Reference CN | `TR_type` |
| --- | --- |
| ≥2 | `REF` |
| <2 or `.` (missing) | `NONREF` |

### CN matrix

`all_TR.CN.tsv.gz` has a header, one row per TR and one CN column per haplotype, including the reference.

```text
TR_id  TR_type  ref_region  motif  representative_region  ref_mapping  projected_bp  anchor_distance  <haplotype columns...>  overlap_flag  overlap_group
```

| Column | Meaning |
| --- | --- |
| `TR_id` | Unified ID, e.g. `TR000001`; shared by the BED and anchor tables. |
| `TR_type` | `REF` when reference CN ≥ 2; otherwise `NONREF`, including missing reference CN. |
| `ref_region` | Reference interval(s), `chrom:start-end`, separated by `;`; `.` if unavailable. |
| `motif` | Repeat unit. |
| `representative_region` | Representative sample's matched interval: `sample\|contig:start-end`. |
| `ref_mapping` | `MATCH`: reference recount; `FULL` / `PARTIAL`: graph projection; `NEAREST`: nearest-anchor estimate; `UNMAPPED`: unavailable. |
| `projected_bp` | Sample bases covered by graph projection. |
| `anchor_distance` | Signed distance to the nearest shared node; negative for left, positive for right. |
| Haplotype columns | CN; `0` means no valid motif match after a completed search, `.` means unresolved. |
| `overlap_flag` | `flag;n/N`, e.g. `1;1/21`. `n` counts samples with a qualifying overlap; `N` includes the full panel and reference. Each sample counts once. |
| `overlap_group` | Unified group of overlapping TR IDs, e.g. `OG000001`; `.` if none. |

Retain a TR only if at least one sample, including the reference, has CN ≥ 2. Reference placement may be projected or estimated and does not determine CN. Unified IDs follow matrix row order and may change between runs.

### BED columns

Sample BEDs have 9 tab-separated columns, no header, and 0-based, half-open coordinates:

```text
contig  start  end  motif  length_bp  CN  TR_type  overlap_group  TR_id
```

The first three columns give the sample interval. `TR_id` links to the matrix. File names use preprocessing names, e.g. `HG00097_hap1.bed` for matrix column `HG00097_1`.

### Overlap groups

Link TR IDs when their same-contig intervals overlap above `overlap.min_fraction` in any sample BED. Combine links across samples, including transitive links: A–B and B–C give one group. A TR has at most one group ID. BED and anchor rows show it only where that sample has a qualifying overlap.

Overlap may reflect complex/mixed motifs, redundant candidates from different source haplotypes, or different graph anchors and counting intervals. It does not by itself establish a mapping error. Labels do not remove records or change CN.