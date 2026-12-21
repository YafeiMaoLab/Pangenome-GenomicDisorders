# Annotation of Segmental Duplications

Identify segmental duplications (SDs) across haplotypes and report sample calls, allele frequencies and reference coordinates.

## 1. Installation

Use the `kkaab/com_decom:v1.0.5` image, as in [graph preparation](../../graph_preparation/README.md#environment).

```bash
docker pull kkaab/com_decom:v1.0.5
docker run --rm -it \
  -v /path/to/Pangenome-GenomicDisorders:/work \
  -v /path/to/famdb:/opt/conda/envs/com_decom/share/RepeatMasker/Libraries/famdb \
  -w /work/01_pangenome_annotation/repeat_annotation/03_SD \
  kkaab/com_decom:v1.0.5
```

Follow the [database instructions](../../graph_preparation/README.md#additional-databases-for-te-and-sd) to prepare Dfam/FamDB for RepeatMasker and [`inter_seg_kmer.pkl`](https://synplotter.sjtu.edu.cn/complex_regions/data/inter_seg_kmer.pkl) for SD similarity. 

## 2. Configuration and run


```bash
cd /work/01_pangenome_annotation/repeat_annotation/03_SD
snakemake -s Snakefile --configfile sd.config.yaml --cores 8 --rerun-incomplete
```

## 3. Parameters

| Setting | Example or default | Purpose |
| --- | --- | --- |
| `shared_output_dir` | Completed graph preparation run | Reuse the upstream results and saved input paths. |
| `outdir` | `results/03_SD` | Write intermediate and final results here. |
| `parameters.window_size` | `1000` | Reference window length in bp. |
| `parameters.window_step` | `500` | Distance between window starts in bp. |
| `parameters.overlap_flag_min_fraction` | `0.5` | Minimum overlap fraction for each end of an SD pair. Used only for overlap labels. |
| `max_job_threads` | `4` | Limit threads per job in nested workflows. |
| `discovery.similarity.enabled` | `true` | Compute similarity before discovery. Set to `false` to reuse existing similarity results. |
| `discovery.similarity.kmer_db_dir` | Inherited from `inputs.sd_kmer_db` | Optional directory containing `inter_seg_kmer.pkl`. |
| `mask` | Inherited from `inputs.mask` | Override with a reference BED or use `null` to disable SD masking. |

### Intermediate files

Set `keep_core_intermediates: true` at the top level of the YAML to retain per-haplotype anchor pairs and the overlap group mapping under `core_intermediates/`. The default is `false`. 

## 4. Outputs

The [example outputs](examples/output/) use the [examples24](../../graph_preparation/examples24/).

All paths below are relative to `<outdir>/final_results/`. 

| File | Contents |
| --- | --- |
| `matrix/SD.with_AF.matrix` | CSV with one row per SD pair, per-sample calls and allele frequency (`AF`). |
| `matrix/SD.blocks.positions.tsv.gz` | Two rows per pair, one for each reference placement (`side` A or B). |
| `samples/<sample>_SD.init` | Tab-separated file with a header and 25 columns. Includes every matrix pair. |

### Pair status and AF

| Status | Meaning |
| --- | --- |
| `present` | The SD pair is present in this sample. |
| `absent` | The SD pair is absent in this sample. |
| `ambiguous` | The evidence is inconclusive or supports multiple possible loci in this sample. |
| `.` | The SD pair is uncallable in this sample due to missing or incomplete pairwise alignments. |

For each SD pair, `AF = present / (present + absent + ambiguous)`. Counts exclude the reference genome and missing calls (`.`). 

### Per-sample SD results

Each `final_results/samples/<sample>_SD.init` file reports the sample’s status for every SD pair in the matrix. Each retained alignment occupies one row. All rows for a pair share the same `status`.

Pairs without a retained alignment keep their anchor IDs and available similarity scores. Their alignment coordinates and `identity` are `.`.

| Position | Columns | Meaning |
| --- | --- | --- |
| 1–3 | `ref_chr`, `ref_start`, `ref_end` | Contig, start and end of the first SD mate (alignment target). |
| 4–6 | `que_chr`, `que_start`, `que_end` | Contig, start and end of the second SD mate (alignment query). |
| 7–8 | `match_base`, `mismatch_base` | Matching and mismatching bases. |
| 9 | `orient` | Relative orientation of the two intervals (`+` or `-`). |
| 10 | `identity` | Matches divided by matches plus mismatches. |
| 11 | `align_len` | Alignment length including gaps (bp). |
| 12 | `matchindel` | Matches divided by total alignment length. |
| 13 | `SAT_cov` | Fraction of satellite repeats. |
| 14 | `TR_len` | Repeat-covered bases in the query interval (bp). |
| 15–16 | `align_ref`, `align_query` | Candidate regions mapped from anchors A and B, respectively. Columns 1–6 give the final aligned SD intervals. |
| 17–18 | `align_reflen`, `align_quelen` | Aligned spans on each end in bp (`end - start`). |
| 19–20 | `B`, `A` | Original anchor IDs used to join the matrix. |
| 21–22 | `A_sim`, `B_sim` | Similarity to each original anchor. An unmapped end scores `0`. Missing evidence is `.`. |
| 23 | `status` | Matrix call for the pair, or `.` for extra alignments outside the matrix. |
| 24–25 | `overlap_flag`, `overlap_group` | Sample overlap indicator and group ID. See [Overlap groups](#overlap-groups). |

### Overlap groups

Two different SD pairs in the same haplotype are linked when both corresponding ends overlap by more than `parameters.overlap_flag_min_fraction` of the shorter interval at that end. Swapped ends are allowed. At the default threshold, exactly 50% overlap at either end does not qualify.

| Field | Sample file | Matrix |
| --- | --- | --- |
| `overlap_flag` | `1` if this pair overlaps another pair in this sample, otherwise `0`. | `flag;n/N` counts samples with a link once each, including the reference. |
| `overlap_group` | Cohort group ID only where the pair has a local link, otherwise `.`. | Shared group ID such as `OG000001`, or `.` for unlinked pairs. |

### Reference blocks and breakpoints

A **sample-derived SD** was discovered in a sample and may also be present in the reference. A **non-reference SD** has `reference_status = absent` in the first configured reference. `ref_mapping` describes how each anchor was placed.

| Column | Meaning |
| --- | --- |
| `ref_mapping` | `ORIGINAL` for direct coordinates, `FULL` or `PARTIAL` for graph projection, `NEAREST` for a breakpoint only, or `UNMAPPED`. |
| `ref_region` | Semicolon-separated, zero-based, half-open intervals. Partial mappings can include both aligned blocks and 1 bp breakpoints. |
| `projected_bp` | Unique source bases covered by the projection, or the union length of direct reference intervals. |
| `anchor_distance` | Distance in bp to the nearest anchor in sample coordinates. Signs indicate left (`-`), right (`+`) or both (`±`). Entries follow `ref_region` order. Aligned blocks use `.`. |
