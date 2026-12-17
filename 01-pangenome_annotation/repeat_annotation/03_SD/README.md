# Annotation of Segmental Duplications

Identify segmental duplications (SDs) across haplotypes and report sample calls, allele frequencies and reference coordinates.

## 1. Installation

Use the same `kkaab/com_decom` image as [graph preparation](../../graph_preparation/README.md#environment), [TE annotation](../01_TE/README.md#1-installation), and [TR annotation](../02_TR/README.md#1-installation). Skip the pull if you already have `com_decom.sif`.

Follow the [database instructions](../../graph_preparation/README.md#additional-databases-for-te-and-sd) to prepare Dfam/FamDB for RepeatMasker and `inter_seg_kmer.pkl` for SD similarity.

```bash
singularity pull com_decom.sif docker://kkaab/com_decom:latest
singularity shell --bind /path/to/Pangenome-GenomicDisorders:/work \
  --bind /path/to/data:/data \
  --bind /path/to/famdb:/opt/conda/envs/com_decom/share/RepeatMasker/Libraries/famdb \
  com_decom.sif

# Inside the container
source /opt/conda/etc/profile.d/conda.sh
conda activate com_decom
```

## 2. Configuration and run

Set `shared_output_dir` in [sd.config.yaml](sd.config.yaml) to the graph preparation directory containing `graph_preprocess.json` and `preprocess/raw_config.json`. Use a fresh `outdir` to recompute alignments after changing discovery settings.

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
| `max_job_threads` | `4` | Limit threads per job in nested workflows. |
| `discovery.similarity.enabled` | `true` | Compute similarity before discovery. Set to `false` to reuse existing similarity results. |
| `discovery.similarity.kmer_db_dir` | Inherited from `inputs.sd_kmer_db` | Optional directory containing `inter_seg_kmer.pkl`. |
| `mask` | Inherited from `inputs.mask` | Override with a reference BED or use `null` to disable SD masking. |

Global and local alignments use `-s 1000`. Hits with a shorter-to-longer aligned span ratio below 0.8 undergo one round of local realignment. The workflow rechecks selected candidates with RepeatMasker and TRF before applying the final mask.

## 4. Outputs

All paths below are relative to `<outdir>/final_results/`. The [example outputs](examples/output/) include the full chr7 and chr10 cohort tables and one [sample file](examples/output/samples/HG00097_hap1_SD.init). Use **both `A` and `B`** to identify a pair across files.

| File | Contents |
| --- | --- |
| `matrix/SD.with_AF.matrix` | CSV with one row per pair, one status per sample and the non-reference allele frequency (`AF`). |
| `matrix/SD.blocks.positions.tsv.gz` | Two rows per pair, one for each reference placement (`side` A or B). Requires a graph manifest. |
| `samples/<sample>_SD.init` | Tab-separated file with a header and 27 columns. Includes every matrix pair, even when no alignment was retained. |

### Pair status and AF

| Status | Meaning |
| --- | --- |
| `present` | The pair passes SD classification. |
| `absent` | The pair fails classification, or both anchors have full pairwise coverage without a detected SD. |
| `ambiguous` | Multiple evidence rows do not yield a passing candidate, or multiple independent loci pass. |
| `.` | Missing call or excluded by the reference mask. |

`AF = present / (present + absent + ambiguous)` across non-reference samples. A zero denominator gives `0`.

### Sample alignments

A pair can have multiple rows with the same `status`. To select retained alignments, keep rows with `identity != .`.

| Columns | Meaning |
| --- | --- |
| `A`, `B` | Original anchor IDs. The file lists `B` before `A`. |
| `ref_chr`, `ref_start`, `ref_end` and `que_chr`, `que_start`, `que_end` | The two aligned intervals within this sample. |
| `identity`, `matchindel` | Matching bases divided by matches plus mismatches, or by total alignment length, respectively. |
| `A_sim`, `B_sim` | Similarity of each sample endpoint to its original anchor. Scores remain available without a retained alignment. An explicitly unmapped end scores `0`. Missing evidence is `.`. |
| `status` | Final matrix call for the pair. Extra alignments outside the matrix have status `.`. |

### Reference blocks and breakpoints

`reference_status` gives the SD call in the first configured reference. `ref_mapping` describes how each anchor was placed.

| Column | Meaning |
| --- | --- |
| `ref_mapping` | `ORIGINAL` for direct coordinates, `FULL` or `PARTIAL` for graph projection, `NEAREST` for a breakpoint only, or `UNMAPPED`. |
| `ref_region` | Semicolon-separated, zero-based, half-open intervals. Partial mappings can include both aligned blocks and 1 bp breakpoints. |
| `projected_bp` | Unique source bases covered by the projection, or the union length of direct reference intervals. |
| `anchor_distance` | Distance in bp to the nearest anchor in sample coordinates. Signs indicate left (`-`), right (`+`) or both (`±`). Entries follow `ref_region` order. Aligned blocks use `.`. |
