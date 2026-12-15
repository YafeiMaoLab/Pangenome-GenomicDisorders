# Annotation of Transposable Elements

This workflow annotates reference and nonreference transposable elements (TEs) across haplotypes using shared pangenome preprocessing outputs, and generates TE presence/absence matrices and allele frequencies.

## 1. Installation

Use the `kkaab/com_decom` image, as in [graph preparation](../../graph_preparation/README.md#environment).

```bash
docker pull kkaab/com_decom:latest
docker run --rm -it \
  -v /path/to/Pangenome-GenomicDisorders:/work \
  -v /path/to/famdb:/opt/conda/envs/com_decom/share/RepeatMasker/Libraries/famdb \
  -w /work/01_pangenome_annotation/repeat_annotation/01_TE \
  kkaab/com_decom:latest bash

# Inside the container:
source /opt/conda/etc/profile.d/conda.sh
conda activate com_decom
```

Prepare the RepeatMasker Dfam/FamDB database following [the database instructions](../../graph_preparation/README.md#additional-databases-for-te-and-sd). Alternatively, use Singularity with the same repository and database mounts.

## 2. Configuration and run

Edit [te.config.yaml](te.config.yaml) to set the completed preprocessing directory and output directory. Replace the input paths below and retain the `te_parameters` section from the configuration file:

```yaml
shared_output_dir: /path/to/shared_results
output_dir: results/02_TE
# mask: /path/to/reference_mask.bed
```


Assembly FASTAs, reference RepeatMasker annotations, and reference TRF annotations are configured under `inputs` in [the preprocessing YAML](../../graph_preparation/config.example.yaml) and read automatically from `graph_preprocess.json`. The preprocessing mask is inherited unless `mask` is set in the TE configuration.

Run the workflow from this directory with the environment active:

```bash
snakemake -s Snakefile --configfile te.config.yaml --cores 8 --rerun-incomplete
```

## 3. Parameters

The `te_parameters` section in [te.config.yaml](te.config.yaml) contains:

```yaml
te_parameters:
  cores: 8
  thresholds:
    min_score: 0.8
    min_length_ratio: 0.8
    nonref_min_overlap_bp: 5
    nonref_min_coverage: 0.10
  gene_path_parallel:
    chrom_parallel: 1
    sample_parallel: 16
  nonref:
    refine_policy: require_pair_full
    feature_threads: 2
```

Parameter names below are relative to `te_parameters`:

| Parameter | Description |
| --- | --- |
| `cores` | Number of workers used by internal TE processing commands |
| `gene_path_parallel.chrom_parallel` | Number of chromosomes processed concurrently during path analysis |
| `gene_path_parallel.sample_parallel` | Number of sample jobs run concurrently during path analysis |
| `nonref.refine_policy` | `require_pair_full` retains sample-derived TE calls with complete pairwise coverage; otherwise the call is missing (`.`) |
| `nonref.feature_threads` | Number of threads used by each sample-anchor comparison task |

### TE thresholds

<table>
  <thead>
    <tr>
      <th><code>te_parameters.thresholds</code></th>
      <th>Default condition</th>
      <th>Purpose</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td><code>min_score</code></td>
      <td>Length-weighted sequence similarity score ≥ 0.8</td>
      <td rowspan="2">Call the TE present (<code>1</code>) when both conditions pass. Otherwise, compare TE annotations.</td>
    </tr>
    <tr>
      <td><code>min_length_ratio</code></td>
      <td>Shorter length ÷ longer length ≥ 0.8, comparing the source TE and its mapped region</td>
    </tr>
    <tr>
      <td><code>nonref_min_overlap_bp</code></td>
      <td>Overlap with the candidate TE ≥ 5 bp</td>
      <td rowspan="2">Exclude a candidate if one reference TE or one previously catalogued sample TE meets both conditions.</td>
    </tr>
    <tr>
      <td><code>nonref_min_coverage</code></td>
      <td>Overlap ÷ candidate TE length ≥ 10%</td>
    </tr>
  </tbody>
</table>

Count overlapping bases only once and exclude gaps between candidate TE fragments.

## 4. Outputs

Results are in `<output_dir>/final_results/`. The prefix `*` is the preprocessing directory name. See [example outputs](examples/output/).

| File | Contents |
| --- | --- |
| `*.all_TE.matrix.tsv.gz` | One row per TE ID and one column per population haplotype. Calls are `1` (present), `-1` (absent), or `.` (uncallable). |
| `*.all_TE.AF.tsv.gz` | Allele frequency per TE. `AF = N_present / N_called`, excluding `.` calls. |
| `*.all_TE.annotations.tsv` | One row per source TE fragment, with coordinates, repeat annotation, and reference status. |
| `sample_annotations/<sample>.bed` | TE fragments on each assembly, including the reference, with matrix IDs in the last column. |

### TE IDs and reference status

Use `ID` to join the three tables. The ID prefix and `annotation_type` record where the anchor was first identified.

| Origin | ID format |
| --- | --- |
| Reference assembly (`REF`) | `REF::<chrom>::<reference_ID>` |
| Sample haplotype (`SAMPLE`) | `SAMPLE::<source_sample>::<source_contig>::<source_TE_ID>` |


| Reference call | `reference_status` |
| --- | --- |
| `1` (present) | `REF` |
| `-1` (absent) | `NONREF` |
| `.` (missing) | `UNKNOWN` |

### Annotation table

`*.all_TE.annotations.tsv` has 15 columns and one row per source TE fragment.
`ID` is the matrix TE ID. `fragment_ID` starts at 1 within each ID in source BED order. Fragments of the same TE copy share an ID. The pair (`ID`, `fragment_ID`) identifies one fragment.

```text
ID  fragment_ID  contig  start  end  repeat_name  length  strand  class  family  reference_status  ref_mapping  ref_region  projected_bp  anchor_distance
```

| Column | Meaning |
| --- | --- |
| `contig`, `start`, `end` | Fragment coordinates on the source assembly. |
| `repeat_name`, `length`, `strand`, `class`, `family` | Source annotation and fragment length in bp. |
| `reference_status` | Presence in the reference according to the matrix call above. |
| `ref_mapping` | `ORIGINAL` for a reference fragment, `FULL` or `PARTIAL` for graph coverage, `NEAREST` for an estimated position, `UNMAPPED` if no anchor exists. |
| `ref_region` | `chrom:start-end`. A nearest anchor marks a 1 bp boundary. Missing positions use `.`. |
| `projected_bp` | Source bases covered, excluding bridged gaps. Original fragments use their full length. Estimated and unmapped fragments use 0. |
| `anchor_distance` | Distance in bp on the source contig for `NEAREST` only. `-` means left, `+` right, `±` both sides at the same position. Otherwise `.`. |

Within a TE fragment, merge collinear segments on the same reference chromosome and strand only if both source and reference gaps are <50 bp.
Use the nearest shared graph node only for zero coverage. Multiple regions and their distances are listed in matching order, separated by `;`.

Projection does not affect matrix calls. See `*.all_TE.annotations.full.tsv` for source fields, path orientation and gap details.
The reference skips pairwise coverage filtering and is excluded from the population matrix and AF.

For older exports, replace the `NONREF::` prefix with `SAMPLE::` before matching IDs.

### BED columns

Sample BEDs have 13 tab-separated columns, no header, and 0-based, half-open coordinates.

```text
contig  start  end  repeat_name  length  strand  class  family  divergence  annotation_ID  annotation_source  TE_ID  matrix_ID
```

The reference BED has 11 columns, with the local TE ID in column 10 and `matrix_ID` in column 11.
Fragments with the same contig and local TE ID share their labels.

| Last column | Meaning |
| --- | --- |
| `ID` | This TE links directly to the matrix ID. |
| `ID:AMBIGUOUS` | Overlaps an existing record, but the corresponding matrix TE is uncertain. |
| `ID:UNDETERMINED` | No corresponding path mapping is available in the graph. |
| `.` | No matrix ID was assigned. |

For multiple IDs, split on `;` and remove each status suffix before lookup. Suffixes do not change matrix calls or AF.

For projected fragments, `annotation_source` identifies the donor and whether the region already had an annotation.

| Donor | No overlap | Existing annotation overlaps |
| --- | --- | --- |
| Reference | `REF_TRANSFER` | `REF_OVERLAP` |
| Sample | `SAMPLE_TRANSFER` | `SAMPLE_OVERLAP` |

`REF`, `SV_TE`, and `DUP_TE` retain their original annotation labels. A `.` strand means the path direction is uncertain.

Use the [relationship viewer](tools/relationship_viewer/README.md) to inspect fragments and calls across samples.
