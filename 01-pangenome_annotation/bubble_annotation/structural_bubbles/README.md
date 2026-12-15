# Annotation of Structurally Complex Bubbles

This workflow identifies and annotates structurally complex bubbles in pangenome graphs, using shared preprocessing outputs to refine candidate regions, construct homologous blocks, and calculate structural complexity indices.


## 1. Installation

Use the `kkaab/com_decom` image, as in [graph preparation](../../graph_preparation/README.md#environment).

```bash
docker pull kkaab/com_decom:latest
docker run --rm -it \
  -v /path/to/Pangenome-GenomicDisorders:/work \
  -w /work/01-pangenome_annotation/bubble_annotation/structural_bubbles \
  kkaab/com_decom:latest bash

# Inside the container:
source /opt/conda/etc/profile.d/conda.sh
conda activate com_decom
```

Alternatively, use Singularity.

## 2. Configuration and run

Edit [bub.config.yaml](bub.config.yaml) to set the preprocessing configuration, output directory, and window parameters:

```yaml
shared_preprocess_config: ../../graph_preparation/config.example.yaml
output_dir: results/00_bub
parameters:
  window_size: 1000
  window_step: 500
```

Run the workflow:

```bash
snakemake -s Snakefile --configfile bub.config.yaml --cores 8 --rerun-incomplete
```

This command runs preprocessing as needed, window generation, and downstream bubble annotation together.

To reuse completed preprocessing results, replace this line in `bub.config.yaml`:

```yaml
shared_preprocess_config: ../../graph_preparation/config.example.yaml
```

with the preprocessing output directory:

```yaml
shared_preprocess: /path/to/shared_results
```


## 3. Parameters

```yaml
parameters:
  window_size: 1000
  window_step: 500
  low_support: 0.01
  high_support: 0.05
  path_merge: 1000
  block_size: 1000
  block_algorithm: chain
  max_chain_span: 250
  bubble_refine_c: 1
  high_frequency_p: 1
threads:
  paths: 1
  filter: 1
  downstream: 1
  refine: 1
  blocks: 1
```

| Parameter | Description |
| --- | --- |
| `window_size` | Length of each reference window in bp; default: 1,000 |
| `window_step` | Distance between consecutive window starts in bp; default: 500 |
| `low_support` | Sample support ratio used for L-edge filtering and fragment splitting in both the main and refine branches; default: 0.01 |
| `high_support` | Sample support ratio used for path-extension filtering and homologous block construction; default: 0.05 |
| `path_merge` | Controls path clustering and the allowed continuous unmatched length in bp; default: 1,000 |
| `block_size` | Block-construction size parameter in bp; default: 1,000 |
| `max_chain_span` | Maximum endpoint-chain span in bp for the `chain` method; default: 250 |
| `bubble_refine_c`, `high_frequency_p` | Worker counts for the corresponding processing steps; default: 1 |
| `threads.*` | Threads allocated to each workflow stage; default: 1 |


## 4. Outputs

Example outputs are provided in [`examples/output/`](examples/output/): [indices.tsv](examples/output/indices.tsv) and [HPRC2_chr7_chr10_haplotypes20.complex](examples/output/HPRC2_chr7_chr10_haplotypes20.complex).

Final results are under `<output_dir>/indices/`:

| File | Contents |
| --- | --- |
| `indices.tsv` | Analyzed windows, coordinates, and three structural complexity indices |
| `<preprocessing_dataset>.complex` | Final complex regions, with mask regions removed; three tab-separated columns: chromosome, start, end |

Columns in `indices.tsv` (in file order):

| Column | Meaning |
| --- | --- |
| `chr`, `start`, `end` | Reference coordinates of the actual analyzed region after graph-based boundary expansion |
| `window` | Original window identifier, including the reference, haplotype, chromosome, and window coordinates |
| `blocks` | Block count: number of homologous blocks |
| `sample_ratio` | Sample support: supporting haplotype count divided by the sample denominator |
| `length_ratio` | Annotation completeness: proportion of sequence length retained in the block annotation |

