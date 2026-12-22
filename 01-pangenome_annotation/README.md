# Pangenome annotation

Prepare the graph once with [graph preparation](graph_preparation/README.md), then reuse its output for all five annotations. [GraphAnno](GraphAnno) runs TE, SD, TR and structurally complex bubble annotation together or individually. **Run simple bubbles separately** after graph preparation, using the same preprocessing directory.

| Annotation | GraphAnno command | Main results |
| --- | --- | --- |
| [Transposable elements (TE)](repeat_annotation/01_TE/README.md) | `te` | Presence and absence calls, reference and nonreference calls, allele frequencies, TE coordinates and sample annotations |
| [Segmental duplications (SD)](repeat_annotation/03_SD/README.md) | `sd` | SD pairs, reference and nonreference calls, sample calls, allele frequencies and reference positions |
| [Tandem repeats (TR)](repeat_annotation/02_TR/README.md) | `tr` | Copy numbers across haplotypes, reference and nonreference calls, overlap groups and sample intervals |
| [Structurally complex bubbles](bubble_annotation/structural_bubbles/README.md) | `bubble` | Window-level complexity indices and complex regions |
| [Simple bubbles](bubble_annotation/simple_bubbles/README.md) | `simple` (separate run) | A merged VCF of sequence variants  |

Each module also runs directly with Snakemake. Follow the linked README for its environment, YAML settings, output columns and examples.

## 1. Setup

Run the commands below from `01_pangenome_annotation/`. Use the [graph preparation environment](graph_preparation/README.md#environment) for preprocessing and the four main annotations. For simple bubbles, follow the [separate environment instructions](bubble_annotation/simple_bubbles/README.md#1-environment).

```bash
./GraphAnno --help
./GraphAnno run --help
```

TE and SD require Dfam/FamDB for RepeatMasker. SD also requires `inter_seg_kmer.pkl`. Follow the [database setup instructions](graph_preparation/README.md#additional-databases-for-te-and-sd). 

## 2. Run from raw inputs

If graph preparation is already complete, skip to [reuse preprocessing](#3-reuse-preprocessing).

By default, `GraphAnno run` executes `preprocess`, `te`, `sd`, `tr` and `bubble` in that order. This example uses the [example data](graph_preparation/examples/) with 20 haplotypes and CHM13. Set `RUN` to a writable directory and `SD_DB` to the downloaded database file.

Choose one of the two commands below. Both use the same inputs and run the same stages.

**Local environment**

```bash
DATA="$PWD/graph_preparation/examples"
RUN=/path/to/run
SD_DB=/path/to/inputs/inter_seg_kmer.pkl

./GraphAnno run \
  --outdir "$RUN" \
  --dataset HPRC2_chr7_chr10_haplotypes20 \
  --gfa "$DATA/data/graph.gfa.gz" \
  --vcf "$DATA/data/variants.vcf.gz" \
  --samples "$DATA/samples.tsv" \
  --chromosomes "$DATA/chromosomes.tsv" \
  --assembly-fasta-dir "$DATA/data/fasta" \
  --reference-repeatmasker "$DATA/data/annotations/REF.repeatmasker.out.bed.gz" \
  --reference-trf "$DATA/data/annotations/CHM13.trf.ALL.bed.gz" \
  --sd-kmer-db "$SD_DB" \
  --cores 32
```

<details>
<summary><strong>💡Click here!</strong> Run the same example with Singularity</summary>

```bash
WORKFLOW_DIR="$PWD"
DATA="$WORKFLOW_DIR/graph_preparation/examples"
RUN=/path/to/run
RESOURCE_DIR=/path/to/resources
SIF="$RESOURCE_DIR/com_decom_v1.0.5.sif"
SD_DB="$RESOURCE_DIR/inter_seg_kmer.pkl"
FAMDB=/path/to/famdb

mkdir -p "$RUN"
singularity exec --cleanenv \
  --bind "$WORKFLOW_DIR:$WORKFLOW_DIR:ro" \
  --bind "$RUN:$RUN:rw" \
  --bind "$RESOURCE_DIR:$RESOURCE_DIR:ro" \
  --bind "$FAMDB:/opt/conda/envs/com_decom/share/RepeatMasker/Libraries/famdb:ro" \
  --pwd "$WORKFLOW_DIR" \
  "$SIF" \
  ./GraphAnno run \
  --outdir "$RUN" \
  --dataset HPRC2_chr7_chr10_haplotypes20 \
  --gfa "$DATA/data/graph.gfa.gz" \
  --vcf "$DATA/data/variants.vcf.gz" \
  --samples "$DATA/samples.tsv" \
  --chromosomes "$DATA/chromosomes.tsv" \
  --assembly-fasta-dir "$DATA/data/fasta" \
  --reference-repeatmasker "$DATA/data/annotations/REF.repeatmasker.out.bed.gz" \
  --reference-trf "$DATA/data/annotations/CHM13.trf.ALL.bed.gz" \
  --sd-kmer-db "$SD_DB" \
  --cores 32
```

</details>

- To run preprocessing alone, replace `./GraphAnno run` with `./GraphAnno preprocess`. Include the inputs needed by later annotations.
- To prepare the graph and run a subset, add `--steps preprocess te tr`, for example. Stages run in workflow order.
- Add `--plan` to inspect commands and settings before running.

### Input parameters

| Option | Description | Required for |
| --- | --- | --- |
| `--gfa` | Pangenome graph in GFA format. GraphAnno expands `.gz` inputs under `RUN/inputs/`. | Preprocessing |
| `--vcf` | Indexed, phased VCF for the graph | Preprocessing |
| `--samples`, `--chromosomes` | [Sample identifiers, haplotypes, reference row and chromosome names](graph_preparation/README.md#input-table-examples) | Preprocessing |
| `--assembly-fasta-dir` | Assembly FASTAs and their `.fai` indexes | TE, SD, TR and simple bubbles |
| `--reference-repeatmasker` | Reference RepeatMasker annotations in BED format | TE and SD |
| `--reference-trf` | Reference tandem repeat annotations in BED format | TE, SD and TR |
| `--sd-kmer-db` | Full path to `inter_seg_kmer.pkl` | SD |
| `--mask` | Reference intervals to mask, in BED format | Optional |
| `--dataset` | Dataset label, defaulting to the run directory name | Optional |
| `--reference-name`, `--reference-haplotype` | Inferred from the reference row in `samples.tsv`. Explicit values must match that row. | Optional |

## 3. Reuse preprocessing

Set `SHARED` to the graph preparation output directory containing `graph_preprocess.json`. GraphAnno creates it at `$RUN/preprocess` by default. If you ran graph preparation directly with Snakemake, use its `output_dir`. 

Omit `preprocess` from `--steps` when reusing results. For example, run TE, TR and structurally complex bubbles together.

```bash
RUN=/path/to/run
SHARED="$RUN/preprocess"

./GraphAnno run --steps te tr bubble \
  --shared "$SHARED" --outdir "$RUN" --cores 32
```

To run one annotation, use its command directly. Replace `tr` with `te`, `sd` or `bubble` as needed.

```bash
./GraphAnno tr --shared "$SHARED" --outdir "$RUN" --cores 32
```

### Simple bubbles

Activate the [simple bubbles environment](bubble_annotation/simple_bubbles/README.md#1-environment) first. Run this workflow separately from `GraphAnno run`. 
```bash
./GraphAnno simple --shared "$SHARED" --outdir "$RUN" --cores 8
```

The output is `$RUN/simple_bubbles/final_results/merged.vcf.gz`. To use Snakemake directly, set `shared_output_dir` in [simple.config.yaml](bubble_annotation/simple_bubbles/simple.config.yaml) to the same completed preprocessing directory.

## 4. Run a module directly with Snakemake

Copy the module's YAML template to a working directory, edit the shared input and output paths, and run its Snakefile. The paths below are relative to `01_pangenome_annotation/`.

| Workflow | YAML template | Shared input | Output |
| --- | --- | --- | --- |
| [Graph preparation](graph_preparation/README.md) | [config.example.yaml](graph_preparation/config.example.yaml) | Raw inputs under `inputs` | `output_dir` |
| [TE](repeat_annotation/01_TE/README.md) | [te.config.yaml](repeat_annotation/01_TE/te.config.yaml) | `shared_output_dir` | `output_dir` |
| [SD](repeat_annotation/03_SD/README.md) | [sd.config.yaml](repeat_annotation/03_SD/sd.config.yaml) | `shared_output_dir` | `outdir` |
| [TR](repeat_annotation/02_TR/README.md) | [tr.config.yaml](repeat_annotation/02_TR/tr.config.yaml) | `shared_output_dir` | `output_dir` |
| [Structurally complex bubbles](bubble_annotation/structural_bubbles/README.md) | [bub.config.yaml](bubble_annotation/structural_bubbles/bub.config.yaml) | `shared_preprocess` | `output_dir` |
| [Simple bubbles](bubble_annotation/simple_bubbles/README.md) | [simple.config.yaml](bubble_annotation/simple_bubbles/simple.config.yaml) | `shared_output_dir` | `output_dir` |

For example, after editing a copy of the TR configuration, run the following command. Use absolute paths in the copied configuration to avoid ambiguity.

```bash
snakemake -s repeat_annotation/02_TR/Snakefile \
  --configfile /path/to/tr.config.yaml --cores 32 --rerun-incomplete
```

## 5. GraphAnno parameters

### Run controls

| Option | Effect |
| --- | --- |
| `--outdir` | Required run directory. Each stage writes to its own subdirectory. Use a path without spaces. |
| `--steps` | Select stages for `run`. Defaults to `preprocess te sd tr bubble`. |
| `--shared` | Directory to create when preprocessing or reuse when annotating. Defaults to `<outdir>/preprocess`. |
| `--cores` | Snakemake CPU limit per workflow. Default `8`. |
| `--plan` | Print commands and generated configurations without writing files or running workflows. |
| `--dry-run`, `-n` | Ask Snakemake to check the workflow. Downstream checks wait until a preprocessing manifest exists. |
| `--keep-core-intermediates` | Retain selected evidence for TE, SD, TR and structurally complex bubbles. Default off. |
| `--keep-going` | Continue independent jobs in a stage after a job fails. |
| `--forceall` | Rerun all jobs in selected workflows. |
| `--snakemake` | Path to the Snakemake executable. Defaults to the active environment. |
| `--set STAGE.KEY=VALUE` | Set module-specific parameters directly from the command line. |

### Annotation parameters

See the [module READMEs and YAML templates](#4-run-a-module-directly-with-snakemake) for parameter descriptions and defaults. Use `--set STAGE.KEY=VALUE` to change a setting. Follow the YAML hierarchy, omitting the outer `te_parameters` or `tr_parameters` key for TE and TR.

**TE** — Set the minimum sequence similarity score to 0.85.

```bash
./GraphAnno te --shared "$SHARED" --outdir "$RUN" --set te.thresholds.min_score=0.85
```

**TR** — Disable the copy-number ordering requirement during deduplication.

```bash
./GraphAnno tr --shared "$SHARED" --outdir "$RUN" --set tr.overlap.require_cn_order=false
```

## 6. Outputs

GraphAnno creates the following directories for the stages you run. It generates `configs/`, `logs/` and `run_plan.json` automatically.

```text
run/
├── preprocess/                 # Shared graph preparation results
│   └── graph_preprocess.json
├── TE/final_results/
├── SD/final_results/
├── TR/final_results/
├── structural_bubbles/indices/
├── simple_bubbles/final_results/   # Separate run
├── inputs/                     # Expanded GFA, when needed
├── configs/                    # Generated Snakemake configurations
├── logs/                       # Per-stage logs
└── run_plan.json               # Commands and settings for the latest invocation
```

With `--shared`, preprocessing results remain at the specified path. Use `--keep-core-intermediates` or `keep_core_intermediates: true` in a standalone YAML file to retain selected evidence under `core_intermediates/`. After an interruption, rerun the same command to resume.
