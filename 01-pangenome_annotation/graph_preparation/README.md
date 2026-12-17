# Pangenome Preparation

This pipeline preprocesses pangenome graphs and VCFs and prepares shared inputs for downstream annotation workflows, including node sequences, sample paths, graph coordinates, anchors, pairwise region correspondences, and other intermediate resources.

## Usage

Example inputs are provided in `examples/`.

| Example file | Contents |
|---|---|
| `data/graph.gfa.gz` | Pangenome graph; decompress before running |
| `data/variants.vcf.gz`, `.csi` | Phased variants and their index |
| `samples.tsv` | Sample names and their corresponding GFA sample identifiers and haplotype IDs; columns explained below |
| `chromosomes.tsv` | Reference-to-VCF chromosome names; columns explained below |
| `data/CHM13.fa`, `.fai` | Reference sequence and index |
| `data/fasta/*.fa`, `*.fa.fai` | Indexed assemblies for downstream analyses |
| `data/annotations/` | Reference RepeatMasker and TRF annotations for downstream TE/TR/SD workflows |
| `data/mask.bed` | Mask BED with three columns: reference chromosome, start, end; not enabled in the example YAML |

### Input table examples

Example [samples.tsv](examples/samples.tsv):

```tsv
sample	genome	haplotype	role
CHM13	CHM13	0	reference
HG00097_hap1	HG00097	1	sample
HG00097_hap2	HG00097	2	sample
```

Both TSV files require a header and tab-separated columns.

| Column | Meaning |
|---|---|
| `sample` | Haplotype name, e.g. `HG00097_hap1` |
| `genome` | Sample/genome identifier in the GFA `W` record, e.g. `HG00097` |
| `haplotype` | Haplotype identifier in the GFA `W` record, e.g. `1` or `2` |
| `role` | `reference` or `sample`; exactly one row must be `reference` |

The reference row must match `reference.name` and `reference.haplotype` in the YAML.

Example [chromosomes.tsv](examples/chromosomes.tsv):

```tsv
chrom	vcf_chrom
chr7	chr7
chr10	chr10
```

| Column | Meaning |
|---|---|
| `chrom` | Reference contig name in the GFA `W` record |
| `vcf_chrom` (optional) | Corresponding VCF contig name; defaults to `chrom` |

### Configuration

Create a dedicated run directory, copy [config.example.yaml](config.example.yaml) into it as `config.yaml`, and save preprocessing results in a subdirectory. Keep this directory and configuration file in place for downstream analyses.

```bash
PREP_DIR=/path/to/Pangenome-GenomicDisorders/01-pangenome_annotation/graph_preparation
mkdir -p /path/to/run_directory
cp "$PREP_DIR/config.example.yaml" /path/to/run_directory/config.yaml
cd /path/to/run_directory
```

Edit `config.yaml` before running. Set `output_dir` to a subdirectory of this run directory. Input paths are resolved relative to `config.yaml`, so update them after copying; absolute paths are recommended. For the supplied example:

```yaml
dataset: HPRC2_chr7_chr10_haplotypes20
output_dir: results/hprc2_chr7_chr10_haplotypes20

reference:
  name: CHM13
  haplotype: '0'

inputs:
  graph_gfa: /path/to/Pangenome-GenomicDisorders/01-pangenome_annotation/graph_preparation/examples/data/graph.gfa
  vcf: /path/to/Pangenome-GenomicDisorders/01-pangenome_annotation/graph_preparation/examples/data/variants.vcf.gz
  samples: /path/to/Pangenome-GenomicDisorders/01-pangenome_annotation/graph_preparation/examples/samples.tsv
  chromosomes: /path/to/Pangenome-GenomicDisorders/01-pangenome_annotation/graph_preparation/examples/chromosomes.tsv
  assembly_fasta_dir: /path/to/Pangenome-GenomicDisorders/01-pangenome_annotation/graph_preparation/examples/data/fasta
  reference_repeatmasker: /path/to/Pangenome-GenomicDisorders/01-pangenome_annotation/graph_preparation/examples/data/annotations/REF.repeatmasker.out.bed.gz
  reference_trf: /path/to/Pangenome-GenomicDisorders/01-pangenome_annotation/graph_preparation/examples/data/annotations/CHM13.trf.ALL.bed.gz
  # mask: /path/to/mask.bed

```

| Setting | Description |
|---|---|
| `dataset` | Dataset label recorded in run metadata |
| `output_dir` | Directory for generated files |
| `reference.name`, `reference.haplotype` | Reference sample and haplotype in the GFA `W` records; must match the reference row in `samples.tsv` |
| `inputs` | Paths to the graph, phased VCF, sample table, and chromosome table; formats are shown above |
| `inputs.assembly_fasta_dir` | Indexed sample assembly FASTAs for downstream annotation |
| `inputs.reference_repeatmasker`, `inputs.reference_trf` | Reference annotation BED files for downstream TE annotation; plain or gzip-compressed |
| `inputs.sd_kmer_db` | Path to `inter_seg_kmer.pkl` for downstream SD similarity. Optional for graph preparation. |
| `inputs.mask` | Optional mask BED with one interval per selected chromosome; omit to disable |

### Environment

Use the `kkaab/com_decom` Docker image. Mount the repository and enter the container:

```bash
docker pull kkaab/com_decom:latest
docker run --rm -it \
  -v /path/to/Pangenome-GenomicDisorders:/work \
  -w /work/01-pangenome_annotation/graph_preparation \
  kkaab/com_decom:latest bash

# Inside the container:
source /opt/conda/etc/profile.d/conda.sh
conda activate com_decom
```

Docker image can be used through Singularity:

```bash
singularity pull com_decom.sif docker://kkaab/com_decom:latest
singularity shell --bind /path/to/Pangenome-GenomicDisorders:/work com_decom.sif

# Inside the container:
source /opt/conda/etc/profile.d/conda.sh
conda activate com_decom
cd /work/01-pangenome_annotation/graph_preparation
```

#### Additional databases for TE and SD

Shared graph preprocessing does not require these databases. Prepare them before running the corresponding downstream annotation:

| Analysis | Additional database |
|---|---|
| TE and SD | Dfam/FamDB for RepeatMasker. For human annotation with Dfam 3.9, place `dfam39_full.0.h5` (root) and `dfam39_full.7.h5` (human partition) together in one directory. Download and decompress the matching files from the [Dfam 3.9 archive](https://www.dfam.org/releases/Dfam_3.9/families/FamDB/). |
| SD similarity | Inter-segment k-mer database, `inter_seg_kmer.pkl`; download below. |

For Docker, add the following mounts to `docker run`, before the image name:

```bash
-v /path/to/famdb:/opt/conda/envs/com_decom/share/RepeatMasker/Libraries/famdb
```

For Singularity, add the corresponding `--bind` options to `singularity shell`:

```bash
--bind /path/to/famdb:/opt/conda/envs/com_decom/share/RepeatMasker/Libraries/famdb
```

For SD, download the k-mer database into your mounted project directory:

```bash
mkdir -p /work/SD_inter
wget -O /work/SD_inter/inter_seg_kmer.pkl \
  https://synplotter.sjtu.edu.cn/disk2/COMPLEX/com_analysis/inter_kmer_DB/inter_seg_kmer.pkl
```

Set `discovery.similarity.kmer_db_dir` to `/work/SD_inter` in the SD configuration.

### Run

With the environment active, run from the run directory created above:

```bash
# Decompress the example graph once before the first run.
gzip -dk "$PREP_DIR/examples/data/graph.gfa.gz"

snakemake -s "$PREP_DIR/Snakefile" \
  --configfile config.yaml --cores 8 --rerun-incomplete
```

The resulting directory layout is:

```text
run_directory/
├── config.yaml
└── results/
    └── hprc2_chr7_chr10_haplotypes20/
        ├── graph_preprocess.json
        ├── preprocess/
        └── ...
```

## Outputs

`<output_dir>/graph_preprocess.json` is generated after shared preprocessing completes. Successful completion of the command above also confirms that the SD and bubble VCF inputs have been prepared.

## Downstream Use

This workflow prepares preprocessing files for downstream annotation.
