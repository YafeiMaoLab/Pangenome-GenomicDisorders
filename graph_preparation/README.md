# Shared Pangenome Preprocessing

This pipeline takes a regional or whole-genome GFA and a phased VCF and generates shared graph coordinates, sample paths, graph anchors, duplication (DUP) candidates, and pairwise region correspondences across samples. Run it on its own or call it from a downstream workflow. Relative input paths are resolved against the directory containing the YAML file. Set `input_mode: raw` and specify the reference, GFA, VCF, sample table, and chromosome table. The GFA and chromosome table determine the scope of a regional run.

## Standalone Run

From `00_Pan-Preprocessing`, use [config.example.yaml](config.example.yaml)
to run the bundled chr7 and chr10 example. The dataset contains 20 sample
haplotypes on both chromosomes, plus CHM13.

The bundled graph is stored as `examples/data/graph.gfa.gz`. Before running the
example from either working directory, decompress it from `00_Pan-Preprocessing`:

```bash
gzip -dk examples/data/graph.gfa.gz
```

This creates `examples/data/graph.gfa` and keeps the archive. The example YAML
uses the uncompressed GFA path.

```bash
conda activate com_decom
snakemake -s Snakefile sd_inputs bubble_inputs \
  --configfile config.example.yaml --cores 8 --rerun-incomplete
```

The example writes to `results/hprc2_chr7_chr10_haplotypes20/`.

The `all`, `te_inputs`, and `tr_inputs` targets produce the same shared graph outputs. The `sd_inputs` target also generates `geno.vcf`, `reg.vcf`, `reg.vcfcor`, and `headern` for each chromosome. The `bubble_inputs` target also generates a VCF for each chromosome. Add `--dry-run` to inspect the job schedule. To generate only the pairwise tables, select `pairwise_inputs` and reuse the same `output_dir`.

| Output | Description |
| --- | --- |
| `graph_preprocess.json` | Manifest listing the raw inputs and paths to the graph coordinates, node database, anchors, and DUP candidates. |
| `preprocess/01_preproc/cor_name.bed` | Mapping from sample names to graph path keys. |
| `preprocess/01_preproc/Wpath/`, `spli_reg/`, `cor_window.bed` | Sample W paths, reference node coordinates, and reference windows. |
| `preprocess/01_preproc/conti_path/` | Reference-to-sample path correspondences. `al.can.pos.ori` records the actual graph path intervals. |
| `preprocess/01_preproc/seg_db/` | LMDB database of graph node sequences. |
| `graph_anchor/{chr}/`, `anchor_by_sample/{sample}/{chr}.bed` | Graph anchors organized by reference chromosome and by sample, respectively. |
| `dup/{sample}.all_dup_regions.tsv` | Candidate duplication intervals for each sample. |
| `pairwise/region_pairs_by_sample/*.tsv` | Per-sample region pairs derived from `al.can.pos` and graph anchors. The tables include both directions and coordinates for both samples. |
| `pairwise/pairwise.complete.json` | Manifest of the generated per-sample pairwise tables. |

## Run From a Separate Directory

Create a working directory and copy the example YAML into it. For example, from
`00_Pan-Preprocessing`:

```bash
mkdir -p ../preprocessing_run
cp config.example.yaml ../preprocessing_run/config.yaml
cd ../preprocessing_run
```

Edit `config.yaml` in the new directory. If you are using the bundled files,
change the four paths under `inputs` from `examples/...` to
`../00_Pan-Preprocessing/examples/...`. For your own dataset, replace those
four paths with your GFA, VCF, sample table, and chromosome table. Absolute paths
also work. Relative input paths and `output_dir` are resolved from the directory
containing the YAML, so the example's `results/` will be under your new directory.

```bash
conda activate com_decom
snakemake -s ../00_Pan-Preprocessing/Snakefile sd_inputs bubble_inputs \
  --configfile config.yaml --cores 8 --rerun-incomplete \
  --set-threads align_raw_walks=1 collect_raw_candidates=1 shared_anchors=1 shared_sd_vcf=1
```

This command requests one core per job. The shared output manifest is
`graph_preprocess.json`. To create a local completion marker after a successful
run, execute `touch preprocessing.OK` in the working directory.

## Configuration Fields

| YAML field | Setting |
| --- | --- |
| `input_mode` | Set to `raw` for the standalone Snakefile. |
| `dataset` | Dataset label used in run metadata. |
| `output_dir` | Output directory. Relative output and input paths are resolved against the YAML directory. |
| `reference.name`, `reference.haplotype` | Genome and haplotype in the CHM13 GFA `W` records for this example. These values must match the reference row in the sample table. |
| `inputs.graph_gfa`, `inputs.vcf`, `inputs.samples`, `inputs.chromosomes` | Four required input file paths. Formats are described below. |
| `inputs.regions_bed` | Optional BED to restrict reference window generation. Omit it to use the reference walks in the GFA. |
| `inputs.centromeres` | Optional BED. Omit it when the run has no centromere intervals, as in this example. |
| `parameters.window_size`, `parameters.window_step` | Reference window length and step in bp. The example uses 1,000 bp windows with a 500 bp step. |
| `execution.python`, `execution.bcftools` | Executable names on `PATH` or absolute paths to the tools. |

## Input File Formats

The bundled input files are under [examples/](examples/).

| YAML field | Format and purpose |
| --- | --- |
| `inputs.graph_gfa` | Regional or whole-genome GFA text file. Graph nodes and sample paths are used to build the coordinate tables and node sequence database. |
| `inputs.vcf` | Phased `.vcf` or `.vcf.gz` from the same graph version and reference coordinate system. SD uses it to generate haplotype-level genotype tables. |
| `inputs.samples` | TSV with a header defining sample names, GFA path keys, and the reference sample. |
| `inputs.chromosomes` | TSV with a header listing the reference chromosomes to process, with an optional mapping to VCF contig names. |
| `inputs.regions_bed` | Optional three-column BED defining the reference intervals for window generation. |
| `inputs.centromeres` | Optional three-column BED defining centromere intervals for the selected chromosomes. |

### Graph and Phased Variants

- **`graph.gfa`** contains `S` records with numeric node IDs and `W` records for sample paths. The `S` records must contain the node sequences. The genome and haplotype in each `W` record must match the sample table. Each selected reference chromosome requires a reference `W` path that starts at coordinate 0 and has a numeric end coordinate. Example file: `/home/jmhan/project/APG/github/07_BUBBLE/pipeline/examples/hprc2_chr10_25M/data/graph.gfa`.
- **`variants.vcf.gz`** uses a standard VCF header and includes `GT` in `FORMAT`. For example, `0|1` gives the alleles for the two phased haplotypes in order. The SD conversion uses the sample table's genome and haplotype fields to split genotypes. VCF chromosome names correspond to `vcf_chrom` in the chromosome table. Example file: `/home/jmhan/project/APG/github/07_BUBBLE/pipeline/examples/hprc2_chr10_25M/data/variants.vcf.gz`.

### Sample and Chromosome Tables

**`samples.tsv`** is available in the [bundled example](examples/samples.tsv).

```tsv
sample	genome	haplotype	role
CHM13	CHM13	0	reference
GRCh38	GRCh38	0	sample
HG00097_hap1	HG00097	1	sample
HG00097_hap2	HG00097	2	sample
```

- `sample` is the name used in outputs. Give each haplotype of an individual a separate sample name.
- `genome` and `haplotype` match the corresponding fields in GFA `W` records and together form a unique graph path key.
- `individual` is optional and defaults to `genome`.
- `role` is either `reference` or `sample`. Exactly one row must have the `reference` role, and its genome and haplotype must match the YAML `reference` settings.

**`chromosomes.tsv`** is available at `/home/jmhan/project/APG/github/07_BUBBLE/pipeline/examples/hprc2_chr10_25M/chromosomes.tsv`.

```tsv
chrom	vcf_chrom
chr10	chr10
```

`chrom` matches the contig name on the reference GFA `W` path. When `vcf_chrom` is omitted, the VCF contig name defaults to `chrom`.

### Optional Region Files

Both BED files contain chromosome, start, and end columns in **0-based, half-open coordinates**, with no header.

- **`targets.bed`** can contain `chr10<TAB>0<TAB>25000000` to generate windows for the first 25 Mb of chr10. This file limits window generation. For a regional run, supply the GFA and VCF for the same region. Example file: `/home/jmhan/project/APG/github/07_BUBBLE/pipeline/examples/hprc2_chr10_25M/data/targets.bed`.
- **`centromeres.bed`** can contain `chr10<TAB>38527423<TAB>42525470`. If provided, it must contain exactly one valid interval per selected chromosome. Example file: `/home/jmhan/project/APG/github/07_BUBBLE/pipeline/examples/hprc2_chr10_25M/data/centromeres.bed`.

### Assembly FASTA for Downstream SD Analysis

Shared preprocessing builds `seg_db` directly from the GFA `S` records. Its YAML therefore has no separate FASTA path.

SD uses each sample's assembly FASTA and its `.fai` index to extract intervals and align sequences. Filenames follow the `sample` column of `samples.tsv`, for example `CHM13.fa`, `CHM13.fa.fai`, `NA18906_mat.fa`, and `NA18906_mat.fa.fai`. FASTA contig names and coordinates must match the sample's graph paths. A regional analysis can extract sequences by coordinate directly from the original assemblies.

In the SD configuration, point `fasta_dir` and `discovery.config.data_dir/FA` to the same assembly directory. The HPRC2 example uses `/home/jmhan/project/HPRC_v2/run_decom/data/FA/`.

## Run From TE

Use the existing regional TE YAML and set `shared_backend=pan` to select the standalone preprocessing workflow. This example uses a separate `work_dir` for TE results.

```bash
cd /home/jmhan/project/APG/github/06_Pan-TE_RUN/pipeline

snakemake -s workflow/regional.smk \
  --configfile config/regional.HPRC2.chr10_25M.yaml \
  --cores 80 --rerun-incomplete \
  --config shared_backend=pan shared_mode=auto \
  shared_output_dir=/tmp/pan-preprocess-chr10-25M \
  work_dir=/tmp/te-with-shared-preprocess-chr10-25M
```

After completing standalone preprocessing, set `shared_mode=existing` and use the same `shared_output_dir`. TE reads `graph_preprocess.json`, the DUP candidates, and the pairwise tables, then runs TE-specific DUP annotation with RepeatMasker and the remaining analysis. Existing regional configurations use the legacy entry point by default.

## Use With SD, TR, and BUBBLE

Run the shared entry point first, then configure each downstream workflow to read the manifest and files it needs. SD consumes `sd_inputs` and graph anchors. TR uses sample paths, coordinates, and anchors. BUBBLE uses windows, candidate intervals, sample paths, and per-chromosome VCFs from `bubble_inputs`. Each analysis still requires its own workflow-specific inputs.

The regional SD configuration uses the current run's `pairwise/region_pairs_by_sample/` directory. For a fresh run, SD waits for `sd_inputs` to generate the pairwise tables. To reuse existing regional preprocessing, configure `shared_pairwise_config` to point to the shared preprocessing `inputs.json`. SD can then run `pairwise_inputs` if needed. The TR and BUBBLE main entry points have yet to switch to this manifest.
