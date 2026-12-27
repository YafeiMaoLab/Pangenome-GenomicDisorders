# Pangenome-GenomicDisorders

## Overview

This repository provides computational workflows, analysis scripts, and associated resources for pangenome-based repeat and structural complexity annotation and the characterization of human genomic disorder loci. It is organized into two main components: pangenome annotation and genomic disorder analyses. Documentation, software requirements, and example datasets are provided in the corresponding directories.

## 1. Pangenome Annotation

Computational workflows for graph-based repeat annotation, bubble annotation, and structural haplotype decomposition, together with systematic benchmarking of the annotation framework.

| Module | Description |
|---|---|
| [Graph preparation](./01-pangenome_annotation/graph_preparation/) | Preprocessing of pangenome graphs. |
| [Repeat annotation](./01-pangenome_annotation/repeat_annotation/) | Annotation of transposable elements (TEs), tandem repeats (TRs), and segmental duplications (SDs). |
| [Bubble annotation](./01-pangenome_annotation/bubble_annotation/) | Identification and classification of simple and structurally complex bubbles. |
| [Haplotype decomposition](./01-pangenome_annotation/haplotype_decomposition/) | Identification of homologous blocks and reconstruction of structural haplotypes. |
| [APOBEC3 analysis](./01-pangenome_annotation/APOBEC3_analysis/) | Structural haplotype analysis at the *APOBEC3* locus. |

## 2. Genomic Disorder Analyses

Analyses of the genomic architecture, structural diversity, evolutionary history, and rearrangement mechanisms of human genomic disorder loci.

| Module | Description |
|---|---|
| [Genomic disorder loci](./02-genomic_disorder_analyses/genomic_disorder_loci/) | Curation of genomic disorder loci and breakpoint enrichment analyses. |
| [Human-specific expansions](./02-genomic_disorder_analyses/human_specific_expansions/) | Identification of human-specific sequence expansions at genomic disorder loci. |
| [Structural haplotype diversity](./02-genomic_disorder_analyses/structural_haplotype_diversity/) | Assessment of breakpoint structural diversity at loci with human-specific expansions. |
| [Representative loci](./02-genomic_disorder_analyses/representative_loci/) | Analyses of representative loci (2q13, 22q11.2, and 3q29) and patient genome assembly. |

## Data Availability

### Input Datasets

#### Pangenome Graphs

| Dataset | Method | Reference | Access |
|---|---|---|---|
| APGp1–HGSVC3 | Minigraph-Cactus | T2T-CHM13 | [Access](https://genome.zju.edu.cn/APG/graph/) |
| APGp1–HGSVC3 | Minigraph-Cactus | T2T-CN1 | [Access](https://genome.zju.edu.cn/APG/graph/) |
| HPRC2 | Minigraph-Cactus | T2T-CHM13 | [Access](https://github.com/human-pangenomics/hpp_pangenome_resources/) |

#### Genome Assemblies

| Dataset | Access |
|---|---|
| T2T-CHM13 | [Access](https://github.com/marbl/CHM13) |
| T2T-CN1 | [Access](https://genome.zju.edu.cn/Downloads/) |
| APGp1 | [Access](https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA030428) |
| HGSVC3 | [Access](https://www.internationalgenome.org/data-portal/data-collection/hgsvc3) |
| HPRC1 and HPRC2 | [Access](https://data.humanpangenome.org/assemblies) |
| Non-human primate genomes | [Access](https://github.com/marbl/Primates) |

#### Sequencing Data

| Dataset | Access |
|---|---|
| 1000 Genomes Project (30×) | [Access](https://www.internationalgenome.org/data-portal/data-collection/1000genomes_30x) |
| Patient sequencing data | Controlled access due to privacy and ethical restrictions; available from the corresponding authors subject to institutional approval. |

### Resources Generated in This Study

We developed a [genome browser track hub](https://synplotter.sjtu.edu.cn/complex_regions/) for the visualization and exploration of pangenome-based repeat annotations (TEs, TRs, and SDs) and bubble annotations (simple and structurally complex bubbles) in T2T-CHM13 coordinates. All annotation files are available for download through the track hub.

## Citation

If you use the code or resources provided in this repository, please cite our preprint:

Fu, L., Han, J., Yang, X. *et al.* Human pangenomes resolve the evolution and mutational diversity of genomic disorder loci.
*medRxiv* (2026).
https://doi.org/10.64898/2026.12.22.26371297

## Contact

For questions regarding the workflows, annotations, or datasets, please open an issue in this repository.

## License

This project is licensed under the GNU General Public License v3.0 (GPL-3.0). See the [LICENSE](./LICENSE) file for details.
