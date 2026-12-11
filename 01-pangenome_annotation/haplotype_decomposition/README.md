# Local Graph Haplotype Decomposition

`pggb-decom` decomposes haplotype paths in a local PGGB pangenome graph into homologous blocks and summarizes their order, orientation, and repeat occurrences on each original path.

## Input

The GFA must have numeric node IDs and explicit sequences in its S records, and oriented haplotype paths in its P records. Path names may use `sample#haplotype#contig` or any unique ID without `@`, which is reserved for fragment names.

For example:

```text
H	VN:Z:1.0
S	1	ACGT
S	2	GCTA
S	3	TTAC
L	1	+	2	+	0M
L	2	+	3	+	0M
P	HG001#1#chr5	1+,2+,3+	*
P	HG001#2#chr5	1+,2+	*
```

`S` records define node sequences, `L` records define oriented connections, and `P` records list the nodes traversed by each haplotype. This minimal example illustrates the input format; use the bundled [chr5 R03 graph](examples/chr5_R03.gfa) to run the workflow.

## Usage

```bash
git clone https://github.com/YafeiMaoLab/Pangenome-GenomicDisorders.git
cd Pangenome-GenomicDisorders/01-pangenome_annotation/haplotype_decomposition

conda create -n decom python=3.11
conda activate decom
python -m pip install -r requirements.txt
./pggb-decom /path/to/input.gfa
```

GFA file is required. Run `./pggb-decom --help` for all options.

```bash
./pggb-decom /path/to/input.gfa --filter 23 --gap-bp 1000 --refine-ratio 0.25
./pggb-decom input.gfa --outdir results_chr5_R03 --region-name chr5_R03 --plot-mode both
```

Output defaults to `results/`; use a new or empty directory.

| Option | Default | Description |
|---|---|---|
| `--filter` | 23 | Minimum breakpoint and adjacency support |
| `--gap-bp` | 1000 | Repeat-chain and block-matching gap (bp) |
| `--refine-ratio` | 0.25 | Endpoint refinement distance as a fraction of `--gap-bp` |
| `--min-length-ratio` | 0.5 | Minimum projected/template length ratio (strict threshold) |
| `--plot-mode` | None | `group`, `all`, or `both` |
| `--plot-format` | `both` | `png`, `pdf`, or `both` |
| `--keep-intermediates` | Off | Retain intermediate files |

## Method

Haplotype paths are decomposed into homologous blocks in four steps:

1. **Cluster paths.** Cluster and deduplicate haplotype paths using length-weighted node similarity, retaining one representative per cluster.
2. **Separate repeat copies.** Chain repeated node occurrences in the same or reverse coordinate order according to orientation, with a maximum Euclidean inter-match distance of `--gap-bp`. Retain chains with at least `--min-support` bp of matched nodes, prioritizing greater matched lengths and non-overlapping later-copy intervals. Split paths at these copy boundaries and deduplicate again.
3. **Construct blocks.** Iteratively compare representative fragments in descending haplotype frequency using shared nodes. Merge adjacent homologous intervals, consolidate redundant boundaries, and remove low-support breakpoint and adjacency evidence to obtain the final blocks.
4. **Project and group.** Map blocks onto original haplotype paths to report coordinates, orientations, and repeat occurrences, then group paths by their ordered block patterns.

`--gap-bp` is a workflow option. `--min-support` is an option of `scripts/occurrence_split.py`, fixed at 1,000 bp by the workflow entry point.

## Outputs

The three core tables below are retained by default. Plots are generated only with `--plot-mode`.

### `sample_blocks.tsv`

One row per block occurrence on an original GFA path. Coordinates are in bp and are zero-based and half-open, `[start, end)`.

| Column | Meaning |
|---|---|
| `sample`, `haplotype`, `path` | Sample ID, haplotype ID, and full GFA path name |
| `block_id` | Block identifier |
| `start_bp`, `end_bp` | Interval in bp along the original haplotype path |
| `strand` | Orientation relative to the block template: `+`, `-`, or `?` (unresolved) |
| `color` | Hexadecimal block color |

### `block_plot_groups.tsv`

One row per distinct block-order and orientation pattern.

| Column | Meaning |
|---|---|
| `group` | Group ID |
| `haplotypes` | Number of paths in the group |
| `representative` | Selected representative haplotype |
| `ordered_blocks` | Space-separated block IDs with orientation signs, in path order |

### `summ_chain/*.color_n.csv`

One row per node-color mapping. This CSV has no header and can be imported into Bandage to display segment colors on the PGGB graph.

| Column | Meaning |
|---|---|
| 1 | GFA node ID |
| 2 | Hexadecimal color, e.g. `#f67088` |

Multiple distinct colors for one node indicate conflicting block assignments.

### Optional outputs

`--plot-mode` adds `haplotypes_group.png/.pdf` and/or `haplotypes_all.png/.pdf`, as selected by `--plot-format`. In the Group plot, `n` is the group size. Triangle tips point right for forward and left for reverse orientation relative to the block template. The horizontal axis shows position along each original haplotype path.

`--keep-intermediates` retains extra tables and audits. `sample_block_coverage.tsv` reports assigned, ambiguous and uncolored bp per path. `block_plot_group_members.tsv` lists each path and its group. The `summ_chain/` directory also retains the representative interval table (`*.seg_len.csv`, with fragment ID, start, end, and length), ordered block nodes (`*.block_nodes.tsv`), and the region summary. Representative coordinates may use leaf-node masking. The DUP audits are `occurrence_chain_audit.json` and `split_audit.json` when splitting is performed. With this flag, `done.OK` marks completion.

## Example

Run the bundled [chr5 R03 GFA](examples/chr5_R03.gfa) with 907 paths:

```bash
./pggb-decom examples/chr5_R03.gfa --outdir results_chr5_example --region-name chr5_R03 --plot-mode both
```

See the [example outputs](examples/chr5_R03_output/) for the three core tables and both plots.

![chr5 R03 Group plot](docs/chr5_R03_group_example.png)

To replot a run made with `--keep-intermediates`:

```bash
python scripts/plot_block_patterns.py /path/to/results --mode both
```

