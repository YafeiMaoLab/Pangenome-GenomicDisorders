#!/usr/bin/env bash
#
# Construct local pangenome graphs with PGGB (minimum mapping identity 95%)
# and compute pairwise haplotype path Jaccard distances with ODGI for all 49 breakpoints.
#
# Dependencies: bgzip, samtools (v1.22.1), pggb (commit 5134732), odgi (v0.9.4)

set -euo pipefail

# ---- Inputs ----
BP_BED="resources/17_GD_loci.49_breakpoints.T2T-CHM13.bed"
BP_FASTA_DIR="results/breakpoint_diversity/1-breakpoint_fasta"  # <bp_id>.PanSN.fasta

# ---- Parameters ----
MAP_PCT_ID=95
THREADS=16

# ---- Outputs ----
GRAPH_DIR="results/breakpoint_diversity/2-pggb_graphs"
DIST_DIR="results/breakpoint_diversity/3-odgi_distance"
mkdir -p "${GRAPH_DIR}" "${DIST_DIR}"

cut -f4 "${BP_BED}" | while read -r bp_id; do
    fa="${BP_FASTA_DIR}/${bp_id}.PanSN.fasta"
    fa_gz="${BP_FASTA_DIR}/${bp_id}.PanSN.fasta.gz"
    out_graph_dir="${GRAPH_DIR}/${bp_id}"
    mkdir -p "${out_graph_dir}"

    # 1. Compress and index input multi-haplotype FASTA
    if [[ ! -f "${fa_gz}" ]]; then
        bgzip -@ "${THREADS}" -c "${fa}" > "${fa_gz}"
        samtools faidx "${fa_gz}"
    fi
    n_haps=$(wc -l < "${fa_gz}.fai")

    # 2. Build local pangenome graph with PGGB (-p 95)
    echo "[PGGB] ${bp_id} (${n_haps} haplotypes)..."
    pggb \
        -i "${fa_gz}" \
        -o "${out_graph_dir}" \
        -p "${MAP_PCT_ID}" \
        -n "${n_haps}" \
        -t "${THREADS}"

    # Locate final ODGI graph produced by PGGB
    og_file=$(find "${out_graph_dir}" -maxdepth 1 -name "*.smooth.final.og" | head -n 1)
    if [[ -z "${og_file}" ]]; then
        og_file=$(find "${out_graph_dir}" -maxdepth 1 -name "*.og" | head -n 1)
    fi

    # 3. Compute pairwise haplotype path Jaccard distances
    echo "[ODGI] ${bp_id}..."
    odgi similarity \
        -i "${og_file}" \
        -t "${THREADS}" \
        -d \
        -P \
        > "${DIST_DIR}/${bp_id}.odgi_jaccard_distance.tsv"
done

echo "Done. Local graphs and ODGI Jaccard distance tables written to ${GRAPH_DIR} and ${DIST_DIR}"
