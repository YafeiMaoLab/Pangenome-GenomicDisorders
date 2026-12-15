#!/usr/bin/env bash
#
# Refine homologous blocks with pairwise MUMmer alignments and annotate structural
# haplotypes across population and primate assemblies using minimap2 (SI 4.4, 4.5.1, 4.6.1, 4.7.1).
#
# Notes:
#   - For structurally straightforward loci (e.g., 2q13), graph-based decomposition alone
#     resolves homologous blocks (see 01-pangenome_annotation/haplotype_decomposition).
#   - For complex loci (22q11.2 and 3q29), NUCmer validation and manual curation refine
#     homologous blocks before mapping them onto all assemblies below.
#
# Dependencies: bedtools (v2.31.1), MUMmer (nucmer, show-coords; v4.0.0),
#               minimap2 (v2.30), GNU parallel, python3 (pandas)

set -euo pipefail

# ---- Inputs ----
LOCUS="22q11.2"
BLOCKS_BED="resources/22q11.2_syntenic_blocks.T2T-CHM13.bed"

# External files (edit paths to local copies)
T2T_CHM13_FASTA="/path/to/T2T-CHM13.fasta"
HAP_FASTA_DIR="/path/to/locus_haplotypes"       # <hap>.fasta (complete locus sequences)
HAP_LIST="/path/to/haplotypes.list"             # One haplotype ID per line
REF_HAP_FASTA="/path/to/representative_a.fasta" # Optional pair for NUCmer block refinement
QRY_HAP_FASTA=""                                # Set to run pairwise NUCmer validation

# ---- Parameters ----
THREADS=16
NUCMER_MIN_MATCH=100
MAX_DIVERGENCE=0.02
MIN_BLOCK_COV=0.90

# ---- Outputs ----
OUTDIR="results/1-haplotype_characterization/${LOCUS}"
mkdir -p "${OUTDIR}"/{reference,nucmer,paf,filtered}

# 1. Extract reference homologous block sequences and block lengths from T2T-CHM13
REF_BLOCKS_FA="${OUTDIR}/reference/${LOCUS}_blocks.fasta"
BLOCK_LEN_TSV="${OUTDIR}/reference/${LOCUS}_block_lengths.tsv"

awk 'BEGIN { OFS = "\t" } { s = ($5 == "-") ? "-" : "+"; print $1, $2, $3, $4, 0, s }' "${BLOCKS_BED}" \
    | bedtools getfasta -fi "${T2T_CHM13_FASTA}" -bed /dev/stdin -nameOnly -s \
    | sed 's/([+-])$//' > "${REF_BLOCKS_FA}"

awk 'BEGIN { OFS = "\t" } { len = $3 - $2; if (!seen[$4] || len > max[$4]) { seen[$4] = 1; max[$4] = len } }
     END { for (b in max) print b, max[b] }' "${BLOCKS_BED}" > "${BLOCK_LEN_TSV}"

# 2. Optional pairwise NUCmer validation for complex block refinement (SI 4.4)
if [[ -n "${QRY_HAP_FASTA}" ]]; then
    prefix="${OUTDIR}/nucmer/pairwise_validation"
    nucmer --maxmatch -l "${NUCMER_MIN_MATCH}" "${REF_HAP_FASTA}" "${QRY_HAP_FASTA}" --prefix "${prefix}"
    show-coords -H -T "${prefix}.delta" > "${prefix}.nucmer.tsv"
fi

# 3. Map refined homologous blocks onto all haplotype assemblies and filter alignments
export HAP_FASTA_DIR REF_BLOCKS_FA BLOCK_LEN_TSV OUTDIR MAX_DIVERGENCE MIN_BLOCK_COV

parallel -j "${THREADS}" '
    minimap2 -x asm20 --eqx -c --cs -K 500M -k 15 -m 10 -A 1 -B 2 -O2,12 -n2 -g 100 -r 200,100000 -s 1000 \
        "${HAP_FASTA_DIR}/{1}.fasta" "${REF_BLOCKS_FA}" \
        | sort -k8,8n \
        > "${OUTDIR}/paf/{1}.blocks.paf"

    python3 scripts/population_haplotype_analysis/haplotype_characterization/2-filter_block_alignments.py \
        "${OUTDIR}/paf/{1}.blocks.paf" \
        "${BLOCK_LEN_TSV}" \
        --hap "{1}" \
        --max-div "${MAX_DIVERGENCE}" \
        --min-cov "${MIN_BLOCK_COV}" \
        > "${OUTDIR}/filtered/{1}.blocks.filtered.tsv"
' :::: "${HAP_LIST}"

echo "Done. Block alignments and filtered haplotype annotations written to ${OUTDIR}"
