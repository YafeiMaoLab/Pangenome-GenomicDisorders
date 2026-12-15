#!/usr/bin/env bash
#
# Reconstruct maximum-likelihood phylogenies of the 3q29 subbubble-2 deletion across
# human and great ape (chimpanzee, gorilla, orangutan) haplotypes using five
# non-overlapping 20-kb windows each from upstream (synmid1) and downstream (synmid2)
# unique syntenic regions (SI Section 4.7.3; Fig. 5c).
#
# Dependencies: bedtools (v2.31.1), minimap2 (v2.30), mafft (v7.526),
#               trimal (v1.5), iqtree2 (v2.4.0)

set -euo pipefail

# ---- Inputs ----
# Reference haplotype carrying complete synmid1/synmid2 flanks and 4-column BED of the
# ten 20-kb windows (5 in synmid1 + 5 in synmid2: chrom, start, end, window_id)
REF_HAP_FASTA="/path/to/reference_3q29_hap.fasta"
WINDOWS_BED="/path/to/3q29_synmid_10x20kb_windows.bed"

# Directory of human & great ape 3q29 locus sequences (<hap_id>.3q29.fasta)
SEQ_DIR="/path/to/human_and_great_ape_3q29_fastas"

# ---- Parameters ----
THREADS=8
BOOTSTRAPS=1000

# ---- Outputs ----
OUTDIR="results/2-evolutionary_phylogeny/3q29_subbubble2"
mkdir -p "${OUTDIR}"

while IFS=$'\t' read -r chrom start end win_id _; do
    [[ -z "${chrom}" || "${chrom}" == \#* ]] && continue
    wdir="${OUTDIR}/${win_id}"
    mkdir -p "${wdir}"

    # 1. Extract 20-kb query window from reference haplotype
    printf "%s\t%s\t%s\t%s\n" "${chrom}" "${start}" "${end}" "${win_id}" \
        | bedtools getfasta -fi "${REF_HAP_FASTA}" -bed /dev/stdin -nameOnly \
        > "${wdir}/ref.${win_id}.fasta"

    # 2. Extract orthologous window sequences across human and great ape haplotypes
    : > "${wdir}/human_great_ape.${win_id}.fasta"
    for fa in "${SEQ_DIR}"/*.fasta; do
        hap="$(basename "${fa}" .fasta)"
        minimap2 -x asm20 --eqx -c --cs -K 500M -k 15 -m 10 -A 1 -B 2 -O2,12 -n2 -g 100 -r 200,100000 -s 1000 \
            "${fa}" "${wdir}/ref.${win_id}.fasta" 2>/dev/null \
            | awk -v label="${hap}.${win_id}" 'BEGIN { OFS = "\t" } NR == 1 { print $6, $8, $9, label, ".", $5 }' \
            | bedtools getfasta -fi "${fa}" -bed /dev/stdin -nameOnly -s \
            | sed 's/([+-])$//' \
            >> "${wdir}/human_great_ape.${win_id}.fasta"
    done

    # 3. Multiple-sequence alignment, automated trimming, and IQ-TREE2 ML reconstruction
    mafft --auto --quiet --thread "${THREADS}" "${wdir}/human_great_ape.${win_id}.fasta" \
        > "${wdir}/human_great_ape.${win_id}.MSA.fasta"

    trimal -in "${wdir}/human_great_ape.${win_id}.MSA.fasta" \
        -out "${wdir}/human_great_ape.${win_id}.MSA.trimal.fasta" \
        -automated1

    iqtree2 -s "${wdir}/human_great_ape.${win_id}.MSA.trimal.fasta" \
        -m MFP -B "${BOOTSTRAPS}" -redo -T "${THREADS}" \
        --prefix "${wdir}/human_great_ape.${win_id}"
done < "${WINDOWS_BED}"

echo "Done. Per-window 3q29 phylogenies written to ${OUTDIR}"
