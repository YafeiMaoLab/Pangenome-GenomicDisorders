#!/usr/bin/env bash
#
# Extract APOBEC3 flanking sequences (APOBEC3_block1 and APOBEC3_block5-block9)
# from human and chimpanzee genome assemblies and align with MAFFT (SI 2.5.2).
#
# Dependencies: samtools (v1.16), minimap2, bedtools, mafft (v7.525), GNU parallel

set -euo pipefail

# ---- Inputs ----
# Single-line flanking intervals on T2T-CHM13 (SI 2.5.2)
FLANK1_BED_LINE="chr22\t39419986\t39432667\tREF.T2T-CHM13.flank1"
FLANK2_BED_LINE="chr22\t39462633\t39600073\tREF.T2T-CHM13.flank2"

# External files (edit paths to local copies)
T2T_CHM13_FASTA="/path/to/T2T-CHM13.fasta"
T2T_CHM13_MASKED_FASTA="/path/to/T2T-CHM13.TE_TR_hardmasked.fasta"  # TE & TR masked as N
CHIMP_FASTA="/path/to/chimpanzee.pri.fasta"
ASSEMBLY_DIR="/path/to/assemblies"                                  # <hap>.fa
SELECTED_HAPS_TSV="/path/to/APOBEC3.selected_haps.tsv"              # hap<TAB>hap_type<TAB>superpop

# ---- Parameters ----
THREADS=32
PARALLEL_JOBS=10

# ---- Outputs ----
OUTDIR="results/2-evolutionary_analysis"
mkdir -p "${OUTDIR}"/{0-sequences/references,0-sequences/paf,1-msa}

extract_and_align() {
    local seg="$1"
    local bed_line="$2"
    local seg_bed="${OUTDIR}/0-sequences/references/${seg}.bed"
    local ref_fa="${OUTDIR}/0-sequences/references/T2T-CHM13.${seg}.fasta"
    local masked_ref_fa="${OUTDIR}/0-sequences/references/T2T-CHM13.${seg}.hardmasked.fasta"

    printf "${bed_line}\n" > "${seg_bed}"
    bedtools getfasta -fi "${T2T_CHM13_FASTA}" -bed "${seg_bed}" -nameOnly > "${ref_fa}"
    bedtools getfasta -fi "${T2T_CHM13_MASKED_FASTA}" -bed "${seg_bed}" -nameOnly > "${masked_ref_fa}"

    # Extract chimpanzee orthologous flanking sequence
    minimap2 -x asm20 --eqx -c --cs -t "${THREADS}" "${CHIMP_FASTA}" "${ref_fa}" \
        | awk -v s="${seg}" 'BEGIN { OFS = "\t" } { print $6, $8, $9, "outgroup.chimpanzee." s, ".", $5 }' \
        | bedtools getfasta -fi "${CHIMP_FASTA}" -bed /dev/stdin -nameOnly -s \
        | sed 's/([+-])$//' > "${OUTDIR}/0-sequences/chimpanzee.${seg}.fasta"

    # Extract human population flanking sequences
    export ASSEMBLY_DIR ref_fa OUTDIR seg
    parallel -j "${PARALLEL_JOBS}" --colsep '\t' '
        minimap2 -x asm20 --eqx --cs -c -t 4 "${ASSEMBLY_DIR}/{1}.fa" "${ref_fa}" \
            > "${OUTDIR}/0-sequences/paf/{1}.${seg}.paf"
    ' :::: "${SELECTED_HAPS_TSV}"

    local haps_fa="${OUTDIR}/0-sequences/human_haps.${seg}.fasta"
    : > "${haps_fa}"
    while IFS=$'\t' read -r hap hap_type superpop _; do
        awk -v label="${hap_type}.${superpop}.${hap}.${seg}" 'BEGIN { OFS = "\t" } { print $6, $8, $9, label, ".", $5 }' \
            "${OUTDIR}/0-sequences/paf/${hap}.${seg}.paf" \
            | bedtools getfasta -fi "${ASSEMBLY_DIR}/${hap}.fa" -bed /dev/stdin -nameOnly -s \
            | sed 's/([+-])$//' >> "${haps_fa}"
    done < "${SELECTED_HAPS_TSV}"

    # Run MAFFT multiple sequence alignment
    local combined_fa="${OUTDIR}/1-msa/APOBEC3.${seg}.sequences.fasta"
    cat "${ref_fa}" "${OUTDIR}/0-sequences/chimpanzee.${seg}.fasta" "${haps_fa}" > "${combined_fa}"
    mafft --auto --quiet --thread "${THREADS}" "${combined_fa}" > "${OUTDIR}/1-msa/APOBEC3.${seg}.MSA.fasta"
}

extract_and_align "flank1" "${FLANK1_BED_LINE}"
extract_and_align "flank2" "${FLANK2_BED_LINE}"

echo "Done. Flanking MSAs written to ${OUTDIR}/1-msa/"
