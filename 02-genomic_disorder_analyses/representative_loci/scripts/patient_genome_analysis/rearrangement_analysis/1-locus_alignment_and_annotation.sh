#!/usr/bin/env bash
#
# Align patient genome assemblies to T2T-CHM13 (and transmitting parental haplotypes),
# localize rearrangement breakpoints, and annotate syntenic SD blocks (SI 4.5.2, 4.6.2, 4.7.2).
#
# Locus coordinates on T2T-CHM13:
#   - 2q13   : chr2:110000000-111200000   (resources/2q13_syntenic_blocks.T2T-CHM13.bed)
#   - 22q11.2: chr22:18600000-22300000    (resources/22q11.2_syntenic_blocks.T2T-CHM13.bed)
#   - 3q29   : chr3:198000000-200600000   (resources/3q29_syntenic_blocks.T2T-CHM13.bed)
#
# Dependencies: minimap2 (v2.30), samtools (v1.22.1), bedtools (v2.31.1), rustybam (v0.1.34)

set -euo pipefail

# ---- Inputs ----
LOCUS="3q29"
LOCUS_REGION="chr3:198000000-200600000"
BLOCKS_BED="resources/3q29_syntenic_blocks.T2T-CHM13.bed"

# External files (edit paths to local copies)
T2T_CHM13_FASTA="/path/to/T2T-CHM13.fasta"
PROBAND_HAP_FASTA="/path/to/proband_rearranged_hap.fasta"
PARENT_DIP_FASTA=""   # Optional: diploid FASTA of transmitting parent (for 3q29 trios)

# ---- Parameters ----
THREADS=16

# ---- Outputs ----
OUTDIR="results/2-rearrangement_analysis/${LOCUS}"
mkdir -p "${OUTDIR}"/{reference,alignments,block_annotation}

# 1. Extract reference locus and syntenic block sequences from T2T-CHM13
REF_LOCUS_FA="${OUTDIR}/reference/T2T-CHM13.${LOCUS}.fasta"
REF_BLOCKS_FA="${OUTDIR}/reference/T2T-CHM13.${LOCUS}_blocks.fasta"
samtools faidx "${T2T_CHM13_FASTA}" "${LOCUS_REGION}" > "${REF_LOCUS_FA}"

# Use 6-column BED with strand where defined ('.' treated as '+')
awk 'BEGIN { OFS = "\t" } { s = ($5 == "-") ? "-" : "+"; print $1, $2, $3, $4, 0, s }' "${BLOCKS_BED}" \
    | bedtools getfasta -fi "${T2T_CHM13_FASTA}" -bed /dev/stdin -nameOnly -s \
    | sed 's/([+-])$//' > "${REF_BLOCKS_FA}"

# 2. Align proband assembly to T2T-CHM13 to localize rearrangement breakpoints (SI 4.5.2, 4.6.2)
minimap2 -a -x asm5 --eqx -c --cs --secondary=no -t "${THREADS}" \
    "${T2T_CHM13_FASTA}" "${PROBAND_HAP_FASTA}" \
    | samtools sort -@ "${THREADS}" -O BAM -o "${OUTDIR}/alignments/proband_vs_T2T-CHM13.bam"
samtools index "${OUTDIR}/alignments/proband_vs_T2T-CHM13.bam"

# Generate SafFire summary table for visual inspection of breakpoint alignments
minimap2 -x asm20 --eqx -c --cs --secondary=no -t "${THREADS}" \
    "${REF_LOCUS_FA}" "${PROBAND_HAP_FASTA}" \
    | rustybam trim-paf \
    | rustybam break-paf --max-size 5000 \
    | rustybam stats --paf \
    > "${OUTDIR}/alignments/proband_vs_T2T-CHM13.saffire.tsv"

# 3. Annotate SD/syntenic block configurations on the patient haplotype
minimap2 -x asm20 -c --cs --eqx -t "${THREADS}" \
    "${PROBAND_HAP_FASTA}" "${REF_BLOCKS_FA}" \
    | sort -k8,8n \
    > "${OUTDIR}/block_annotation/proband.${LOCUS}_blocks.paf"

# 4. Align proband haplotype to transmitting parental haplotypes (SI 4.7.2)
if [[ -n "${PARENT_DIP_FASTA}" ]]; then
    minimap2 -x asm5 -c --cs --eqx --secondary=no -t "${THREADS}" \
        "${PARENT_DIP_FASTA}" "${PROBAND_HAP_FASTA}" \
        > "${OUTDIR}/alignments/proband_vs_parent.asm5.paf"
fi

echo "Done. Alignments and block annotations written to ${OUTDIR}"
