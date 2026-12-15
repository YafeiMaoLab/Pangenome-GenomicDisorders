#!/usr/bin/env bash
#
# Characterize the maternal chromosome 3 pericentric inversion breakpoints and
# transfer breakpoint gene annotations (ITPR1: NM_001378452.1; NLGN1: NM_001365925.2)
# onto the inverted maternal haplotype (SI Section 5.1; Fig. 6b-c).
#
# Dependencies: minimap2 (v2.30), samtools, liftoff (v1.6.3), gffread, bedtools

set -euo pipefail

# ---- Inputs ----
T2T_CHM13_CHR3_FASTA="/path/to/T2T-CHM13.chr3.fasta"
MATERNAL_INV_CHR3_FASTA="/path/to/maternal_chr3_inv.fasta"
DISRUPTED_GENES_GFF="/path/to/ITPR1_NLGN1.T2T-CHM13.gff"   # ITPR1 (NM_001378452.1) & NLGN1 (NM_001365925.2)

# ---- Parameters ----
THREADS=16

# ---- Outputs ----
OUTDIR="results/3-inversion_recombination/1-maternal_inversion"
mkdir -p "${OUTDIR}"/{breakpoints,gene_annotation}

# 1. Align inverted maternal chr3 to T2T-CHM13 chr3 to localize inversion breakpoints
minimap2 -a -x asm20 -c --cs --eqx -t "${THREADS}" \
    "${MATERNAL_INV_CHR3_FASTA}" "${T2T_CHM13_CHR3_FASTA}" \
    | samtools sort -@ "${THREADS}" -O BAM -o "${OUTDIR}/breakpoints/T2T-CHM13_vs_maternal_inv.bam"
samtools index "${OUTDIR}/breakpoints/T2T-CHM13_vs_maternal_inv.bam"

# 2. Transfer gene annotations with Liftoff (v1.6.3)
liftoff -g "${DISRUPTED_GENES_GFF}" -copies -polish -p "${THREADS}" \
    -o "${OUTDIR}/gene_annotation/maternal_inv.liftoff.gff" \
    -u "${OUTDIR}/gene_annotation/maternal_inv.unmapped.txt" \
    -dir "${OUTDIR}/gene_annotation/liftoff_tmp" \
    "${MATERNAL_INV_CHR3_FASTA}" "${T2T_CHM13_CHR3_FASTA}"

# 3. Align reference transcript and CDS sequences with minimap2 splice mode (SI 5.1)
gffread "${DISRUPTED_GENES_GFF}" -g "${T2T_CHM13_CHR3_FASTA}" \
    -w "${OUTDIR}/gene_annotation/disrupted_genes.transcript.fasta"
gffread "${DISRUPTED_GENES_GFF}" -g "${T2T_CHM13_CHR3_FASTA}" \
    -x "${OUTDIR}/gene_annotation/disrupted_genes.CDS.fasta"

for seq_type in transcript CDS; do
    bam="${OUTDIR}/gene_annotation/disrupted_genes.${seq_type}_vs_maternal_inv.bam"
    minimap2 -a -x splice:hq -Y --secondary=yes --cs --eqx --MD -u f -t "${THREADS}" \
        "${MATERNAL_INV_CHR3_FASTA}" \
        "${OUTDIR}/gene_annotation/disrupted_genes.${seq_type}.fasta" \
        | samtools sort -@ "${THREADS}" -O BAM -o "${bam}"
    samtools index "${bam}"
    bedtools bamtobed -bed12 -i "${bam}" \
        > "${OUTDIR}/gene_annotation/disrupted_genes.${seq_type}_vs_maternal_inv.bed12"
done

echo "Done. Inversion alignments and gene annotations written to ${OUTDIR}"
