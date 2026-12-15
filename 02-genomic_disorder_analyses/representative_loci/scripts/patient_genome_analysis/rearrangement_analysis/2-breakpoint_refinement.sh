#!/usr/bin/env bash
#
# Refine microdeletion or microduplication breakpoints using local MAFFT alignments
# and haplotype-informative SNV transitions between proband and parental/paralogous
# breakpoint regions (SI Section 4.7.2).
#
# Usage context:
#   - 3q29 microdeletion (recurrent / non-recurrent): compare proband deletion junction
#     against proximal (BP1) and distal (BP2) breakpoint regions from parental haplotype(s).
#   - 3q29 microduplication: compare recombinant junction (bp-rec) against duplicated
#     paralogous breakpoint regions (bp1 and bp2) within the proband haplotype.
#
# Dependencies: samtools (v1.22.1), mafft (v7.526), minimap2 (v2.30), bcftools

set -euo pipefail

# ---- Inputs ----
# Edit paths and 1-based samtools faidx regions (contig:start-end) for target case
PROBAND_FASTA="/path/to/proband_rearranged_hap.fasta"
PROBAND_BP_REGION="proband_contig:start-end"

SOURCE_FASTA="/path/to/parent_or_proband_hap.fasta"
BP1_REGION="source_contig_1:start-end"   # Proximal breakpoint region (e.g., parent left_bp or hap1_bp1)
BP2_REGION="source_contig_2:start-end"   # Distal breakpoint region (e.g., parent right_bp or hap1_bp2)

# ---- Parameters ----
THREADS=16

# ---- Outputs ----
OUTDIR="results/2-rearrangement_analysis/breakpoint_refinement"
mkdir -p "${OUTDIR}"/{fasta,msa,snvs}

# 1. Extract proband junction and source breakpoint sequences
samtools faidx "${PROBAND_FASTA}" "${PROBAND_BP_REGION}" \
    | sed '1s/^>.*/>proband_junction/' > "${OUTDIR}/fasta/proband_junction.fasta"
samtools faidx "${SOURCE_FASTA}" "${BP1_REGION}" \
    | sed '1s/^>.*/>source_bp1/' > "${OUTDIR}/fasta/source_bp1.fasta"
samtools faidx "${SOURCE_FASTA}" "${BP2_REGION}" \
    | sed '1s/^>.*/>source_bp2/' > "${OUTDIR}/fasta/source_bp2.fasta"

# 2. Multiple-sequence alignment across junction and source breakpoint intervals
cat "${OUTDIR}/fasta/proband_junction.fasta" \
    "${OUTDIR}/fasta/source_bp1.fasta" \
    "${OUTDIR}/fasta/source_bp2.fasta" \
    > "${OUTDIR}/fasta/breakpoints.combined.fasta"

mafft --auto --quiet --thread "${THREADS}" \
    "${OUTDIR}/fasta/breakpoints.combined.fasta" \
    > "${OUTDIR}/msa/breakpoints.MSA.fasta"

# 3. Call pairwise SNVs against proband junction to trace informative haplotype switches
samtools faidx "${OUTDIR}/fasta/proband_junction.fasta"

for src in source_bp1 source_bp2; do
    bam="${OUTDIR}/snvs/${src}_vs_proband.bam"
    vcf="${OUTDIR}/snvs/${src}_vs_proband.SNVs.vcf.gz"

    minimap2 -a -x asm20 -c --cs --eqx -t "${THREADS}" \
        "${OUTDIR}/fasta/proband_junction.fasta" "${OUTDIR}/fasta/${src}.fasta" \
        | samtools sort -@ "${THREADS}" -O BAM -o "${bam}"
    samtools index "${bam}"

    bcftools mpileup -f "${OUTDIR}/fasta/proband_junction.fasta" -Ou "${bam}" \
        | bcftools call -mv -Ou \
        | bcftools view -v snps -Oz -o "${vcf}"
    bcftools index -t "${vcf}"
done

echo "Done. Breakpoint MSA and informative SNV VCFs written to ${OUTDIR}"
