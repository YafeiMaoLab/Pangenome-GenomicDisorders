#!/usr/bin/env bash
#
# Compute short-read per-base depth across mappable intervals of DEL1-DEL3
# and call maximum-likelihood Poisson genotypes per sample (SI 2.5.3).
#
# Variants on T2T-CHM13:
#   - DEL1 (APOBEC3A-APOBEC3B, block2-block4): mappable length = 23,751 bp
#   - DEL2 (APOBEC3_block3, chr22:39434923-39436528): length = 1,605 bp
#   - DEL3 (APOBEC3D-APOBEC3F, block6-block8): mappable length = 13,424 bp
#
# Dependencies: rustybam (rb), GNU parallel, python3 (numpy, scipy)

set -euo pipefail

# ---- Inputs ----
DEL1_BED="resources/DEL1_APOBEC3A_B.mappable.T2T-CHM13.bed"
DEL3_BED="resources/DEL3_APOBEC3D_F.mappable.T2T-CHM13.bed"
DEL2_COORDS="chr22\t39434923\t39436528"

# External files (edit paths to local copies)
BAM_DIR="/path/to/short_reads/bam_aln_T2T-CHM13"       # <sample>.aln.T2T-CHM13.sorted.bam
BG_COV_TSV="/path/to/samples.background_coverage.tsv"  # sample<TAB>genome_wide_depth

# ---- Parameters ----
THREADS=20
DEL1_LEN=23751
DEL2_LEN=1605
DEL3_LEN=13424

# ---- Outputs ----
OUTDIR="results/3-haplotype_inference"
mkdir -p "${OUTDIR}"/{coverage/DEL1,coverage/DEL2,coverage/DEL3,genotypes}

DEL2_BED="${OUTDIR}/DEL2_block3.mappable.T2T-CHM13.bed"
printf "${DEL2_COORDS}\n" > "${DEL2_BED}"

# 1. Compute per-base depth across DEL1, DEL2, and DEL3 mappable regions
run_depth() {
    local var="$1"
    local bed="$2"
    export BAM_DIR OUTDIR var bed

    parallel -j "${THREADS}" --colsep '\t' '
        rustybam nucfreq -b "${bed}" "${BAM_DIR}/{1}.aln.T2T-CHM13.sorted.bam" \
            | awk '\''BEGIN { OFS = "\t" } $1 !~ /^#/ { print $1, $2, $4 + $5 + $6 + $7 }'\'' \
            > "${OUTDIR}/coverage/${var}/{1}.${var}.coverage.bed"
    ' :::: "${BG_COV_TSV}"
}

run_depth "DEL1" "${DEL1_BED}"
run_depth "DEL2" "${DEL2_BED}"
run_depth "DEL3" "${DEL3_BED}"

# 2. Infer maximum-likelihood deletion genotypes with Poisson model
run_genotyper() {
    local var="$1"
    local reg_len="$2"
    local out_tsv="${OUTDIR}/genotypes/${var}.genotyping.tsv"

    : > "${out_tsv}"
    while IFS=$'\t' read -r sample bg_cov; do
        python3 scripts/haplotype_inference/2-poisson_genotyper.py \
            "${OUTDIR}/coverage/${var}/${sample}.${var}.coverage.bed" \
            --sample "${sample}" \
            --type DEL \
            --background-cov "${bg_cov}" \
            --region-length "${reg_len}"
    done < "${BG_COV_TSV}" | LC_COLLATE=C sort -k1,1 > "${out_tsv}"
}

run_genotyper "DEL1" "${DEL1_LEN}"
run_genotyper "DEL2" "${DEL2_LEN}"
run_genotyper "DEL3" "${DEL3_LEN}"

echo "Done. Deletion genotypes written to ${OUTDIR}/genotypes/"
