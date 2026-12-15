#!/usr/bin/env bash
#
# Compute short-read depth across mappable non-repetitive intervals of 22q11.2 block 3
# and a diploid single-copy control region, outputting normalized relative coverage
# per sample for modern truth-set and archaic (Denisovan, Neanderthal) genomes (SI 4.6.4).
#
# Dependencies: rustybam (v0.1.34), GNU parallel

set -euo pipefail

# ---- Inputs ----
# External files (edit paths to local copies)
SAMPLE_LIST="/path/to/samples.id.list"           # One sample ID per line
BAM_DIR="/path/to/short_read_bams"               # <sample>.sorted.bam aligned to target reference
BLOCK3_BED="/path/to/block3.mappable.bed"        # Mappable non-repetitive intervals within 22q11.2 block 3
CONTROL_BED="/path/to/control.single_copy.bed"   # Diploid single-copy control intervals

# ---- Parameters ----
THREADS=16

# ---- Outputs ----
OUTDIR="results/3-archaic_copy_number/coverage"
OUT_REL_COV="results/3-archaic_copy_number/samples.block3_relative_coverage.tsv"
mkdir -p "${OUTDIR}"/{block3,control}

export BAM_DIR BLOCK3_BED CONTROL_BED OUTDIR

# 1. Per-base read depth in block 3 and single-copy control regions
parallel -j "${THREADS}" '
    rustybam nucfreq -b "${BLOCK3_BED}" "${BAM_DIR}/{1}.sorted.bam" \
        | awk '\''BEGIN { OFS = "\t" } $1 !~ /^#/ { print $1, $2, $4 + $5 + $6 + $7 }'\'' \
        > "${OUTDIR}/block3/{1}.block3.cov.tsv"

    rustybam nucfreq -b "${CONTROL_BED}" "${BAM_DIR}/{1}.sorted.bam" \
        | awk '\''BEGIN { OFS = "\t" } $1 !~ /^#/ { print $1, $2, $4 + $5 + $6 + $7 }'\'' \
        > "${OUTDIR}/control/{1}.control.cov.tsv"
' :::: "${SAMPLE_LIST}"

# 2. Compute mean depth and control-normalized relative coverage per sample
printf "sample\tcontrol_cov\tblock3_cov\trelative_cov\n" > "${OUT_REL_COV}"
while read -r sample; do
    [[ -z "${sample}" || "${sample}" == \#* ]] && continue
    ctrl_cov=$(awk '{ s += $3; n++ } END { printf "%.6f", (n > 0 ? s / n : 0) }' "${OUTDIR}/control/${sample}.control.cov.tsv")
    blk3_cov=$(awk '{ s += $3; n++ } END { printf "%.6f", (n > 0 ? s / n : 0) }' "${OUTDIR}/block3/${sample}.block3.cov.tsv")
    rel_cov=$(awk -v b="${blk3_cov}" -v c="${ctrl_cov}" 'BEGIN { printf "%.6f", (c > 0 ? b / c : 0) }')
    printf "%s\t%s\t%s\t%s\n" "${sample}" "${ctrl_cov}" "${blk3_cov}" "${rel_cov}" >> "${OUT_REL_COV}"
done < "${SAMPLE_LIST}"

echo "Done. Relative coverage table written to ${OUT_REL_COV}"
