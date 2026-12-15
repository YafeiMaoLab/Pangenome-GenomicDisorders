#!/usr/bin/env bash
#
# Genome-wide enrichment permutation test at genomic disorder (GD) breakpoints on T2T-CHM13.
#
# Metrics:
#   - SD, TR:             Total covered bases (bp) across all 430 breakpoint regions
#   - TE:                 Total overlapping TE feature count across all 430 breakpoint regions
#   - simple_bubbles:     Unique GD clusters overlapping simple bubbles
#   - structural_bubbles: Unique GD clusters overlapping structurally complex bubbles
#
# Dependencies: bedtools (v2.31.1), GNU parallel, awk

set -euo pipefail

# ---- Inputs ----
BREAKPOINTS="results/curation/430_GD_breakpoints_100kb.T2T-CHM13.bed"
CHROM_SIZES="resources/reference/T2T-CHM13.autosomes.chrom.sizes"
EXCLUDE_BED="resources/reference/T2T-CHM13.satellite_exclude.bed"

# Repeat and bubble annotations (download from https://synplotter.sjtu.edu.cn/complex_regions/)
ANNOTATION_DIR="annotations"
SD_BED="${ANNOTATION_DIR}/T2T-CHM13.SD.autosomes.merged.bed"
TR_BED="${ANNOTATION_DIR}/T2T-CHM13.TR.autosomes.merged.bed"
TE_BED="${ANNOTATION_DIR}/T2T-CHM13.TE.autosomes.bed"
SIMPLE_BUB_BED="${ANNOTATION_DIR}/simple_bubbles.T2T-CHM13.bed"
STRUCT_BUB_BED="${ANNOTATION_DIR}/structural_bubbles.T2T-CHM13.bed"

# ---- Parameters ----
N_PERM=10000
THREADS=20

# ---- Outputs ----
OUTDIR="results/enrichment"
OUT_OBSERVED="${OUTDIR}/observed_metrics.tsv"
# Null distributions: ${OUTDIR}/{TE,TR,SD,simple_bubbles,structural_bubbles}.control.txt

mkdir -p "${OUTDIR}"
SHUF_DIR="${OUTDIR}/tmp_shuffle"
mkdir -p "${SHUF_DIR}"
trap 'rm -rf "${SHUF_DIR}"' EXIT

LAST_IDX=$((N_PERM - 1))

# 1. Generate length-matched random breakpoint sets excluding satellite regions
echo "[1/3] Generating ${N_PERM} shuffled breakpoint sets..."
parallel -j "${THREADS}" \
    "bedtools shuffle -i \"${BREAKPOINTS}\" -g \"${CHROM_SIZES}\" -excl \"${EXCLUDE_BED}\" > \"${SHUF_DIR}/shuffle_{}.bed\"" \
    ::: $(seq 0 "${LAST_IDX}")

# 2. Compute observed metrics across all 5 features
echo "[2/3] Computing observed metrics..."
OBS_TE=$(bedtools coverage -a "${BREAKPOINTS}" -b "${TE_BED}" | awk '{s += $(NF-3)} END {printf "%.0f", s}')
OBS_TR=$(bedtools coverage -a "${BREAKPOINTS}" -b "${TR_BED}" | awk '{s += $(NF-2)} END {printf "%.0f", s}')
OBS_SD=$(bedtools coverage -a "${BREAKPOINTS}" -b "${SD_BED}" | awk '{s += $(NF-2)} END {printf "%.0f", s}')
OBS_SIMPLE=$(bedtools intersect -a "${BREAKPOINTS}" -b "${SIMPLE_BUB_BED}" -u | cut -f5 | sort -u | wc -l | awk '{print $1}')
OBS_STRUCT=$(bedtools intersect -a "${BREAKPOINTS}" -b "${STRUCT_BUB_BED}" -u | cut -f5 | sort -u | wc -l | awk '{print $1}')

cat << TABLE > "${OUT_OBSERVED}"
feature	observed
TE	${OBS_TE}
TR	${OBS_TR}
SD	${OBS_SD}
simple_bubbles	${OBS_SIMPLE}
structural_bubbles	${OBS_STRUCT}
TABLE

# 3. Compute permuted null distributions
echo "[3/3] Computing null distributions across ${N_PERM} permutations..."

# TE: total overlapping feature count
parallel -j "${THREADS}" -k \
    "bedtools coverage -a \"${SHUF_DIR}/shuffle_{}.bed\" -b \"${TE_BED}\" | awk '{s += \$(NF-3)} END {printf \"%.0f\n\", s}'" \
    ::: $(seq 0 "${LAST_IDX}") \
    > "${OUTDIR}/TE.control.txt"

# TR: total covered base pairs
parallel -j "${THREADS}" -k \
    "bedtools coverage -a \"${SHUF_DIR}/shuffle_{}.bed\" -b \"${TR_BED}\" | awk '{s += \$(NF-2)} END {printf \"%.0f\n\", s}'" \
    ::: $(seq 0 "${LAST_IDX}") \
    > "${OUTDIR}/TR.control.txt"

# SD: total covered base pairs
parallel -j "${THREADS}" -k \
    "bedtools coverage -a \"${SHUF_DIR}/shuffle_{}.bed\" -b \"${SD_BED}\" | awk '{s += \$(NF-2)} END {printf \"%.0f\n\", s}'" \
    ::: $(seq 0 "${LAST_IDX}") \
    > "${OUTDIR}/SD.control.txt"

# Simple bubbles: unique GD clusters with overlapping breakpoints
parallel -j "${THREADS}" -k \
    "bedtools intersect -a \"${SHUF_DIR}/shuffle_{}.bed\" -b \"${SIMPLE_BUB_BED}\" -u | cut -f5 | sort -u | wc -l | awk '{print \$1}'" \
    ::: $(seq 0 "${LAST_IDX}") \
    > "${OUTDIR}/simple_bubbles.control.txt"

# Structural bubbles: unique GD clusters with overlapping breakpoints
parallel -j "${THREADS}" -k \
    "bedtools intersect -a \"${SHUF_DIR}/shuffle_{}.bed\" -b \"${STRUCT_BUB_BED}\" -u | cut -f5 | sort -u | wc -l | awk '{print \$1}'" \
    ::: $(seq 0 "${LAST_IDX}") \
    > "${OUTDIR}/structural_bubbles.control.txt"

echo "Done. Results written to ${OUTDIR}"
