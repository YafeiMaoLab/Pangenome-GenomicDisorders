#!/usr/bin/env bash
#
# Extract syntenic sequences across population haplotype assemblies for 17 GD loci on T2T-CHM13.
#
# Pipeline (SI Section 3.3.1):
#   1. Generate per-locus extended and flanking BEDs from resources table
#   2. Subset whole-genome PAFs with rustybam liftover and split alignments at assembly gaps
#   3. Evaluate assembly completeness and call syntenic coordinates (scripts/2-call_syntenic_regions.py)
#   4. Aggregate passing haplotypes per locus and extract strand-oriented FASTA sequences
#
# Dependencies: rustybam (rb, v0.1.34), bedtools (v2.31.1), GNU parallel, python3

set -euo pipefail

# ---- Inputs ----
REGIONS_TSV="resources/17_GD_loci.reference_regions.T2T-CHM13.tsv"

# External files (edit paths to local copies)
HAP_LIST="/path/to/908_haps.id.list"                 # One haplotype ID per line
PAF_DIR="/path/to/aligned_assemblies/T2T-CHM13/paf"  # <hap>.asm5_non-secondary.paf
NONGAP_DIR="/path/to/non-gaps_bed"                   # <hap>.non-gaps.bed (non-N intervals)
ASSEMBLY_DIR="/path/to/assemblies"                   # <hap>.fasta

# ---- Parameters ----
THREADS=16

# ---- Outputs ----
OUTDIR="results/population_syntenic_regions"
BED_DIR="${OUTDIR}/0-region_beds"
SUB_DIR="${OUTDIR}/1-subsetted_paf"
GAP_DIR="${OUTDIR}/2-gapped_paf"
SYN_DIR="${OUTDIR}/3-syntenic_regions"
FINAL_DIR="${OUTDIR}/4-final_results"

mkdir -p "${BED_DIR}" "${SUB_DIR}" "${GAP_DIR}" "${SYN_DIR}"/{metrics,coords} "${FINAL_DIR}"/{pass,inconsistent,sequences}

# ------------------------------------------------------------
# 1. Generate per-locus extend, flank1, and flank2 BED files
# ------------------------------------------------------------
echo "[1/4] Generating per-locus reference BED files..."
LOCI_LIST="${BED_DIR}/loci.id.list"
awk -v out="${BED_DIR}" '
    BEGIN { FS = OFS = "\t" }
    NR == 1 { next }
    {
        id = $1; chr = $2; cs = $3; ce = $4; es = $5; ee = $6
        print chr, es, ee, id "_extend" > (out "/" id "_extend.bed")
        print chr, es, cs, id "_flank1" > (out "/" id "_flank1.bed")
        print chr, ce, ee, id "_flank2" > (out "/" id "_flank2.bed")
        print id
    }
' "${REGIONS_TSV}" > "${LOCI_LIST}"

# ------------------------------------------------------------
# 2. Subset whole-genome PAFs and split at assembly N-gaps
# ------------------------------------------------------------
echo "[2/4] Subsetting PAFs and splitting alignments at assembly gaps..."
export BED_DIR SUB_DIR GAP_DIR PAF_DIR NONGAP_DIR LOCI_LIST

process_hap_paf() {
    local hap="$1"
    local paf="${PAF_DIR}/${hap}.asm5_non-secondary.paf"
    local nongap="${NONGAP_DIR}/${hap}.non-gaps.bed"

    : > "${GAP_DIR}/${hap}.extend.gapped.paf.tsv"
    : > "${GAP_DIR}/${hap}.flank1.gapped.paf.tsv"
    : > "${GAP_DIR}/${hap}.flank2.gapped.paf.tsv"

    while read -r region; do
        local ext_paf="${SUB_DIR}/${hap}.${region}_extend.paf"
        rb liftover "${paf}" -b "${BED_DIR}/${region}_extend.bed" | sort -k8,8n > "${ext_paf}"

        rb liftover "${ext_paf}" -b "${nongap}" -q \
            | awk -v r="${region}" 'BEGIN { OFS = "\t" } { print r, $0 }' \
            >> "${GAP_DIR}/${hap}.extend.gapped.paf.tsv"

        for f in flank1 flank2; do
            rb liftover "${ext_paf}" -b "${BED_DIR}/${region}_${f}.bed" \
                | rb liftover /dev/stdin -b "${nongap}" -q \
                | awk -v r="${region}" 'BEGIN { OFS = "\t" } { print r, $0 }' \
                >> "${GAP_DIR}/${hap}.${f}.gapped.paf.tsv"
        done

        rm -f "${ext_paf}"
    done < "${LOCI_LIST}"
}
export -f process_hap_paf

parallel -j "${THREADS}" process_hap_paf {} :::: "${HAP_LIST}"

# ------------------------------------------------------------
# 3. Evaluate completeness and call syntenic coordinates
# ------------------------------------------------------------
echo "[3/4] Calling syntenic regions per haplotype..."
parallel -j "${THREADS}" "
    python3 scripts/population_syntenic_regions/2-call_syntenic_regions.py \
        --hap {1} \
        --paf \"${GAP_DIR}/{1}.extend.gapped.paf.tsv\" \
        --flank1-paf \"${GAP_DIR}/{1}.flank1.gapped.paf.tsv\" \
        --flank2-paf \"${GAP_DIR}/{1}.flank2.gapped.paf.tsv\" \
        --regions \"${REGIONS_TSV}\" \
        --out-metrics \"${SYN_DIR}/metrics/{1}.metrics.tsv\" \
        --out-coords \"${SYN_DIR}/coords/{1}.syntenic_regions.tsv\"
" :::: "${HAP_LIST}"

# ------------------------------------------------------------
# 4. Aggregate by locus and extract syntenic FASTA sequences
# ------------------------------------------------------------
echo "[4/4] Aggregating passing haplotypes and extracting sequences..."
ALL_COORDS="${SYN_DIR}/all_haps.syntenic_regions.tsv"
cat "${SYN_DIR}/coords"/*.syntenic_regions.tsv > "${ALL_COORDS}"

while read -r region; do
    pass_tsv="${FINAL_DIR}/pass/${region}.syntenic_regions.tsv"
    inc_tsv="${FINAL_DIR}/inconsistent/${region}.inconsistent.tsv"
    out_fa="${FINAL_DIR}/sequences/${region}_extend.fasta"

    awk -v r="${region}" 'BEGIN { FS = OFS = "\t" } $2 == r && NF > 3' "${ALL_COORDS}" > "${pass_tsv}"
    awk -v r="${region}" 'BEGIN { FS = OFS = "\t" } $2 == r && $3 == "inconsistent"' "${ALL_COORDS}" > "${inc_tsv}"

    : > "${out_fa}"
    while IFS=$'\t' read -r hap _ contig start end strand _; do
        printf "%s\t%s\t%s\t%s.%s_extend\t.\t%s\n" "${contig}" "${start}" "${end}" "${hap}" "${region}" "${strand}" \
            | bedtools getfasta -fi "${ASSEMBLY_DIR}/${hap}.fasta" -bed /dev/stdin -s -nameOnly \
            | sed 's/([+-])$//' >> "${out_fa}"
    done < "${pass_tsv}"
done < "${LOCI_LIST}"

echo "Done. Passing coordinates and FASTA sequences written to ${FINAL_DIR}"
