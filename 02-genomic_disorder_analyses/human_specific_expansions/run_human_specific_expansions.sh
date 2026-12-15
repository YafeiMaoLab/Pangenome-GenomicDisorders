#!/usr/bin/env bash
#
# Main pipeline for detecting and validating human-specific sequence expansions
# across genomic disorder (GD) loci on T2T-CHM13.
#
# Pipeline:
#   1. 36-mer pseudo-read mapping & per-base depth (scripts/1-pseudoreads_coverage_calc.sh)
#   2. 100-bp windowed baseline-corrected log2(H/C) ratio (scripts/2-coverage_ratio_calc.py)
#   3. MAD-based candidate calling & >10 kb collection (scripts/3-candidates_call.py)
#   4. Cross-species minimap2 alignment & coverage validation (scripts/4-copy_numbers_calc.py)
#   5. Merge human/chimp/gorilla results, filter validated expansions, and intersect with GD breakpoints
#
# Note: Two large pericentromeric loci (1p12-p11.2--1q21.1-q21.2 and 15q11.2-q13.3)
# use the same 4 scripts after centromeric/satellite sequence masking (bedtools maskfasta).
#
# Dependencies: seqkit, mrsfast (v3.4.2), samtools (v1.22.1), bedtools (v2.31.1),
#               minimap2 (v2.30), GNU parallel, python3 (numpy, pandas)

set -euo pipefail

# ---- Inputs ----
LOCI_LIST="resources/126_syntenic_loci.id.list"
HUMAN_SYN_BED="resources/disease_regions.126_syntenic.human.bed"
BREAKPOINTS_500KB="resources/430_GD_breakpoints_500kb.T2T-CHM13.bed"

# External reference files (edit paths to local copies)
SYNTENIC_FASTA_DIR="/path/to/syntenic_fasta"          # <region>_extend.{human,chimp,gorilla}.fasta
T2T_CHM13_FASTA="/path/to/T2T-CHM13.fasta"            # T2T-CHM13 reference genome FASTA
TRF_MASK_BED="/path/to/T2T-CHM13.TRF.merged.bed"      # T2T-CHM13 simple repeats (TRF) BED
RM_MASK_BED="/path/to/T2T-CHM13.RepeatMasker.merged.bed"  # T2T-CHM13 RepeatMasker BED

# ---- Parameters ----
JOBS=20
MRSFAST_THREADS=4
MIN_CANDIDATE_LEN=10000
MIN_HUMAN_COV=1.5
MAX_HUMAN_COV=5.0
MIN_HC_DIFF=0.5

# ---- Outputs ----
OUTDIR="results"
COV_DIR="${OUTDIR}/1-pseudoreads_coverage"
CAND_DIR="${OUTDIR}/2-HSD_candidates"
ALN_DIR="${OUTDIR}/3-HSD_alignments"
MERGED_DIR="${OUTDIR}/4-merged_results"

mkdir -p "${COV_DIR}" "${CAND_DIR}" "${ALN_DIR}" "${MERGED_DIR}"

# Standard loci list (pericentromeric loci handled separately after satellite masking)
STD_LOCI="${OUTDIR}/standard_loci.id.list"
grep -F -v -e "1p12-p11.2--1q21.1-q21.2" -e "15q11.2-q13.3" "${LOCI_LIST}" > "${STD_LOCI}"

# ------------------------------------------------------------
# 1. Index human locus FASTAs and run 36-mer mrsFAST mapping
# ------------------------------------------------------------
echo "[1/5] Building mrsFAST indices and computing 36-mer depth..."
parallel -j "${JOBS}" \
    "[[ -f \"${SYNTENIC_FASTA_DIR}/{1}_extend.human.fasta.index\" ]] || mrsfast --index \"${SYNTENIC_FASTA_DIR}/{1}_extend.human.fasta\"" \
    :::: "${STD_LOCI}"

parallel -j "${JOBS}" \
    "bash scripts/1-pseudoreads_coverage_calc.sh {1} {2} \"${HUMAN_SYN_BED}\" \"${SYNTENIC_FASTA_DIR}\" \"${COV_DIR}\" \"${MRSFAST_THREADS}\"" \
    :::: "${STD_LOCI}" ::: chimp human

# ------------------------------------------------------------
# 2. Compute 100-bp windowed normalized log2(human/chimp) ratio
# ------------------------------------------------------------
echo "[2/5] Computing 100-bp normalized coverage ratios..."
parallel -j "${JOBS}" "
    mkdir -p \"${CAND_DIR}/{1}\"
    python3 scripts/2-coverage_ratio_calc.py \
        --human \"${COV_DIR}/{1}/coverage/{1}.human.k36-s1-e2.depth.bedGraph\" \
        --chimp \"${COV_DIR}/{1}/coverage/{1}.chimp.k36-s1-e2.depth.bedGraph\" \
        --repeat-bed \"${TRF_MASK_BED}\" \
        --repeat-bed \"${RM_MASK_BED}\" \
        -o \"${CAND_DIR}/{1}/{1}.k36-s1-e2.depth\"
" :::: "${STD_LOCI}"

# ------------------------------------------------------------
# 3. Call candidates and aggregate >10 kb intervals
# ------------------------------------------------------------
echo "[3/5] Calling expansion candidates..."
parallel -j "${JOBS}" "
    python3 scripts/3-candidates_call.py \
        -i \"${CAND_DIR}/{1}/{1}.k36-s1-e2.depth.tsv\" \
        -o \"${CAND_DIR}/{1}/{1}.k36-s1-e2\"
" :::: "${STD_LOCI}"

# Collect all >10 kb candidates across loci
ALL_CAND_10KB="${CAND_DIR}/all_HSD_candidates_10kb.bed"
LOCI_WITH_10KB="${CAND_DIR}/loci_with_HSD_candidates_10kb.id.list"

: > "${ALL_CAND_10KB}"
while read -r locus; do
    bed="${CAND_DIR}/${locus}/${locus}.k36-s1-e2.candidates.bed"
    [[ -s "${bed}" ]] || continue
    awk -v id="${locus}" -v minlen="${MIN_CANDIDATE_LEN}" '
        BEGIN { OFS = "\t" }
        ($3 - $2) > minlen { print $1, $2, $3, id "#" $4 }
    ' "${bed}" >> "${ALL_CAND_10KB}"
done < "${STD_LOCI}"

awk -F'[\t#]' '{print $4}' "${ALL_CAND_10KB}" | sort -u > "${LOCI_WITH_10KB}"

# ------------------------------------------------------------
# 4. Cross-species minimap2 alignment and coverage validation
# ------------------------------------------------------------
echo "[4/5] Aligning >10 kb candidates to human, chimp, and gorilla..."
parallel -j 10 "
    mkdir -p \"${ALN_DIR}/{1}\"
    bedtools getfasta \
        -fi \"${T2T_CHM13_FASTA}\" \
        -bed <(awk -v id=\"{1}\" -v minlen=\"${MIN_CANDIDATE_LEN}\" 'BEGIN{OFS=\"\t\"} (\$3-\$2)>minlen {\$4=id\"#\"\$4; print}' \"${CAND_DIR}/{1}/{1}.k36-s1-e2.candidates.bed\") \
        -nameOnly \
        > \"${ALN_DIR}/{1}/{1}.HSD_candidates.fasta\"

    for sp in human chimp gorilla; do
        minimap2 -x asm20 -c --cs --eqx -p 0.2 \
            \"${SYNTENIC_FASTA_DIR}/{1}_extend.\${sp}.fasta\" \
            \"${ALN_DIR}/{1}/{1}.HSD_candidates.fasta\" \
            > \"${ALN_DIR}/{1}/{1}.HSD_candidates.aln.\${sp}.paf\"
    done
" :::: "${LOCI_WITH_10KB}"

parallel -j 10 "
    python3 scripts/4-copy_numbers_calc.py \
        --fasta \"${ALN_DIR}/{1}/{1}.HSD_candidates.fasta\" \
        --human-paf \"${ALN_DIR}/{1}/{1}.HSD_candidates.aln.human.paf\" \
        --qry-paf \"${ALN_DIR}/{1}/{1}.HSD_candidates.aln.{2}.paf\" \
        --qry-name {2} \
        --min-length \"${MIN_CANDIDATE_LEN}\" \
        -o \"${ALN_DIR}/{1}/{1}.human-vs-{2}\"
" :::: "${LOCI_WITH_10KB}" ::: chimp gorilla

# ------------------------------------------------------------
# 5. Merge species coverage, filter expansions, and intersect breakpoints
# ------------------------------------------------------------
echo "[5/5] Merging validation tables and filtering human-specific expansions..."
MERGED_TSV="${MERGED_DIR}/HSD_candidates.coverage.tsv"
VALIDATED_TSV="${MERGED_DIR}/HSD_validated.H1.5-5_HC0.5.tsv"
VALIDATED_BED="${MERGED_DIR}/HSD_validated.H1.5-5_HC0.5.bed"
BP_EXPANDED_BED="${MERGED_DIR}/HSD_validated.breakpoints_500kb.bed"

awk '
    BEGIN {
        OFS = "\t"
        print "HSD", "length", "human_coverage", "chimp_coverage", "gorilla_coverage", "chimp_difference", "gorilla_difference"
    }
    FNR == 1 { next }
    FILENAME ~ /human-vs-chimp\.coverage\.tsv$/ {
        len[$1] = $2; human[$1] = $5; chimp[$1] = $8; chimp_diff[$1] = $9
        order[++n] = $1
        next
    }
    FILENAME ~ /human-vs-gorilla\.coverage\.tsv$/ {
        gorilla[$1] = $8; gorilla_diff[$1] = $9
    }
    END {
        for (i = 1; i <= n; i++) {
            id = order[i]
            print id, len[id], human[id], chimp[id], gorilla[id], chimp_diff[id], gorilla_diff[id]
        }
    }
' "${ALN_DIR}"/*/*.human-vs-chimp.coverage.tsv "${ALN_DIR}"/*/*.human-vs-gorilla.coverage.tsv \
> "${MERGED_TSV}"

# Retain candidates with 1.5 <= human_coverage <= 5.0 and human - chimp >= 0.5
awk -v hmin="${MIN_HUMAN_COV}" -v hmax="${MAX_HUMAN_COV}" -v diff="${MIN_HC_DIFF}" \
    'BEGIN { OFS = "\t" } NR == 1 || ($3 >= hmin && $3 <= hmax && $6 >= diff)' \
    "${MERGED_TSV}" > "${VALIDATED_TSV}"

# Map validated candidate IDs back to genomic coordinates
awk '
    BEGIN { FS = OFS = "\t" }
    NR == FNR { if (FNR > 1) keep[$1] = 1; next }
    ($4 in keep) { print }
' "${VALIDATED_TSV}" "${ALL_CAND_10KB}" \
| sort -k1,1V -k2,2n > "${VALIDATED_BED}"

# Keep validated expansions within +/-500 kb of GD breakpoints
bedtools intersect -a "${VALIDATED_BED}" -b "${BREAKPOINTS_500KB}" -u > "${BP_EXPANDED_BED}"

echo "Done. Final breakpoint-associated expansions written to ${BP_EXPANDED_BED}"
