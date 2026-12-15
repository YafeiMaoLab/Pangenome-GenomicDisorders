#!/usr/bin/env bash
#
# Extract breakpoint sequences from fully resolved population haplotype assemblies
# across the 49 refined breakpoint regions of 17 GD loci on T2T-CHM13.
#
# Pipeline:
#   1. Derive flanking/intervening unique anchor intervals per locus and extract T2T-CHM13 anchor FASTAs
#   2. Align anchor sequences to each haplotype syntenic FASTA with minimap2 (asm20)
#   3. Filter alignments (alen >= 5 kb, MAPQ >= 30), check anchor completeness (qcov >= 0.99),
#      and define haplotype breakpoint coordinates between consecutive anchors
#   4. Extract per-breakpoint multi-haplotype FASTA (PanSN naming, including T2T-CHM13) and .fai index
#
# Dependencies: minimap2 (v2.30), bedtools (v2.31.1), samtools (v1.22.1), GNU parallel, awk

set -euo pipefail

# ---- Inputs ----
BP_BED="resources/17_GD_loci.49_breakpoints.T2T-CHM13.bed"
REF_REGIONS_TSV="resources/17_GD_loci.reference_regions.T2T-CHM13.tsv"

# External files (edit paths to local copies)
SYN_FASTA_DIR="results/population_syntenic_regions/4-final_results/sequences"  # <locus>_extend.fasta
T2T_CHM13_FASTA="/path/to/T2T-CHM13.fasta"                                              # T2T-CHM13 reference FASTA

# ---- Parameters ----
THREADS=16
MIN_ALEN=5000
MIN_QUAL=30
MIN_ANCHOR_COV=0.99

# ---- Outputs ----
OUTDIR="results/breakpoint_diversity/1-breakpoint_fasta"
WORK_DIR="results/breakpoint_diversity/0-anchor_alignment"
mkdir -p "${OUTDIR}" "${WORK_DIR}"

# Extract T2T-CHM13 reference breakpoint sequences
REF_BP_FA="${WORK_DIR}/reference_49_breakpoints.fasta"
bedtools getfasta -fi "${T2T_CHM13_FASTA}" -bed "${BP_BED}" -nameOnly > "${REF_BP_FA}"
samtools faidx "${REF_BP_FA}"

# Process each of the 17 GD loci
awk 'NR > 1 { print $1 "\t" $2 "\t" $5 "\t" $6 }' "${REF_REGIONS_TSV}" | while IFS=$'\t' read -r locus chrom ext_s ext_e; do
    echo "Processing locus: ${locus}"
    loc_dir="${WORK_DIR}/${locus}"
    mkdir -p "${loc_dir}"/{anchors,paf,bed}

    # 1. Derive unique anchor intervals by subtracting locus breakpoints from extended region
    loc_bp_bed="${loc_dir}/${locus}.breakpoints.bed"
    awk -v l="${locus}" 'BEGIN { FS = OFS = "\t" } index($4, l "_BP") == 1' "${BP_BED}" | sort -k2,2n > "${loc_bp_bed}"
    n_bps=$(wc -l < "${loc_bp_bed}")

    anchor_bed="${loc_dir}/anchors/${locus}.anchors.bed"
    printf "%s\t%s\t%s\t%s\n" "${chrom}" "${ext_s}" "${ext_e}" "${locus}" \
        | bedtools subtract -a /dev/stdin -b "${loc_bp_bed}" \
        | sort -k2,2n \
        | awk -v l="${locus}" 'BEGIN { OFS = "\t" } { print $1, $2, $3, l "_anchor" NR }' \
        > "${anchor_bed}"
    n_anchors=$(wc -l < "${anchor_bed}")

    anchor_fa="${loc_dir}/anchors/${locus}.anchors.fasta"
    bedtools getfasta -fi "${T2T_CHM13_FASTA}" -bed "${anchor_bed}" -nameOnly > "${anchor_fa}"

    # 2. Align unique anchors to each haplotype syntenic sequence in the locus
    syn_fa="${SYN_FASTA_DIR}/${locus}_extend.fasta"
    samtools faidx "${syn_fa}"
    hap_list="${loc_dir}/${locus}.hap_seqs.list"
    cut -f1 "${syn_fa}.fai" > "${hap_list}"

    export syn_fa anchor_fa loc_dir MIN_ALEN MIN_QUAL
    parallel -j "${THREADS}" '
        samtools faidx "${syn_fa}" "{1}" > "${loc_dir}/paf/{1}.tmp.fa"
        minimap2 -x asm20 --eqx -c --cs -K 500M -k 15 -m 10 -A 1 -B 2 -O2,12 -n2 -g 100 -r 200,100000 -s 1000 \
            "${loc_dir}/paf/{1}.tmp.fa" "${anchor_fa}" \
            | awk -v alen="${MIN_ALEN}" -v qual="${MIN_QUAL}" '\''BEGIN{OFS="\t"} $11 >= alen && $12 >= qual'\'' \
            | sort -k8,8n > "${loc_dir}/paf/{1}.anchors.paf"
        rm -f "${loc_dir}/paf/{1}.tmp.fa"

        # Summarize anchor boundaries and query coverage on this haplotype
        awk '\''BEGIN { FS = OFS = "\t" }
            {
                q = $1
                if (!(q in qlen)) {
                    qlen[q] = $2; qmin[q] = $3; qmax[q] = $4
                    tname[q] = $6; tmin[q] = $8; tmax[q] = $9
                } else {
                    if ($3 < qmin[q]) qmin[q] = $3
                    if ($4 > qmax[q]) qmax[q] = $4
                    if ($8 < tmin[q]) tmin[q] = $8
                    if ($9 > tmax[q]) tmax[q] = $9
                }
            }
            END {
                for (q in qlen) {
                    qcov = (qmax[q] - qmin[q]) / qlen[q]
                    print q, qlen[q], qmin[q], qmax[q], tname[q], tmin[q], tmax[q], qcov
                }
            }
        '\'' "${loc_dir}/paf/{1}.anchors.paf" | sort -k6,6n > "${loc_dir}/bed/{1}.anchors.bed"
    ' :::: "${hap_list}"

    # 3. Define breakpoint intervals between consecutive anchors for complete haplotypes
    bp_all_bed="${loc_dir}/${locus}.all_haps.breakpoints.bed"
    : > "${bp_all_bed}"
    while read -r seq_id; do
        abed="${loc_dir}/bed/${seq_id}.anchors.bed"
        awk -v n_exp="${n_anchors}" -v mincov="${MIN_ANCHOR_COV}" -v l="${locus}" '
            BEGIN { FS = OFS = "\t"; ok = 1 }
            {
                if ($8 < mincov) ok = 0
                tname[NR] = $5; s[NR] = $6; e[NR] = $7
            }
            END {
                if (NR == n_exp && ok) {
                    for (i = 1; i < NR; i++) {
                        if (s[i + 1] > e[i]) {
                            bp = l "_BP" i
                            print tname[i], e[i], s[i + 1], tname[i] "#" bp
                        }
                    }
                }
            }
        ' "${abed}" >> "${bp_all_bed}"
    done < "${hap_list}"

    # 4. Extract per-breakpoint multi-haplotype FASTA (including T2T-CHM13 reference) and index
    for ((i = 1; i <= n_bps; i++)); do
        bp_id="${locus}_BP${i}"
        out_fa="${OUTDIR}/${bp_id}.PanSN.fasta"
        bp_bed_i="${loc_dir}/${bp_id}.haps.bed"

        awk -v bp="${bp_id}" 'BEGIN { FS = OFS = "\t" } $4 ~ ("#" bp "$")' "${bp_all_bed}" > "${bp_bed_i}"
        samtools faidx "${REF_BP_FA}" "${bp_id}" | sed "s/^>.*/>T2T-CHM13#1#${bp_id}/" > "${out_fa}"
        if [[ -s "${bp_bed_i}" ]]; then
            bedtools getfasta -fi "${syn_fa}" -bed "${bp_bed_i}" -nameOnly >> "${out_fa}"
        fi
        samtools faidx "${out_fa}"
    done
done

echo "Done. Per-breakpoint FASTA and .fai files written to ${OUTDIR}"
