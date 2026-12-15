#!/usr/bin/env bash
#
# Haplotype-resolved de novo genome assembly of clinical samples (SI Section 4.3).
#
# Supported modes (set MODE below):
#   - hifiasm_trio     : HiFi (+ optional UL-ONT) with parental k-mers (2q13 probands; 3q29 published trio; concomitant del-dup proband)
#   - hifiasm_hic      : HiFi (+ optional UL-ONT) with Hi-C phasing (3q29 parents)
#   - hifiasm_ont_trio : ONT-only simplex assembly with parental k-mers (concomitant del-dup proband; omit -1/-2 for non-trio)
#   - verkko_trio      : HiFi + UL-ONT with parental Merqury hap-mers (3q29 deletion proband)
#   - verkko_hic       : HiFi + UL-ONT with Hi-C phasing (3q29 duplication proband; concomitant del-dup parents)
#   - verkko_patch     : Align UL-ONT reads to Verkko graph via GraphAligner and regenerate curated paths (3q29 duplication proband)
#
# Dependencies: hifiasm (v0.25.0-r726), verkko (v2.2.1), yak, meryl, merqury (hapmers.sh),
#               gfatools, samtools, GraphAligner (v1.0.20)

set -euo pipefail

# ---- Inputs ----
SAMPLE="proband"
MODE="hifiasm_trio"   # hifiasm_trio | hifiasm_hic | hifiasm_ont_trio | verkko_trio | verkko_hic | verkko_patch

# External sequencing reads (edit paths to local files; leave unused inputs empty)
HIFI_READS="/path/to/${SAMPLE}.hifi.fastq.gz"
ONT_READS=""                                  # Optional UL-ONT FASTQ/FASTA for hybrid or ONT-only assembly
HIC_R1="/path/to/${SAMPLE}.hic_R1.fastq.gz"
HIC_R2="/path/to/${SAMPLE}.hic_R2.fastq.gz"
PAT_READS="/path/to/paternal.reads.fastq.gz"  # Parental Illumina or HiFi reads for trio phasing
MAT_READS="/path/to/maternal.reads.fastq.gz"
CHILD_SHORT_READS="/path/to/${SAMPLE}.illumina.fastq.gz"  # For Merqury hap-mers in verkko_trio

# Graph patching inputs (only used when MODE="verkko_patch")
VERKKO_DIR="results/1-genome_assembly/${SAMPLE}_verkko_hic"
CURATED_PATHS_GAF="/path/to/curated_paths.gaf"

# ---- Parameters ----
THREADS=40
TELO_MOTIF="CCCTAA"
MERYL_K=30

# ---- Outputs ----
OUTDIR="results/1-genome_assembly/${SAMPLE}_${MODE}"
mkdir -p "${OUTDIR}"

case "${MODE}" in
    hifiasm_trio)
        mkdir -p "${OUTDIR}/yak"
        yak count -k 31 -b 37 -t "${THREADS}" -o "${OUTDIR}/yak/pat.k31.yak" "${PAT_READS}" "${PAT_READS}"
        yak count -k 31 -b 37 -t "${THREADS}" -o "${OUTDIR}/yak/mat.k31.yak" "${MAT_READS}" "${MAT_READS}"

        UL_OPT=()
        [[ -n "${ONT_READS}" ]] && UL_OPT=(--ul "${ONT_READS}")

        hifiasm -o "${OUTDIR}/${SAMPLE}.asm" -t "${THREADS}" \
            -1 "${OUTDIR}/yak/pat.k31.yak" -2 "${OUTDIR}/yak/mat.k31.yak" \
            --telo-m "${TELO_MOTIF}" "${UL_OPT[@]}" "${HIFI_READS}"

        for hap in hap1 hap2; do
            gfatools gfa2fa "${OUTDIR}/${SAMPLE}.asm.dip.${hap}.p_ctg.gfa" > "${OUTDIR}/${SAMPLE}.${hap}.fasta"
            samtools faidx "${OUTDIR}/${SAMPLE}.${hap}.fasta"
        done
        ;;

    hifiasm_hic)
        UL_OPT=()
        [[ -n "${ONT_READS}" ]] && UL_OPT=(--ul "${ONT_READS}")

        hifiasm -o "${OUTDIR}/${SAMPLE}.asm" -t "${THREADS}" \
            --h1 "${HIC_R1}" --h2 "${HIC_R2}" \
            --telo-m "${TELO_MOTIF}" "${UL_OPT[@]}" "${HIFI_READS}"

        for hap in hap1 hap2; do
            gfatools gfa2fa "${OUTDIR}/${SAMPLE}.asm.hic.${hap}.p_ctg.gfa" > "${OUTDIR}/${SAMPLE}.${hap}.fasta"
            samtools faidx "${OUTDIR}/${SAMPLE}.${hap}.fasta"
        done
        ;;

    hifiasm_ont_trio)
        mkdir -p "${OUTDIR}/yak"
        yak count -k 31 -b 37 -t "${THREADS}" -o "${OUTDIR}/yak/pat.k31.yak" "${PAT_READS}" "${PAT_READS}"
        yak count -k 31 -b 37 -t "${THREADS}" -o "${OUTDIR}/yak/mat.k31.yak" "${MAT_READS}" "${MAT_READS}"

        hifiasm --ont -o "${OUTDIR}/${SAMPLE}.asm" -t "${THREADS}" \
            -1 "${OUTDIR}/yak/pat.k31.yak" -2 "${OUTDIR}/yak/mat.k31.yak" \
            --telo-m "${TELO_MOTIF}" "${ONT_READS}"

        for hap in hap1 hap2; do
            gfatools gfa2fa "${OUTDIR}/${SAMPLE}.asm.dip.${hap}.p_ctg.gfa" > "${OUTDIR}/${SAMPLE}.${hap}.fasta"
            samtools faidx "${OUTDIR}/${SAMPLE}.${hap}.fasta"
        done
        ;;

    verkko_trio)
        mkdir -p "${OUTDIR}/hapmers"
        meryl count compress k="${MERYL_K}" threads="${THREADS}" "${PAT_READS}" output "${OUTDIR}/hapmers/pat.meryl"
        meryl count compress k="${MERYL_K}" threads="${THREADS}" "${MAT_READS}" output "${OUTDIR}/hapmers/mat.meryl"
        meryl count compress k="${MERYL_K}" threads="${THREADS}" "${CHILD_SHORT_READS}" output "${OUTDIR}/hapmers/child.meryl"
        (cd "${OUTDIR}/hapmers" && hapmers.sh pat.meryl mat.meryl child.meryl)

        verkko -d "${OUTDIR}/verkko_run" --threads "${THREADS}" \
            --hifi "${HIFI_READS}" --nano "${ONT_READS}" \
            --hap-kmers "${OUTDIR}/hapmers/mat.hapmer.meryl" "${OUTDIR}/hapmers/pat.hapmer.meryl" trio
        ;;

    verkko_hic)
        verkko -d "${OUTDIR}/verkko_run" --threads "${THREADS}" \
            --hifi "${HIFI_READS}" --nano "${ONT_READS}" \
            --hic1 "${HIC_R1}" --hic2 "${HIC_R2}"
        ;;

    verkko_patch)
        # Align UL-ONT reads to homopolymer-compressed Verkko graph to curate paths
        GraphAligner -t "${THREADS}" -x dbg --hpc-collapse-reads \
            -g "${VERKKO_DIR}/verkko_run/assembly.homopolymer-compressed.gfa" \
            -f "${ONT_READS}" \
            -a "${OUTDIR}/${SAMPLE}.ont_to_graph.gaf"

        # Regenerate assembly sequences from manually curated graph paths
        verkko -d "${OUTDIR}/verkko_curated" --threads "${THREADS}" \
            --assembly "${VERKKO_DIR}/verkko_run" \
            --paths "${CURATED_PATHS_GAF}"
        ;;

    *)
        echo "Error: unknown MODE '${MODE}'" >&2
        exit 1
        ;;
esac

echo "Done. Assembly outputs written to ${OUTDIR}"
