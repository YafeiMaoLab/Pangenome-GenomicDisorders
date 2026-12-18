#!/usr/bin/env bash
#
# Extract APOBEC3 locus sequences for representative haplotypes (hap1-hap6) and
# perform pairwise MUMmer comparisons against T2T-CHM13 to refine syntenic blocks (SI 2.5.1).
#
# Note: For graph-based haplotype decomposition, see 01-pangenome_annotation/haplotype_decomposition.
#
# Dependencies: samtools (v1.16+), minimap2, bedtools, MUMmer (nucmer, show-coords; v3.23+)

set -euo pipefail

# ---- Inputs ----
REGION_COORDS="chr22:39420000-39600000"
REGION_START=39420000
HAP_MAP_TSV="resources/APOBEC3_haplotypes_sv_map.tsv"

# External files (edit paths to local copies)
T2T_CHM13_FASTA="/path/to/T2T-CHM13.fasta"
ASSEMBLY_DIR="/path/to/assemblies"   # <representative>.fa

# ---- Parameters ----
THREADS=12
NUCMER_MIN_MATCH=100

# ---- Outputs ----
OUTDIR="results/1-haplotype_characterization"
mkdir -p "${OUTDIR}"/{sequences,mummer}

# 1. Extract T2T-CHM13 reference sequence for the APOBEC3 region
REF_FA="${OUTDIR}/sequences/T2T-CHM13.APOBEC3.fasta"
samtools faidx "${T2T_CHM13_FASTA}" "${REGION_COORDS}" > "${REF_FA}"

# 2. Extract representative haplotype sequences (hap1-hap6) and run MUMmer comparison
awk 'NR > 1 { print $1 "\t" $7 }' "${HAP_MAP_TSV}" | while IFS=$'\t' read -r hap_type rep; do
    paf="${OUTDIR}/sequences/${hap_type}.${rep}.aln_T2T-CHM13.paf"
    hap_fa="${OUTDIR}/sequences/${hap_type}.${rep}.APOBEC3.fasta"

    minimap2 -x asm20 --eqx -c --cs -K 3G --secondary=no -t "${THREADS}" \
        "${ASSEMBLY_DIR}/${rep}.fa" "${REF_FA}" > "${paf}"

    awk -v name="${hap_type}.${rep}" 'BEGIN { OFS = "\t" } { print $6, $8, $9, name ".APOBEC3", ".", $5 }' "${paf}" \
        | bedtools getfasta -fi "${ASSEMBLY_DIR}/${rep}.fa" -bed /dev/stdin -nameOnly -s \
        | sed 's/([+-])$//' > "${hap_fa}"

    # Pairwise MUMmer alignment for syntenic block refinement
    prefix="${OUTDIR}/mummer/${hap_type}_vs_T2T-CHM13"
    nucmer --maxmatch -l "${NUCMER_MIN_MATCH}" "${REF_FA}" "${hap_fa}" --prefix "${prefix}"
    show-coords "${prefix}.delta" -H -T \
        | awk -v shift="${REGION_START}" 'BEGIN { FS = OFS = "\t" } { $1 += shift; $2 += shift; print }' \
        > "${prefix}.nucmer.tsv"
done

echo "Done. Haplotype sequences and MUMmer coordinates written to ${OUTDIR}"
