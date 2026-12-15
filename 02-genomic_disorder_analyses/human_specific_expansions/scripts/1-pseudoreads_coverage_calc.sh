#!/usr/bin/env bash
#
# Generate 36-mer pseudo-reads from a query species locus sequence, align to the
# corresponding human locus reference using mrsFAST (<=2 mismatches), and compute
# per-base depth in T2T-CHM13 genomic coordinates.
#
# Usage:
#   bash scripts/1-pseudoreads_coverage_calc.sh <region> <query> <human_region_bed> <seq_dir> <out_root> [threads]
#
# Inputs:
#   region            Syntenic locus ID (e.g., 3q29)
#   query             Query species ("human" or "chimp")
#   human_region_bed  T2T-CHM13 syntenic coordinates BED
#   seq_dir           Directory containing <region>_extend.{human,chimp}.fasta
#
# Outputs:
#   <out_root>/<region>/coverage/<region>.<query>.k36-s1-e2.depth.bedGraph

set -euo pipefail

region="$1"
query="$2"
human_region_bed="${3:-resources/disease_regions.126_syntenic.human.bed}"
seq_dir="${4:-syntenic_fasta}"
out_root="${5:-results/1-pseudoreads_coverage}"
threads="${6:-4}"

read_len=36
step=1
max_err=2

ref_seq="${seq_dir}/${region}_extend.human.fasta"
query_seq="${seq_dir}/${region}_extend.${query}.fasta"

outdir="${out_root}/${region}"
mkdir -p "${outdir}"/{pseudoreads,mapping,coverage}

# Fetch T2T-CHM13 start coordinate for offset restoration
read -r chrom start end <<< "$(
    awk -v r="${region}" '$4 == r"_extend.human" {print $1, $2, $3}' "${human_region_bed}"
)"

# 1. Generate ACGT-only 36-mer pseudo-reads (step 1 bp)
reads="${outdir}/pseudoreads/${region}.${query}.k${read_len}-s${step}.fasta"
seqkit sliding -W "${read_len}" -s "${step}" "${query_seq}" \
    | seqkit seq -u -w 0 \
    | awk -v L="${read_len}" '
        /^>/ { h = $0; next }
        {
            s = toupper($0)
            if (length(s) == L && s ~ /^[ACGT]+$/) {
                print h
                print s
            }
        }
    ' > "${reads}"

# 2. Align pseudo-reads to human reference sequence with mrsFAST
if [[ ! -f "${ref_seq}.index" ]]; then
    mrsfast --index "${ref_seq}"
fi

prefix="${outdir}/mapping/${region}.${query}.k${read_len}-s${step}-e${max_err}"
mrsfast \
    --threads "${threads}" \
    --search "${ref_seq}" \
    --seq "${reads}" \
    --disable-nohits \
    -e "${max_err}" \
    -o "${prefix}.sam"

samtools sort -@ "${threads}" -o "${prefix}.bam" "${prefix}.sam"
samtools index "${prefix}.bam"
rm -f "${prefix}.sam"

# 3. Compute per-base depth in T2T-CHM13 coordinates
bedtools genomecov -ibam "${prefix}.bam" -d \
    | awk -v chr="${chrom}" -v offset="${start}" '
        BEGIN { OFS = "\t" }
        {
            pos = offset + $2 - 1
            print chr, pos, pos + 1, $3
        }
    ' > "${outdir}/coverage/${region}.${query}.k${read_len}-s${step}-e${max_err}.depth.bedGraph"
