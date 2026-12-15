#!/usr/bin/env bash
#
# Reconstruct the recombinant chromosome 3 carrying concomitant deletion-duplication,
# refine meiotic recombination intervals using maternal haplotype switches, and test
# PRDM9-binding motif (CCNCCNTNNCCNC) enrichment via 10,000 permutations (SI 5.2-5.4).
#
# Dependencies: minimap2 (v2.30), samtools, mafft (v7.525), motifence (v0.1.1),
#               bedtools (v2.31.1), python3

set -euo pipefail

# ---- Inputs ----
T2T_CHM13_CHR3_FASTA="/path/to/T2T-CHM13.chr3.fasta"
PROBAND_REC_CHR3_FASTA="/path/to/proband_chr3_rec.fasta"
MATERNAL_DIP_CHR3_FASTA="/path/to/maternal_chr3_dip.fasta"   # Both maternal chr3 haplotypes (inv + dir)

# Candidate recombination intervals (1-based samtools faidx regions for MAFFT refinement)
PROBAND_REC_REGION="proband_rec:start-end"
MAT_HAP1_REGION="maternal_hap1_inv:start-end"
MAT_HAP2_REGION="maternal_hap2_dir:start-end"

# Observed recombination intervals on T2T-CHM13 chr3 (3-column BED for PRDM9 enrichment)
RECOMB_SITES_BED="/path/to/recombination_intervals.T2T-CHM13.bed"

# ---- Parameters ----
THREADS=16
CHR3_LEN=201105948           # T2T-CHM13 chr3 length (bp)
PRDM9_MOTIF="CCNCCNTNNCCNC"
EXTEND_BP=1000               # 1-kb flank extension around recombination intervals (SI 5.4)
N_PERMS=10000

# ---- Outputs ----
OUTDIR="results/3-inversion_recombination/2-recombination_and_prdm9"
mkdir -p "${OUTDIR}"/{alignments,recombination_msa,prdm9}

# 1. Align proband recombinant chr3 to both maternal haplotypes (SI 5.2)
minimap2 -x asm5 -c --cs --eqx -t "${THREADS}" \
    "${PROBAND_REC_CHR3_FASTA}" "${MATERNAL_DIP_CHR3_FASTA}" \
    > "${OUTDIR}/alignments/maternal_dip_vs_proband_rec.asm5.paf"

minimap2 -a -x asm5 -c --cs --eqx -t "${THREADS}" \
    "${PROBAND_REC_CHR3_FASTA}" "${MATERNAL_DIP_CHR3_FASTA}" \
    | samtools sort -@ "${THREADS}" -O BAM -o "${OUTDIR}/alignments/maternal_dip_vs_proband_rec.bam"
samtools index "${OUTDIR}/alignments/maternal_dip_vs_proband_rec.bam"

# 2. Fine-scale mapping of meiotic recombination site via MAFFT (SI 5.3)
samtools faidx "${PROBAND_REC_CHR3_FASTA}" "${PROBAND_REC_REGION}" \
    | sed '1s/^>.*/>proband_rec/' > "${OUTDIR}/recombination_msa/recomb_interval.fasta"
samtools faidx "${MATERNAL_DIP_CHR3_FASTA}" "${MAT_HAP1_REGION}" \
    | sed '1s/^>.*/>maternal_hap1_inv/' >> "${OUTDIR}/recombination_msa/recomb_interval.fasta"
samtools faidx "${MATERNAL_DIP_CHR3_FASTA}" "${MAT_HAP2_REGION}" \
    | sed '1s/^>.*/>maternal_hap2_dir/' >> "${OUTDIR}/recombination_msa/recomb_interval.fasta"

mafft --auto --quiet --thread "${THREADS}" \
    "${OUTDIR}/recombination_msa/recomb_interval.fasta" \
    > "${OUTDIR}/recombination_msa/recomb_interval.MSA.fasta"

# 3. PRDM9-binding motif scan and 10,000-permutation enrichment test on T2T-CHM13 chr3 (SI 5.4)
MOTIF_BED="${OUTDIR}/prdm9/T2T-CHM13.chr3.PRDM9_motifs.bed"
EXTENDED_BED="${OUTDIR}/prdm9/recombination_intervals.extend_${EXTEND_BP}bp.bed"
GENOME_FILE="${OUTDIR}/prdm9/T2T-CHM13.chr3.sizes"
OBS_TSV="${OUTDIR}/prdm9/observed_prdm9_counts.tsv"
NULL_TSV="${OUTDIR}/prdm9/null_prdm9_counts.${N_PERMS}perms.tsv"

printf "chr3\t%d\n" "${CHR3_LEN}" > "${GENOME_FILE}"

motifence --fasta "${T2T_CHM13_CHR3_FASTA}" --motif "${PRDM9_MOTIF}" --bed "${MOTIF_BED}"

bedtools slop -i "${RECOMB_SITES_BED}" -b "${EXTEND_BP}" -g "${GENOME_FILE}" > "${EXTENDED_BED}"
bedtools intersect -a "${EXTENDED_BED}" -b "${MOTIF_BED}" -c > "${OBS_TSV}"

# Generate null distribution across 10,000 length-matched random placements on chr3
: > "${NULL_TSV}"
for i in $(seq 1 "${N_PERMS}"); do
    bedtools shuffle -i "${EXTENDED_BED}" -g "${GENOME_FILE}" \
        | bedtools intersect -a /dev/stdin -b "${MOTIF_BED}" -c \
        | awk -v perm="${i}" 'BEGIN { OFS = "\t" } { print perm, NR, $NF }' >> "${NULL_TSV}"
done

# Compute per-interval empirical P-value: (count(null >= obs) + 1) / (N_PERMS + 1)
python3 - "${OBS_TSV}" "${NULL_TSV}" "${N_PERMS}" "${OUTDIR}/prdm9/prdm9_enrichment_summary.tsv" << 'INNER_PY'
import sys
from collections import defaultdict

obs_path, null_path, n_perms, out_path = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
obs = []
with open(obs_path) as f:
    for idx, line in enumerate(f, 1):
        cols = line.strip().split("\t")
        obs.append((idx, cols[0], cols[1], cols[2], int(cols[-1])))

ge_counts = defaultdict(int)
null_sums = defaultdict(int)
with open(null_path) as f:
    for line in f:
        _, site_idx, cnt = line.strip().split("\t")
        site_idx, cnt = int(site_idx), int(cnt)
        null_sums[site_idx] += cnt
        if cnt >= obs[site_idx - 1][4]:
            ge_counts[site_idx] += 1

with open(out_path, "w") as out:
    out.write("site_index\tchrom\tstart\tend\tobserved_motifs\texpected_mean\tempirical_p\n")
    for idx, chrom, start, end, obs_cnt in obs:
        exp_mean = null_sums[idx] / n_perms
        emp_p = (ge_counts[idx] + 1) / (n_perms + 1)
        out.write(f"{idx}\t{chrom}\t{start}\t{end}\t{obs_cnt}\t{exp_mean:.4f}\t{emp_p:.6g}\n")
INNER_PY

echo "Done. Recombination alignments and PRDM9 enrichment results written to ${OUTDIR}"
