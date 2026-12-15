#!/usr/bin/env bash
#
# Reconstruct phylogeny and divergence times of the human-specific 22q11.2 block 3
# expansion across human (22q11.2_var1 / 22q11.2_var2) and Pan (chimpanzee / bonobo)
# assemblies (SI Section 4.6.3; Fig. 4d).
#
# BEAST2 (v2.7.7) XML model specification (configure via BEAUti from the trimmed MSA):
#   - Substitution model : HKY
#   - Clock model        : Relaxed log-normal clock
#   - Tree prior         : Calibrated Yule model
#   - Calibration priors : Log-normal (mean in real space):
#                          Pan-lineage split ~1.5 Mya; human-Pan split ~5.0 Mya
#   - Replicates         : 3 independent runs, verifying ESS > 200 in each run
#
# Dependencies: mafft (v7.525), trimal (v1.5), iqtree2 (v2.4.0), beast (BEAST2 v2.7.7)

set -euo pipefail

# ---- Inputs ----
# Multi-FASTA of extracted block 3 sequences (human 22q11.2_var1, human 22q11.2_var2, chimpanzee, bonobo)
BLOCK3_SEQS_FASTA="/path/to/22q11.2_block3.pan_human.fasta"
BEAST2_XML=""   # Optional: path to BEAST2 XML generated with the model settings above

# ---- Parameters ----
THREADS=16
TRIMAL_GT=0.9
BOOTSTRAPS=1000
BEAST_REPEATS=3

# ---- Outputs ----
OUTDIR="results/2-evolutionary_phylogeny/22q11.2_block3"
mkdir -p "${OUTDIR}"/{msa,iqtree,beast2}

# 1. Multiple-sequence alignment and gap trimming
mafft --auto --quiet --thread "${THREADS}" "${BLOCK3_SEQS_FASTA}" \
    > "${OUTDIR}/msa/22q11.2_block3.MSA.fasta"

trimal -in "${OUTDIR}/msa/22q11.2_block3.MSA.fasta" \
    -out "${OUTDIR}/msa/22q11.2_block3.MSA.trimmed.fasta" \
    -gt "${TRIMAL_GT}"

# 2. Maximum-likelihood phylogeny (IQ-TREE2)
iqtree2 -s "${OUTDIR}/msa/22q11.2_block3.MSA.trimmed.fasta" \
    -m MFP -B "${BOOTSTRAPS}" -redo -T "${THREADS}" \
    --prefix "${OUTDIR}/iqtree/22q11.2_block3"

# 3. Bayesian divergence-time estimation (BEAST2, 3 independent runs)
if [[ -n "${BEAST2_XML}" ]]; then
    XML_ABS="$(readlink -f "${BEAST2_XML}")"
    for rep in $(seq 1 "${BEAST_REPEATS}"); do
        mkdir -p "${OUTDIR}/beast2/repeat${rep}"
        (cd "${OUTDIR}/beast2/repeat${rep}" && beast -threads "${THREADS}" "${XML_ABS}")
    done
fi

echo "Done. 22q11.2 block 3 alignments and trees written to ${OUTDIR}"
