#!/usr/bin/env bash
set -euo pipefail
out=$1
shift
mkdir -p "$out"
awk -F '\t' 'BEGIN{OFS="\t"}
FNR==1{next}
NF!=10{exit 1}
{print; print $3,$4,$1,$2,$8,$9,$10,$5,$6,$7}' "$@" |
LC_ALL=C sort -u -t $'\t' -k1,1 -k5,5 -k6,6n -k7,7n -k3,3 -k8,8 -k9,9n -k10,10n -k2,2 -k4,4 |
awk -F '\t' -v out="$out" 'BEGIN{header="sample_A\tregion_A\tsample_B\tregion_B\tA_chr\tA_start\tA_end\tB_chr\tB_start\tB_end"}
$1 !~ /^[[:alnum:]_.-]+$/ || $1=="." || $1==".."{exit 1}
$1!=sample{if(file) close(file); sample=$1; file=out "/" sample ".tsv"; print header > file}
{print > file}'
