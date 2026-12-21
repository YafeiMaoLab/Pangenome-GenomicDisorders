#!/usr/bin/env bash
set -euo pipefail
ref=$1
minimum=$2
shift 2
printf '%s\n' "$@" > haplotypes.list
if (( $# == 1 )); then
    cp "$1" haplotypes.vcf.gz
else
    bcftools merge -m none -l haplotypes.list -Oz -o haplotypes.vcf.gz
fi
bcftools reheader -f "$ref.fai" -o reheadered.vcf.gz haplotypes.vcf.gz
bcftools view -i "strlen(REF)>$minimum || strlen(ALT)>$minimum" reheadered.vcf.gz -Oz -o size_filtered.vcf.gz
bcftools index -f -t size_filtered.vcf.gz
