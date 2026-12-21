#!/usr/bin/env bash
set -euo pipefail
sample=$1
large=$2
small=$3
combined=$PWD
for batch in large small; do
    if [ "$batch" = large ]; then input="$large"; else input="$small"; fi
    if [ -n "$(bcftools query -l "$input")" ]; then
        echo "ERROR: expected sites-only final VCF before adding GT: $input" >&2
        exit 1
    fi
    bcftools sort "$input" -Oz -o "$combined/$batch.sorted.vcf.gz" 2> "$combined/$batch.sort.log"
    bcftools index -f -t "$combined/$batch.sorted.vcf.gz"
done
bcftools concat -a -Ou "$combined/large.sorted.vcf.gz" "$combined/small.sorted.vcf.gz" 2> "$combined/concat.log" |
    bcftools sort -Ou 2> "$combined/combined.sort.log" |
    bcftools norm -d exact -Oz -o "$combined/combined.vcf.gz" 2> "$combined/dedup.log"
bcftools index -f -t "$combined/combined.vcf.gz"
gt_out="$combined/genotyped.vcf.gz"
{
    bcftools view -h "$combined/combined.vcf.gz" | awk -v sample="$sample" 'BEGIN{OFS="\t"} /^#CHROM/{print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">";print $0,"FORMAT",sample;next} {print}'
    bcftools view -H "$combined/combined.vcf.gz" | awk 'BEGIN{OFS="\t"} {print $0,"GT","1"}'
} | bgzip -c > "$gt_out"
bcftools index -f -t "$gt_out"
