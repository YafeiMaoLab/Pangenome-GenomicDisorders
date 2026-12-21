#!/usr/bin/env bash
set -euo pipefail
here=$(dirname "$(realpath "$0")")
batch=$1
ref=$2
query=$3
dup=$4
SAT=$5
var_size=$6
shift 6
dest=$PWD
inputs=$(mktemp -d "$dest/anchors.XXXXXXXX")
trap 'unlink "$inputs/$batch"; for bed in "$inputs"/*.bed; do unlink "$bed"; done; rmdir "$inputs"' EXIT
cd "$inputs"
ln -s "$dest" "$batch"
for bed in "$@"; do ln -s "$bed" "$(basename "$bed")"; done
case "$batch" in
  large) python "$here/detect_large_sdr.py" "$var_size" ;;
  small) python "$here/detect_small_sdr.py" "$var_size" ;;
  *) exit 2 ;;
esac
cd "$batch"
export LC_ALL=C
if [[ -s "$SAT" ]]; then
    awk 'BEGIN{OFS="\t"} $1=="SDR"{printf "%s\t%s\t%s",$2,$3,$4; for(i=1;i<=NF;i++) printf "\t%s",$i; print ""}' SDR.tsv | bedtools intersect -a - -b "$SAT" -f 0.5 -v | cut -f4- > SDR.no_centromere.tsv
else
    awk '$1=="SDR"' SDR.tsv > SDR.no_centromere.tsv
fi
awk 'NR>1{print $4,$5,$6}' OFS="\t" "$dup" | sort -k1,1 -k2,2n | bedtools merge > dup.ref.bed
awk '{print $2,$3,$4,NR}' OFS="\t" SDR.no_centromere.tsv | bedtools coverage -a - -b dup.ref.bed | awk '{print $(NF-2),$NF}' OFS="\t" > cov
paste SDR.no_centromere.tsv cov > SDR.no_centromere.dup_cov.tsv
awk 'BEGIN{OFS="\t";print "ref_chr","ref_start","ref_end","query_chr","query_start","query_end","query_coverage","dup_coverage","sample","annotation"} $17<0.1{print $2,$3,$4,$5,$6,$7,$16,$17,$8,($16>0.1?"LOW_CONF":"PASS")}' SDR.no_centromere.dup_cov.tsv > SDR.final.tsv
python "$here/sdr_to_vcf.py" -i SDR.final.tsv -r "$ref" -q "$query" -o SDR.final.vcf | tee conversion.log
if grep -q 'SKIP contig not found' conversion.log; then exit 1; fi
wave() {
    if grep -qv '^#' "$1"; then
        vcfwave -I 1000 "$1" > "$2"
    else
        cp "$1" "$2"
    fi
}
python "$here/filter_sdr_size.py" SDR.final.vcf SDR.prewave.vcf SDR.excluded_gt1Mb.tsv
wave SDR.prewave.vcf wave.vcf
{
    grep '^#' SDR.final.vcf
    awk '!/^#/' wave.vcf
} > decomposed.vcf
awk '
BEGIN{print "##fileformat=VCFv4.2"}
/^##fileformat=|^##contig=|^##INFO=<ID=(ORIGIN|LEN|TYPE|INV),/{next}
/^#CHROM/{
    for(i=1;i<=22;i++) print "##contig=<ID=chr"i">"
    print "##contig=<ID=chrX>"
    print "##contig=<ID=chrY>"
    print "##INFO=<ID=ORIGIN,Number=1,Type=String,Description=\"Original variant position\">"
    print "##INFO=<ID=LEN,Number=1,Type=Integer,Description=\"Variant length\">"
    print "##INFO=<ID=TYPE,Number=1,Type=String,Description=\"Variant type\">"
    print "##INFO=<ID=INV,Number=0,Type=Flag,Description=\"Inversion flag\">"
}
{print}
' decomposed.vcf > decomposed.fixed.vcf
bcftools sort decomposed.fixed.vcf -Ou | bcftools norm -d exact -Ov -o decomposed.unique.vcf
awk '/^#/ || $8 ~ /(^|;)INV([;=]|$)/' decomposed.unique.vcf >INV.vcf
python "$here"/transform_inversions.py --i INV.vcf --o INV.trans.vcf
wave INV.trans.vcf INV.wave
awk 'NR==FNR {if($0!~/^#/) ids[$3]=1; next} /^#/ || !($3 in ids)' INV.vcf decomposed.unique.vcf >nonINV.vcf
awk 'FNR==NR {print; next} !/^#/' nonINV.vcf INV.wave | \
bcftools sort -Ov -o variants.vcf
