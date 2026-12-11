#!/usr/bin/env bash
set -euo pipefail
filename=$1
gfab=$2
ref=$3
: > WGS_bubble_APG.txt
befst1=0
befen1=0
while IFS=$'\t' read -r chr start end rest || [[ -n "${chr:-}" ]]; do
    [[ -z "$chr" || "$chr" == \#* ]] && continue
    if [[ ! "$start" =~ ^[0-9]+$ || ! "$end" =~ ^[0-9]+$ ]]; then
        echo "Invalid window: $chr $start $end" >&2
        exit 1
    fi
    if (( start > befst1 && end < befen1 )); then
        printf '%s\t%s\t%s\t%s\t%s\textend\n' "$chr" "$start" "$end" "$befst1" "$befen1" >> WGS_bubble_APG.txt
        continue
    fi
    gfabase sub "$gfab" "$chr:$start-$end" --range --view --cutpoints 1 --guess-ranges -o "${filename}.gfa"
    # Preserve the legacy eighth-field guessed-range coordinates without pipelines.
    coords=$(awk -F '\t' -v ref="$ref" '
        index($0, ref "#") {
            coord=$8; gsub(/,/, "", coord); gsub(/[:-]/, "\t", coord)
            n=split(coord,a,"\t")
            if(n<5 || a[4]!~/^[0-9]+$/ || a[5]!~/^[0-9]+$/) next
            s=a[4]+0; e=a[5]+0
            if(!found || s<lo) lo=s
            if(!found || e>hi) hi=e
            found=1
        }
        END {if(found) printf "%.0f\t%.0f\n",lo,hi}
    ' "${filename}.gfa")
    if [[ -z "$coords" ]]; then
        echo "Cannot read reference coordinates for $chr:$start-$end from ${filename}.gfa" >&2
        exit 1
    fi
    IFS=$'\t' read -r st1 en1 <<< "$coords"
    printf '%s\t%s\t%s\t%s\t%s\t\n' "$chr" "$start" "$end" "$st1" "$en1" >> WGS_bubble_APG.txt
    befst1=$st1
    befen1=$en1
done < "$filename"
