filename=$1
# filename="refine.filt.gfa.reg"
# gfabase=$3
ref=$2
befst1=0
befen1=0
[ -f WGS_bubble_APG_filt.txt ] && rm WGS_bubble_APG_filt.txt
[ -f Sregional.node ] && rm Sregional.node
while read -r line; do
        echo $line
        chr=$(echo "$line" | cut  -f 1)
        start=$(echo "$line" | cut  -f 2)
        end=$(echo "$line" | cut  -f 3)
        start_init=$(echo "$line" | cut  -f 4)
        end_init=$(echo "$line" | cut  -f 5)
        file_start=$(echo "$line" | cut  -f 7)
        file_end=$(echo "$line" | cut  -f 8)
        out_prefix="${chr}:${file_start}-${file_end}.filt"
        target_gfab="${out_prefix}.gfab"
        src_gfa="${out_prefix}.gfa"
        if [[ ! -s "$target_gfab" || "$src_gfa" -nt "$target_gfab" ]]; then
            tmp_gfab="${target_gfab}.$$.tmp"
            gfabase load -o "$tmp_gfab" "$src_gfa" || exit 1
            mv -f "$tmp_gfab" "$target_gfab" || exit 1
        fi



        if [ "$start" -gt "$befst1" ] && [ "$end" -lt "$befen1" ]; then
            echo -e "$chr\t$start\t$end\t$start_init\t$end_init\t$file_start\t$file_end\t$befst1\t$befen1\t"extend"" >> "WGS_bubble_APG_filt.txt"
            continue
        fi
        gfabase sub $target_gfab $chr":"$start"-"$end --range --view --cutpoints 1 --guess-ranges -o $chr":"$start"-"$end".filt_n.gfa"
        gfabase load $chr":"$start"-"$end".filt_n.gfa" -o $chr":"$start"-"$end".filt_n.gfab"
        gfabase sub $chr":"$start"-"$end".filt_n.gfab" $chr":"$start"-"$end --range --view --cutpoints 1 --guess-ranges -o $chr":"$start"-"$end".filt_n1.gfa"
        reg=$chr":"$start"-"$end
        reg1="${chr}:${file_start}-${file_end}"
        cat $chr":"$start"-"$end".filt_n1.gfa"  |awk '$1=="S"' |cut -f 1-2 |awk  -v  reg=$reg -v reg1=$reg1 'OFS="\t"{print $1,$2,reg,reg1}' |sort -k2,2n |uniq >>Sregional.node

        st1=$(less -S $chr":"$start"-"$end".filt_n1.gfa"  |grep $ref# |less -S  |cut -f8 |sed 's/,//g' |tr ":" "\t" |tr "-" "\t" |cut -f4 |sort -k1,1n |head -n 1)
        en1=$(less -S $chr":"$start"-"$end".filt_n1.gfa"  |grep $ref# |less -S  |cut -f8 |sed 's/,//g' |tr ":" "\t" |tr "-" "\t" |cut -f5 |sort -k1,1n |tail -n 1)
        echo -e "$chr\t$start\t$end\t$start_init\t$end_init\t$file_start\t$file_end\t$st1\t$en1\t" >> "WGS_bubble_APG_filt.txt"
        befst1=$st1
        befen1=$en1
done < $filename


