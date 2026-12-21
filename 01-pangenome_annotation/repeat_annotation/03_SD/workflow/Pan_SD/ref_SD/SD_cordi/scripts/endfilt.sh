cat $1 | grep Satellite | cut -f 1-3 | bedtools sort -i - |  bedtools merge -i - | bedtools coverage -header -a <(awk 'NR != 1 || $1 != "ref_chr" || $2 != "ref_start" || $3 != "ref_end"' "$3") -b -  >end1.statistics.ascov.txt
less -S  end1.statistics.ascov.txt |awk '$10>=0.9 && $11>=1000  && $12>=0.5 && $16<=0.7{print $0}'  >end1.statistics.ascov.end
bedtools coverage -a <(less -S end1.statistics.ascov.end) -b  $2|less -S |awk 'OFS="\t"{print $0,$19-$18}' |awk '$21>=500{print $0}'   >SDend1.txt
less -S SDend1.txt | awk '!($1==$4 && (($5<=$2 && $6>=$2)||($5<=$3 && $6>=$3)||($2<=$5 && $3>=$5)||($2<=$6 && $3>=$6)))' >$4
