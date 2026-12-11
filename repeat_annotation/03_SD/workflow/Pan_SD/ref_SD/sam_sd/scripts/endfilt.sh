in1=$3
cat $in1 | awk 'OFS="\t"{print $0, NR}'  |cut -f 3-14,22  |tail -n +2> in.tem ##最后一列是行数
# cat $in1 |cut -f 1-12 >filt1
cat $1 | grep Satellite | cut -f 1-3 | bedtools sort -i - |  bedtools merge -i - >sat.in


bedtools coverage -a in.tem  -b sat.in  >end1.statistics.ascov.txt
cat  end1.statistics.ascov.txt |awk '$10>=0.9 && $11>=1000  && $12>=0.5 && $17<=0.7{print $0}'  >end1.statistics.ascov.end
bedtools coverage -a <(less -S end1.statistics.ascov.end) -b  $2|awk '{print $0,$20-$19}' |awk '$22>=500{print $0}'   >SDend1.txt
less -S SDend1.txt | awk '!($1==$4 && (($5<=$2 && $6>=$2)||($5<=$3 && $6>=$3)||($2<=$5 && $3>=$5)||($2<=$6 && $3>=$6)))' |sort |uniq >filt1.out

cat filt1.out |cut -f 1-13  |awk 'OFS="\t"{print $4,$5,$6,$1,$2,$3,$7,$8,$9,$10,$11,$12,$13}' >filt1
bedtools coverage -a filt1 -b sat.in  >end1.statistics.ascov.txt
less -S  end1.statistics.ascov.txt |awk '$10>=0.9 && $11>=1000  && $12>=0.5 && $17<=0.7{print $0}'  >end1.statistics.ascov.end
bedtools coverage -a <(less -S end1.statistics.ascov.end) -b  $2|less -S |awk '{print $0,$20-$19}' |awk '$22>=500{print $0}'   >SDend1.txt
less -S SDend1.txt | awk '!($1==$4 && (($5<=$2 && $6>=$2)||($5<=$3 && $6>=$3)||($2<=$5 && $3>=$5)||($2<=$6 && $3>=$6)))' |sort |uniq >filt1.out

#cat filt1.out |grep -v "refsou"|awk '{tmp=$1; $1=$4; $4=tmp; tmp=$2; $2=$5; $5=tmp; tmp=$3; $3=$6; $6=tmp; print $0}' inputfile
cat filt1.out  |awk 'OFS="\t"{print $4,$5,$6,$1,$2,$3,$7,$8,$9,$10,$11,$12,$13,$17,$19,$20}' |sort -k 13,13n >mi
cat mi |cut -f 13  >save.id

awk 'NR==FNR{a[$1];next} (FNR in a)' save.id <(cat $in1 | awk 'OFS="\t"{print $0, NR}' ) |cut -f 1,2,15,16,17,18,19,20,21,22 >mi1
paste mi mi1 >al
header="ref_chr\tref_start\tref_end\tque_chr\tque_start\tque_end\tmatch_base\tmismatch_base\torient\tidentity\talign_len\tmatchindel\tid\tSAT_cov\tTR_len\tlen\trefsou\tquesou\treflenratio\tquelenratio\tB\tA\tA_sim\tB_sim\tpair_frequency\tid2"
echo -e "$header" | cat - al > temp_file && mv temp_file $4
####最后生成了20列。cluste_end.smk 的整合必须要输入20列