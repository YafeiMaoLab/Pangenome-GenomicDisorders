graph_anchor=config["graph_anchor"]
import os, re
### ref:/home/jmhan/project/APG/github_final/PanSD/output/reference/filt/split/END/REF.end

candi_dir=config['candi_dir'] ###之前complex region decomposition对应的结果

##构建数据库
import os
## cd /home/jmhan/iterall/
#snakemake -s /home/jmhan/iterall/interdb.smk --keep-going --keep-incomplete -j 10
import os
import glob
import msgpack
import lmdb
import pandas as pd
import shutil
import glob
import json

candi_dir=config['candi_dir'] ###之前complex region decomposition对应的结果
base_dir=config['base_dir']
script_dir=config['script_dir']
data_dir=config['data_dir']
regpara=config['reg']
cen_mask=config['cen']
acro_mask=config['acro']
pro_name=config['name']
# VCF=data_dir+pro_name+".vcf"
VCF=config["vcf"]
GFA=config["gfa"]


# BED=data_dir+name+".bed" 
sam_list=config["sample_list"]


import pandas as pd
samdf = pd.read_csv(sam_list,sep="\t",header=None)
refname=list(samdf[samdf[2]=="reference"][1])[0]
samname=list(samdf[samdf[2]!="reference"][1])
name=list(samdf[1])
ref_fa=data_dir+"FA/"+refname+".fa"
reffai=pd.read_csv(ref_fa+'.fai',sep="\t",header=None)
split_cols = reffai[0].str.split('#', expand=True)
allchrom=[chrom for chrom in list(split_cols[2]) if chrom not in ['chrY', 'chrM', 'NC_012920.1']]
if config.get("chromosomes"):
    allchrom = [chrom for chrom in allchrom if chrom in config["chromosomes"]]







T2Tsate=config["satellite_bed"]
rm=base_dir+"/01_intersim/RM.bed"
RMsoft=config["repeatmasker_dir"]


ALLSAM=name ###including reference
lines=name

SAMRMTRF=base_dir+"/02_refSD/sam_cor/2_ALIGN/" ###每个样本对应的RM和TRF的区域




rule all:
    input:
        expand("{base_dir}03_nonref/03_DUP/3_PAIR_PATH/output/{line}.filtercsv.OK",base_dir=base_dir,line=lines),
        expand("{base_dir}03_nonref/03_DUP/3_PAIR_PATH/output/{line}.path.OK",base_dir=base_dir,line=lines),






rule para_Index_dup:  ##yes
    input:
        f"{base_dir}03_nonref/03_DUP/2_SD_GENE/PATH_SPLIT/CHR_spli.OK", #rules.gene_cor_id.output 之后改一下20260410
    output:
        "{base_dir}03_nonref/03_DUP/2_SD_GENE/PATH_SPLIT/index.OK" ##{line}_{chr}can_sd.cor.higncon
    shell:
        """
        cd {base_dir}/03_nonref/03_DUP/2_SD_GENE/PATH_SPLIT
        python {script_dir}/nonref_SD/scripts/construct_index.py --num_workers {threads}
        touch index.OK
        """





rule process_line_iter_n:  ##yes
    input:
        rules.para_Index_dup.output
    output:
        "{base_dir}03_nonref/03_DUP/3_PAIR_PATH/output/{line}.filtercsv.OK" ##{line}_{chr}can_sd.cor.higncon
    shell:
        """
        mkdir -p {base_dir}/03_nonref/03_DUP/3_PAIR_PATH
        cd {base_dir}/03_nonref/03_DUP/3_PAIR_PATH
        quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
        for subchr in {allchrom}; do
        python {script_dir}/nonref_SD/scripts/check_inter.py --S ${{quename}} --c ${{subchr}} --l {base_dir}/03_nonref/03_DUP/2_SD_GENE/PATH_SPLIT/final_results/ --p {graph_anchor} --i {base_dir}03_nonref/03_DUP/2_SD_GENE/PATH_SPLIT/${{subchr}}.filtered.path 
        done
        mkdir -p {base_dir}/03_nonref/03_DUP/3_PAIR_PATH/output
        cd {base_dir}/03_nonref/03_DUP/3_PAIR_PATH/output
        touch {wildcards.line}.filtercsv.OK
        """



rule gene_path_dup:  ##yes
    input:
        "{base_dir}03_nonref/03_DUP/3_PAIR_PATH/output/{line}.filtercsv.OK" 
    output:
        "{base_dir}03_nonref/03_DUP/3_PAIR_PATH/output/{line}.path.OK" ##{line}_{chr}can_sd.cor.higncon
    shell:
        """
        mkdir -p {base_dir}/03_nonref/03_DUP/3_PAIR_PATH
        cd {base_dir}/03_nonref/03_DUP/3_PAIR_PATH
        quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
        for subchr in {allchrom}; do
        if [ -f {base_dir}/03_nonref/03_DUP/3_PAIR_PATH/output/{wildcards.line}_${{subchr}}can_sd.cor.higncon ]; then
            echo "File exists, skipping..."
        else
        python {script_dir}/nonref_SD/scripts/iter_path_index.py --S ${{quename}} --c ${{subchr}} --l {base_dir}/03_nonref/03_DUP/2_SD_GENE/PATH_SPLIT/final_results/ --p {graph_anchor} --i {base_dir}03_nonref/03_DUP/2_SD_GENE/PATH_SPLIT/${{subchr}}.filtered.path --o {base_dir}/03_nonref/03_DUP/3_PAIR_PATH/output/{wildcards.line}_${{subchr}}can_sd.cor.higncon
        fi
        done
        mkdir -p {base_dir}/03_nonref/03_DUP/3_PAIR_PATH/output
        cd {base_dir}/03_nonref/03_DUP/3_PAIR_PATH/output
        touch {wildcards.line}.path.OK
        """




# rule merge_pair_d: ##yes
#     input:
#         expand("{base_dir}/03_nonref/03_DUP/2_SD_GENE/{line}/processend/otherdfaddsam.txt", line=lines,base_dir=base_dir)
#     output:
#         "{base_dir}/03_nonref/03_DUP/2_SD_GENE/df.pair"
#     shell:
#         '''
#         cd {base_dir}/03_nonref/03_DUP/2_SD_GENE/
#         cat {base_dir}/03_nonref/03_DUP/2_SD_GENE/*/processend/otherdfaddsam.txt >allpair
#         less -S allpair   |sort -k5,5 >allpair.sort
#         python {script_dir}nonref_SD/scripts/flter.py --p {base_dir}

#         '''

# rule merge_split_pair: ##yes
#     input:
#         rules.merge_pair.output
#     output:
#         "{base_dir}/03_nonref/03_DUP/2_SD_GENE/{line}/processend/y.temp"
#     shell:
#         '''
#         cd  {base_dir}/03_nonref/03_DUP/2_SD_GENE/{wildcards.line}/processend
#         if [ -s filt_split.path ]; then
#             cat filt_split.path  |awk 'OFS="\\t"{{print $12,$10,$11}}' >x.temp
#             bedtools intersect -a x.temp -b x.temp -wa -wb -f 0.95 -r  |awk '$2!=$5 && $3!=$6' >y.temp
#         else
#             touch filt_split.path
#             touch y.temp
#         fi
        
#         '''


# rule filt_pair: ##yes
#     input:
#         expand("{base_dir}/03_nonref/03_DUP/2_SD_GENE/{line}/processend/y.temp", line=lines,base_dir=base_dir)
#     output:
#         "{base_dir}/03_nonref/03_DUP/2_SD_GENE/allpair.sort.END.e"
#     shell:
#         '''
#         cd {base_dir}/03_nonref/03_DUP/2_SD_GENE/
#         python {script_dir}nonref_SD/scripts/filter2.py --b {base_dir} --s {sam_list}
#         less -S allpair.sort.END |cut -f 2-5 |sort |uniq >allpair.sort.END.e
#         '''


# rule gene_simapa2: 
#     input:
#         W="{base_dir}/02_refSD/sam_cor/Wpath/{sam}.W",  # WCOM=rules.gene_Wpath.output,
#         pain="{base_dir}/03_nonref/03_DUP/2_SD_GENE/allpair.sort.END.e"
#     output:
#         output_bed="{base_dir}03_nonref/03_DUP/3_PAIR_PATH/output/{sam}can_sd.corregion.bed",  # 目标输出文件
#         time_output="{base_dir}03_nonref/03_DUP/3_PAIR_PATH/time/{sam}.output.txt",  # 时间输出
#         time_log="{base_dir}03_nonref/03_DUP/3_PAIR_PATH/time/{sam}.txt",  # 日志输出
#     params:
#         dbpath="{base_dir}/02_refSD/sam_cor/"  # 数据库路径
#     shell:
#         '''
#         cd {base_dir}/03_nonref/03_DUP/3_PAIR_PATH
#         python {script_dir}/ref_SD/sam_sd/scripts/iterpansd.py --W {input.W} --S {wildcards.sam} --i {input.pain} --o {output.output_bed} --p {params.dbpath} > {output.time_output} 2> {output.time_log} ##这里面有个bedtools路径需要改 iterpansd.py 也可以改为两步骤 iterpansd1.py iterpansd2.py  
#         '''

# rule pair_trans: ##yes
#     input:
#         expand("{base_dir}/03_nonref/03_DUP/2_SD_GENE/{line}/processend/other.end.filt",base_dir=base_dir,line=lines),
#         pain="{base_dir}/03_nonref/03_DUP/2_SD_GENE/allpair.sort.END.e"
#     output:
#         "{base_dir}/03_nonref/03_DUP/2_SD_GENE/ALLPAIR/{line}.SD.trans" 
#     shell:
#         '''
#         mkdir -p {base_dir}/03_nonref/03_DUP/2_SD_GENE/ALLPAIR/
#         cd {base_dir}/03_nonref/03_DUP/2_SD_GENE/ALLPAIR/
#         cat {base_dir}/03_nonref/03_DUP/2_SD_GENE/{wildcards.line}/processend/other.end.filt  |awk '{{print $1":"$2"-"$3"\\t"$4":"$5"-"$6}}' >{wildcards.line}.SD.pair
#         python {script_dir}nonref_SD/scripts/trans_pair.py --i {wildcards.line}.SD.pair --tran {base_dir}/03_nonref/03_DUP/2_SD_GENE/df.pair.END   --o {wildcards.line}.SD.trans

        
#         '''

# rule gene_uniqtran:
#     input:
#         expand("{base_dir}/03_nonref/03_DUP/2_SD_GENE/ALLPAIR/{line}.SD.trans",base_dir=base_dir,line=lines),
#     output:
#         f"{base_dir}/03_nonref/03_DUP/2_SD_GENE/tranall.uniq"
#     run:
#         import subprocess
#         import pandas as pd
#         commo="cat "+base_dir+"/03_nonref/03_DUP/2_SD_GENE/ALLPAIR/*.trans |sort |uniq >"+base_dir+"/03_nonref/03_DUP/2_SD_GENE/tranall"
#         subprocess.run(commo, shell=True)
#         T2Tpos = pd.read_csv(base_dir+"/03_nonref/03_DUP/2_SD_GENE/tranall",sep="\t",header=None)
#         T2Tpos['sorted_pair'] = T2Tpos.apply(lambda row: tuple(sorted([row[0], row[1]])), axis=1)
#         T2Tpos_unique = T2Tpos.drop_duplicates(subset='sorted_pair').drop(columns='sorted_pair')
#         T2Tpos_unique.to_csv(base_dir+"/03_nonref/03_DUP/2_SD_GENE/tranall.uniq", index=False, header=False,sep="\t")



# rule gene_align:
#     input:
#         W="{base_dir}/02_refSD/sam_cor/Wpath/{sam}.W",
#         corpath="{base_dir}03_nonref/03_DUP/3_PAIR_PATH/output/{sam}can_sd.corregion.bed",
#         staal=f"{base_dir}/03_nonref/03_DUP/2_SD_GENE/tranall.uniq"
#     output:
#         "{base_dir}/03_nonref/03_DUP/2_SD_GENE/{sam}/ALIGN/{sam}.all1.end.statistics"
#     shell:
#         '''
#         mkdir -p {base_dir}/03_nonref/03_DUP/2_SD_GENE/{wildcards.sam}/ALIGN
#         cd {base_dir}/03_nonref/03_DUP/2_SD_GENE/{wildcards.sam}/ALIGN
#         cat {input.W} |cut -f 2-6 |awk 'OFS="\\t"{{print $0,$1"_"$2"_"$3"_"$4"_"$5}}' |less -S >{wildcards.sam}.init.W
#         cat "{base_dir}03_nonref/03_DUP/3_PAIR_PATH/output/{wildcards.sam}can_sd.corregion.bed" |tail -n +2| sed "s/_rows_/\\t/" | less -S >{wildcards.sam}.pos
#         python {script_dir}nonref_SD/scripts/trans_pair_w.py --pos {wildcards.sam}.pos --W {wildcards.sam}.init.W --o {wildcards.sam}.uniqpair --trans "{base_dir}/03_nonref/03_DUP/2_SD_GENE/tranall.uniq"
#         less -S {wildcards.sam}.uniqpair |tr ":" "\\t" |awk 'BEGIN{{OFS="\\t"}} {{gsub("-", "\\t", $2); gsub("-", "\\t", $4); print}}' -  |cut -f 1-6 >{wildcards.sam}.minimapin
#         less -S {wildcards.sam}.minimapin |sort |uniq |awk '!($1==$4 && (($5<=$2 && $6>=$2)||($5<=$3 && $6>=$3)||($2<=$5 && $3>=$5)||($2<=$6 && $3>=$6)))'  >{wildcards.sam}.minimapin1
#         fa={DATA_dir}/FA/{wildcards.sam}.fa
#         less -S {wildcards.sam}.minimapin1 |cut -f 1-3 |sort |uniq >{wildcards.sam}.left
#         rm -f {wildcards.sam}.paf
#         while IFS=$'\\t' read -r col1 col2 col3
#         do
#             awk -F "\\t" -v col1="$col1" -v col2="$col2" -v col3="$col3" '$1==col1 && $2==col2 && $3==col3' {wildcards.sam}.minimapin1 > {wildcards.sam}.right
#             cat {wildcards.sam}.right
#             minimap2 -c --eqx <(samtools faidx $fa "$col1:$col2-$col3") <(samtools faidx $fa $(cat {wildcards.sam}.right |awk '{{print $4":"$5"-"$6}}'))   -A 5 -B 4 -O 40 -E 1 -s 3000 -t 12 >> {wildcards.sam}.paf
#         done <{wildcards.sam}.left
#         python {script_dir}/nonref_SD/scripts/paf2bed.py  --paf  {wildcards.sam}.paf  --o {wildcards.sam}.all1.end.statistics
#         '''


# rule run_rm_sam:
#     input:
#         "{base_dir}/03_nonref/03_DUP/2_SD_GENE/{sam}/ALIGN/{sam}.all1.end.statistics"
#     output:
#         "{base_dir}/03_nonref/03_DUP/2_SD_GENE/{sam}/ALIGN/{sam}.eebed.rev.out",
#         "{base_dir}03_nonref/03_DUP/2_SD_GENE/{sam}/ALIGN/{sam}.ITER.SD.al"
#     shell:
#         '''
#         cd {base_dir}/03_nonref/03_DUP/2_SD_GENE/{wildcards.sam}/ALIGN
#         [ -d "lefdic" ] && rm -r lefdic
#         mkdir lefdic
#         [ -d "rigdic" ] && rm -r rigdic
#         mkdir rigdic
#         samfa={DATA_dir}/FA/{wildcards.sam}.fa
#         cat {wildcards.sam}.all1.end.statistics |tail -n +2 |cut -f 1-3 >./lefdic/lef.bed
#         cat {wildcards.sam}.all1.end.statistics |tail -n +2|cut -f 4-6 >./rigdic/rig.bed
#         cd lefdic
#         bash {script_dir}nonref_SD/scripts/run_rm_trf.sh lef.bed $samfa
#         cd ..
#         cd rigdic
#         bash {script_dir}nonref_SD/scripts/run_rm_trf.sh rig.bed $samfa
#         cd ..
#         cat lefdic/rm_trf.s.bed rigdic/rm_trf.s.bed  |bedtools sort |bedtools merge >rm_trf.ee.bed
#         cat lefdic/rm.out rigdic/rm.out >rm.ee.out
#         cat {wildcards.sam}.all1.end.statistics |cut -f 1-12 >{wildcards.sam}.eebed 
#         bash {script_dir}nonref_SD/scripts/endfilt.sh {wildcards.sam}.eebed rm.ee.out rm_trf.ee.bed {wildcards.sam}.eebed.rev.out
#         cd {base_dir}03_nonref/03_DUP/2_SD_GENE/{wildcards.sam}/ALIGN/
#         python {script_dir}/SD_SUM/scripts/trans_pair2.py --pos "{base_dir}03_nonref/03_DUP/2_SD_GENE/{wildcards.sam}/ALIGN/{wildcards.sam}.pos" --W {wildcards.sam}.init.W --o {wildcards.sam} --pair "{base_dir}03_nonref/03_DUP/2_SD_GENE/tranall.uniq"
#         python {script_dir}/SD_SUM/scripts/construct_dict.py --pair "{base_dir}03_nonref/03_DUP/2_SD_GENE/tranall.uniq" --sam {wildcards.sam} --scp {script_dir}/ref_SD/sam_sd/scripts/filter_sam_SD.r
        
#         '''


# rule sta_end:
#     input:
#         expand("{base_dir}/03_nonref/03_DUP/2_SD_GENE/{sam}/ALIGN/{sam}.eebed.rev.out",base_dir=base_dir, sam=ALLSAM)
#     output:
#         "{base_dir}/03_nonref/non_ref.OK"
#     shell:
#         '''
#         touch {output}
#         '''



