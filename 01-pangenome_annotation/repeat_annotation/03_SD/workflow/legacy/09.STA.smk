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
        expand("{base_dir}04_STA/{line}/ALL.SD.init",base_dir=base_dir,line=lines),
        # expand("{base_dir}04_STA/{line}/{line}.cor.hign",base_dir=base_dir,line=lines),
        f"{base_dir}04_STA/filter.ok",
        expand("{base_dir}04_STA/{line}/ALL.SD.filt",base_dir=base_dir,line=lines),
        expand("{base_dir}04_STA/{line}/REFINE.OK",base_dir=base_dir,line=lines),







rule refine_END:  ####发现忘记计算T2T.fix.sd对应的repeats的结果了
    input:
        A="{base_dir}03_nonref/03_DUP/3_PAIR_PATH/{line}/t2tsdminimap/DUP.END",
        B="{base_dir}03_nonref/02_ITER/3_PAIR_PATH/{line}/t2tsdminimap/iter.END",
        C="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/t2tsdminimap/T2T_SD.END",
    output:
        "{base_dir}04_STA/{line}/REFINE.OK",
        "{base_dir}03_nonref/03_DUP/3_PAIR_PATH/{line}/t2tsdminimap_refine/DUP.END",
        "{base_dir}03_nonref/02_ITER/3_PAIR_PATH/{line}/t2tsdminimap_refine/iter.END",
        "{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/t2tsdminimap_refine/T2T_SD.END"
    shell:
        """
        ## REF
        mkdir -p {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/t2tsdminimap_refine
        cd {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/t2tsdminimap_refine
        cat ../t2tsdminimap/T2T.fix.sd |tail -n +2 |awk '{{print $1"\\n"$2}}'   |tr ":" "\\t" >tem
        paste <(cat tem|cut -f1)   <(cat tem  |cut -f2|tr "-" "\\t") >tem1
        bash {script_dir}/ref_SD/sam_sd/scripts/transe.sh tem1 tem2
        cat tem2|bedtools sort |bedtools merge >t2trm
        sam=$(head -n 1  t2trm |cut -f1 |tr "#" "\\t" |awk '{{print $1"#"$2"#"}}')
        bedtools coverage -a t2trm -b <(cat ../RMTRF/RMTRFSAT.region |awk -v sam=$sam '{{print sam$1"\\t"$2"\\t"$3}}' ) |awk '$7!=1'  >rmin.in
        echo "A"
        fa={data_dir}FA/{wildcards.line}.fa
        bash {script_dir}/ref_SD/sam_sd/scripts/run_rm_trf.sh rmin.in {wildcards.line} "x"  {script_dir}/ref_SD/sam_sd/scripts/ $fa  ##这步为跑trf和rm
        cat <(cat ../RMTRF/RMSAT.sat |awk -v sam=$sam 'OFS="\\t"{{print sam$1,$2,$3,"Satellite"}}') <(cat rm.out |cut -f 1-3,5 )  >allsat
        cat rm_trf.s.bed  <(cat ../RMTRF/RMTRF.rmtrf  |awk -v sam=$sam 'OFS="\\t"{{print sam$1,$2,$3}}' ) >allrmtrf
        bash {script_dir}/ref_SD/sam_sd/scripts/transe.sh allrmtrf allrmtrf.trane
        bash {script_dir}/ref_SD/sam_sd/scripts/endfilt.sh allsat allrmtrf.trane ../t2tsdminimap/T2T.fix.sd T2T.fix.sd.filin.bedend
        Rscript -e 'library(data.table)
        data<-fread("../t2tsdminimap/filin.bedend")
        data2<-fread("T2T.fix.sd.filin.bedend")
        END=rbind(data,data2,fill=TRUE)
        fwrite(END,"T2T_SD.END",sep="\\t")'
        ## ITER
        mkdir -p {base_dir}/03_nonref/02_ITER/3_PAIR_PATH/{wildcards.line}/t2tsdminimap_refine
        cd {base_dir}/03_nonref/02_ITER/3_PAIR_PATH/{wildcards.line}/t2tsdminimap_refine
        cat ../t2tsdminimap/T2T.fix.sd |tail -n +2 |awk '{{print $1"\\n"$2}}'   |tr ":" "\\t" >tem
        paste <(cat tem|cut -f1)   <(cat tem  |cut -f2|tr "-" "\\t") >tem1
        bash {script_dir}/ref_SD/sam_sd/scripts/transe.sh tem1 tem2
        cat tem2|bedtools sort |bedtools merge >t2trm
        bedtools coverage -a t2trm -b <(cat {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF3/RMTRFSAT.region |awk -v sam=$sam '{{print sam$1"\\t"$2"\\t"$3}}' ) |awk '$7!=1'  >rmin.in
        fa={data_dir}FA/{wildcards.line}.fa
        bash {script_dir}/ref_SD/sam_sd/scripts/run_rm_trf.sh rmin.in {wildcards.line} "x"  {script_dir}/ref_SD/sam_sd/scripts/ $fa  ##这步为跑trf和rm
        cat <(cat {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF3/RMSAT.sat |awk -v sam=$sam 'OFS="\\t"{{print sam$1,$2,$3,"Satellite"}}') <(cat rm.out |cut -f 1-3,5 )  >allsat
        cat rm_trf.s.bed  <(cat {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF3/RMTRF.rmtrf  |awk -v sam=$sam 'OFS="\\t"{{print sam$1,$2,$3}}' ) >allrmtrf
        bash {script_dir}/ref_SD/sam_sd/scripts/transe.sh allrmtrf allrmtrf.trane
        bash {script_dir}/ref_SD/sam_sd/scripts/endfilt.sh allsat allrmtrf.trane ../t2tsdminimap/T2T.fix.sd T2T.fix.sd.filin.bedend
        Rscript -e 'library(data.table)
        data<-fread("../t2tsdminimap/filin.bedend")
        data2<-fread("T2T.fix.sd.filin.bedend")
        END=rbind(data,data2,fill=TRUE)
        fwrite(END,"iter.END",sep="\\t")'
        ## DUP
        mkdir -p {base_dir}/03_nonref/03_DUP/3_PAIR_PATH/{wildcards.line}/t2tsdminimap_refine
        cd {base_dir}/03_nonref/03_DUP/3_PAIR_PATH/{wildcards.line}/t2tsdminimap_refine
        cat ../t2tsdminimap/T2T.fix.sd |tail -n +2 |awk '{{print $1"\\n"$2}}'   |tr ":" "\\t" >tem
        paste <(cat tem|cut -f1)   <(cat tem  |cut -f2|tr "-" "\\t") >tem1
        bash {script_dir}/ref_SD/sam_sd/scripts/transe.sh tem1 tem2
        cat tem2|bedtools sort |bedtools merge >t2trm
        bedtools coverage -a t2trm -b <(cat {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF3/RMTRFSAT.region |awk -v sam=$sam '{{print sam$1"\\t"$2"\\t"$3}}' ) |awk '$7!=1'  >rmin.in
        fa={data_dir}FA/{wildcards.line}.fa
        bash {script_dir}/ref_SD/sam_sd/scripts/run_rm_trf.sh rmin.in {wildcards.line} "x"  {script_dir}/ref_SD/sam_sd/scripts/ $fa  ##这步为跑trf和rm
        cat <(cat {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF3/RMSAT.sat |awk -v sam=$sam 'OFS="\\t"{{print sam$1,$2,$3,"Satellite"}}') <(cat rm.out |cut -f 1-3,5 )  >allsat
        cat rm_trf.s.bed  <(cat {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF3/RMTRF.rmtrf  |awk -v sam=$sam 'OFS="\\t"{{print sam$1,$2,$3}}' ) >allrmtrf
        bash {script_dir}/ref_SD/sam_sd/scripts/transe.sh allrmtrf allrmtrf.trane
        bash {script_dir}/ref_SD/sam_sd/scripts/endfilt.sh allsat allrmtrf.trane ../t2tsdminimap/T2T.fix.sd T2T.fix.sd.filin.bedend
        Rscript -e 'library(data.table)
        data<-fread("../t2tsdminimap/filin.bedend")
        data2<-fread("T2T.fix.sd.filin.bedend")
        END=rbind(data,data2,fill=TRUE)
        fwrite(END,"DUP.END",sep="\\t")'

        mkdir -p {base_dir}04_STA/{wildcards.line}
        cd {base_dir}04_STA/{wildcards.line}
        touch REFINE.OK
        """




rule statistic:
    input:
        A="{base_dir}03_nonref/03_DUP/3_PAIR_PATH/{line}/t2tsdminimap_refine/DUP.END",
        B="{base_dir}03_nonref/02_ITER/3_PAIR_PATH/{line}/t2tsdminimap_refine/iter.END",
        C="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/t2tsdminimap_refine/T2T_SD.END",
    output:
        "{base_dir}04_STA/{line}/ALL.SD.init",
        "{base_dir}04_STA/{line}/header"
    shell:
        """
        mkdir -p {base_dir}04_STA/{wildcards.line}
        cd {base_dir}04_STA/{wildcards.line}
        head -n 1 {input.A} >header
        cat {input.A}  {input.B} {input.C} |grep -v "match_base" >ALL.SD.init 

        """


# rule gene_consist:
#     input:
#         "{base_dir}04_STA/{line}/ALL.SD.init"
#     output:
#         "{base_dir}04_STA/{line}/{line}.cor.hign"
#     shell:
#         '''
#         cd {base_dir}04_STA/{wildcards.line}
#         quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
#         input_file="{candi_dir}/01_preproc/conti_path/${{quename}}_REFcor.pos"
#         tail -n +2 "$input_file" | cut -f 11 |less -S |tr "@" "\\t" |awk '{{print $1"#"$2"#"$3}}' >{wildcards.line}.lef.tem
#         tail -n +2 "$input_file" | awk 'OFS="\\t"{{print $9,$10,$12,$7,$8}}'> {wildcards.line}.rig.tem
#         paste {wildcards.line}.lef.tem {wildcards.line}.rig.tem >{wildcards.line}.tem
#         bedtools coverage -a {wildcards.line}.tem -b {acro_mask} |awk '$10==0' |grep -v "chrY" |cut -f 4-6 |tr "@" "\\t" |awk 'OFS="\\t"{{print $1"#"$2"#"$3,$4,$5}}' >{wildcards.line}.cor.hign
#         '''




#         # Rscript -e '
#         # library(data.table)
#         # library(dplyr)
#         # data <- fread("al.pair")
#         # anchor <- fread("high_sim_pairs.csv")
#         # data$A <- paste(data$V1, data$V2, data$V3, sep="@")
#         # data$B <- paste(data$V4, data$V5, data$V6, sep="@")
#         # anchor$rep_short <- sapply(strsplit(as.character(anchor$Representative), "@"), function(x) paste(x[-c(1,2)], collapse="@"))
#         # anchor$red_short <- sapply(strsplit(as.character(anchor$Redundant_Node), "@"), function(x) paste(x[-c(1,2)], collapse="@"))
#         # anchor_dict <- setNames(anchor$rep_short, anchor$red_short)
#         # data$A_mapped <- anchor_dict[data$A]
#         # data$B_mapped <- anchor_dict[data$B]
#         # data$A_mapped <- ifelse(is.na(data$A_mapped), data$A, data$A_mapped)
#         # data$B_mapped <- ifelse(is.na(data$B_mapped), data$B, data$B_mapped)
#         # result <- distinct(data[,c("A_mapped","B_mapped")])
#         # ## A_mapped B_mapped 如果左右只是反了一下我也认为冗余
#         # result$pair_id <- apply(result, 1, function(x) paste(sort(x), collapse="@"))
#         # result <- distinct(result, pair_id, .keep_all = TRUE)
#         # result$A_mapped <- sub("@", ":", result$A_mapped, fixed = TRUE)
#         # result$A_mapped <- sub("@", "-", result$A_mapped, fixed = TRUE)
#         # result$B_mapped <- sub("@", ":", result$B_mapped, fixed = TRUE)
#         # result$B_mapped <- sub("@", "-", result$B_mapped, fixed = TRUE)
#         # result <- result[,c("A_mapped","B_mapped")]
#         # fwrite(result, "ALL.PAIR", sep="\\t", col.names = FALSE)
#         # '
#         # """


rule filter_pair:
    input:
        expand("{base_dir}04_STA/{line}/ALL.SD.init",base_dir=base_dir,line=lines)
    output:
        f"{base_dir}04_STA/filter.ok",
        f"{base_dir}04_STA/del.pair"
    shell:
        '''
        cd "{base_dir}04_STA/"
        : > del.pair
        for sam in {lines}; do
        echo $sam
        cd {base_dir}04_STA/$sam
        Rscript {script_dir}/STA/sta.r 
        cat delAB.pair >>../del.pair
        done
        cd "{base_dir}04_STA/"
        touch filter.ok
        '''



rule gene_filter_file: ##这个filt很慢 之后注意一下记得改一下 这里是把所有的pair放在一起
    input:
        "{base_dir}04_STA/{line}/ALL.SD.init",
        "{base_dir}04_STA/{line}/header",
        f"{base_dir}04_STA/del.pair"
    output:
       "{base_dir}04_STA/{line}/ALL.SD.filt",
    shell:
        '''
        cd "{base_dir}04_STA/"
        cd {base_dir}04_STA/{wildcards.line}
Rscript -e 'library(data.table)
library(dplyr)
library(igraph)
data<-fread("ALL.SD.init")
header<-fread("header")
colnames(data)<-colnames(header)
delpair<-fread("../del.pair",header=FALSE)
# 判断是否为空：如果行数大于 0，则执行过滤
if (nrow(delpair) > 0) {{
colnames(delpair)<-c("B","A")
delpair<-distinct(delpair)
data <- data[!delpair, on = c("A","B")]
}}
fwrite(data,"ALL.SD.filt")
'
        '''
