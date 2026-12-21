graph_anchor=config["graph_anchor"]
import os, re

candi_dir=config['candi_dir']

import os
import os
import glob
import msgpack
import lmdb
import pandas as pd
import shutil
import glob
import json

candi_dir=config['candi_dir']
base_dir=config['base_dir']
script_dir=config['script_dir']
data_dir=config['data_dir']
pro_name=config['name']
VCF=config["vcf"]
GFA=config["gfa"]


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







rm=base_dir+"/01_intersim/RM.bed"


ALLSAM=name
lines=name

SAMRMTRF=base_dir+"/02_refSD/sam_cor/2_ALIGN/"




rule all:
    input:
        expand("{base_dir}04_STA/{line}/ALL.SD.init",base_dir=base_dir,line=lines),
        f"{base_dir}04_STA/filter.ok",
        expand("{base_dir}04_STA/{line}/ALL.SD.filt",base_dir=base_dir,line=lines),
        expand("{base_dir}04_STA/{line}/REFINE.OK",base_dir=base_dir,line=lines),







rule refine_END:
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
        bash {script_dir}/ref_SD/sam_sd/scripts/run_rm_trf.sh rmin.in {wildcards.line} "x"  {script_dir}/ref_SD/sam_sd/scripts/ $fa
        cat <(cat ../RMTRF/RMSAT.sat |awk -v sam=$sam 'OFS="\\t"{{print sam$1,$2,$3,"Satellite"}}') <(cat rm.out |cut -f 1-3,5 )  >allsat
        cat rm_trf.s.bed  <(cat ../RMTRF/RMTRF.rmtrf  |awk -v sam=$sam 'OFS="\\t"{{print sam$1,$2,$3}}' ) >allrmtrf
        bash {script_dir}/ref_SD/sam_sd/scripts/transe.sh allrmtrf allrmtrf.trane
        bash {script_dir}/ref_SD/sam_sd/scripts/endfilt.sh allsat allrmtrf.trane ../t2tsdminimap/T2T.fix.sd T2T.fix.sd.filin.bedend
        Rscript -e 'library(data.table)
        data<-fread("../t2tsdminimap/filin.bedend")
        data2<-fread("T2T.fix.sd.filin.bedend")
        END=rbind(data,data2,fill=TRUE)
        fwrite(END,"T2T_SD.END",sep="\\t")'
        mkdir -p {base_dir}/03_nonref/02_ITER/3_PAIR_PATH/{wildcards.line}/t2tsdminimap_refine
        cd {base_dir}/03_nonref/02_ITER/3_PAIR_PATH/{wildcards.line}/t2tsdminimap_refine
        cat ../t2tsdminimap/T2T.fix.sd |tail -n +2 |awk '{{print $1"\\n"$2}}'   |tr ":" "\\t" >tem
        paste <(cat tem|cut -f1)   <(cat tem  |cut -f2|tr "-" "\\t") >tem1
        bash {script_dir}/ref_SD/sam_sd/scripts/transe.sh tem1 tem2
        cat tem2|bedtools sort |bedtools merge >t2trm
        bedtools coverage -a t2trm -b <(cat {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF3/RMTRFSAT.region |awk -v sam=$sam '{{print sam$1"\\t"$2"\\t"$3}}' ) |awk '$7!=1'  >rmin.in
        fa={data_dir}FA/{wildcards.line}.fa
        bash {script_dir}/ref_SD/sam_sd/scripts/run_rm_trf.sh rmin.in {wildcards.line} "x"  {script_dir}/ref_SD/sam_sd/scripts/ $fa
        cat <(cat {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF3/RMSAT.sat |awk -v sam=$sam 'OFS="\\t"{{print sam$1,$2,$3,"Satellite"}}') <(cat rm.out |cut -f 1-3,5 )  >allsat
        cat rm_trf.s.bed  <(cat {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF3/RMTRF.rmtrf  |awk -v sam=$sam 'OFS="\\t"{{print sam$1,$2,$3}}' ) >allrmtrf
        bash {script_dir}/ref_SD/sam_sd/scripts/transe.sh allrmtrf allrmtrf.trane
        bash {script_dir}/ref_SD/sam_sd/scripts/endfilt.sh allsat allrmtrf.trane ../t2tsdminimap/T2T.fix.sd T2T.fix.sd.filin.bedend
        Rscript -e 'library(data.table)
        data<-fread("../t2tsdminimap/filin.bedend")
        data2<-fread("T2T.fix.sd.filin.bedend")
        END=rbind(data,data2,fill=TRUE)
        fwrite(END,"iter.END",sep="\\t")'
        mkdir -p {base_dir}/03_nonref/03_DUP/3_PAIR_PATH/{wildcards.line}/t2tsdminimap_refine
        cd {base_dir}/03_nonref/03_DUP/3_PAIR_PATH/{wildcards.line}/t2tsdminimap_refine
        cat ../t2tsdminimap/T2T.fix.sd |tail -n +2 |awk '{{print $1"\\n"$2}}'   |tr ":" "\\t" >tem
        paste <(cat tem|cut -f1)   <(cat tem  |cut -f2|tr "-" "\\t") >tem1
        bash {script_dir}/ref_SD/sam_sd/scripts/transe.sh tem1 tem2
        cat tem2|bedtools sort |bedtools merge >t2trm
        bedtools coverage -a t2trm -b <(cat {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF3/RMTRFSAT.region |awk -v sam=$sam '{{print sam$1"\\t"$2"\\t"$3}}' ) |awk '$7!=1'  >rmin.in
        fa={data_dir}FA/{wildcards.line}.fa
        bash {script_dir}/ref_SD/sam_sd/scripts/run_rm_trf.sh rmin.in {wildcards.line} "x"  {script_dir}/ref_SD/sam_sd/scripts/ $fa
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



rule gene_filter_file:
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
if (nrow(delpair) > 0) {{
colnames(delpair)<-c("B","A")
delpair<-distinct(delpair)
data <- data[!delpair, on = c("A","B")]
}}
fwrite(data,"ALL.SD.filt")
'
        '''
