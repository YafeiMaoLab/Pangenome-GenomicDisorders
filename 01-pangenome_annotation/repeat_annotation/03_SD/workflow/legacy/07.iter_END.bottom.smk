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
        f"{base_dir}03_nonref/02_ITER/2_SD_GENE/ALL.PAIR",
        expand("{base_dir}03_nonref/02_ITER/3_PAIR_PATH/{line}/t2tsdminimap/all.end.statistics.filt",base_dir=base_dir,line=lines),
        expand("{base_dir}03_nonref/02_ITER/3_PAIR_PATH/{line}/t2tsdminimap/iter.END",base_dir=base_dir,line=lines)
        

rule clear_pair_iter:
    input:
        f"{base_dir}03_nonref/02_ITER/2_SD_GENE/PATH_SPLIT/PATH.SPLI.OK"
    output:
        "{base_dir}03_nonref/02_ITER/2_SD_GENE/ALL.PAIR"
    shell:
        """
        cd {base_dir}/03_nonref/02_ITER/2_SD_GENE/
        cat */processend/other.end.filt |cut -f 1-6 |sort |uniq >al.pair
        Rscript -e '
        library(data.table)
        library(dplyr)
        data <- fread("al.pair")
        if (nrow(data) == 0) {{
            file.create("ALL.PAIR")
            quit(save="no")
        }}
        data$A <- paste(data$V1, data$V2, data$V3, sep="@")
        data$B <- paste(data$V4, data$V5, data$V6, sep="@")
        anchor_dict <- setNames(character(), character())
        if (any(nzchar(trimws(readLines("high_sim_pairs.csv"))))) {{
            anchor <- fread("high_sim_pairs.csv")
            anchor$rep_short <- sapply(strsplit(as.character(anchor$Representative), "@"), function(x) paste(x[-c(1,2)], collapse="@"))
            anchor$red_short <- sapply(strsplit(as.character(anchor$Redundant_Node), "@"), function(x) paste(x[-c(1,2)], collapse="@"))
            anchor_dict <- setNames(anchor$rep_short, anchor$red_short)
        }}
        data$A_mapped <- anchor_dict[data$A]
        data$B_mapped <- anchor_dict[data$B]
        data$A_mapped <- ifelse(is.na(data$A_mapped), data$A, data$A_mapped)
        data$B_mapped <- ifelse(is.na(data$B_mapped), data$B, data$B_mapped)
        result <- distinct(data[,c("A_mapped","B_mapped")])
        ## A_mapped B_mapped 如果左右只是反了一下我也认为冗余
        result$pair_id <- apply(result, 1, function(x) paste(sort(x), collapse="@"))
        result <- distinct(result, pair_id, .keep_all = TRUE)
        result$A_mapped <- sub("@", ":", result$A_mapped, fixed = TRUE)
        result$A_mapped <- sub("@", "-", result$A_mapped, fixed = TRUE)
        result$B_mapped <- sub("@", ":", result$B_mapped, fixed = TRUE)
        result$B_mapped <- sub("@", "-", result$B_mapped, fixed = TRUE)
        result <- result[,c("A_mapped","B_mapped")]
        fwrite(result, "ALL.PAIR", sep="\\t", col.names = FALSE)
        '
        """



rule split_sim_iter:
    input:
        "{base_dir}03_nonref/02_ITER/3_PAIR_PATH/output/{line}.path.OK"
    output:
        "{base_dir}03_nonref/02_ITER/3_PAIR_PATH/output_split/{line}.sim.iter.END",
    shell:
        """
        mkdir -p {base_dir}03_nonref/02_ITER/3_PAIR_PATH/output_split/
        cd {base_dir}03_nonref/02_ITER/3_PAIR_PATH/output_split/
        cat {base_dir}03_nonref/02_ITER/3_PAIR_PATH/output/{wildcards.line}_chr* |awk '$1!=0'>{wildcards.line}.sim.bed.tem
        cat {wildcards.line}.sim.bed.tem |cut -f1 >{wildcards.line}.x
        cat {wildcards.line}.x |tr ":"  "\\t" >{wildcards.line}.x.spli
        cat {wildcards.line}.x.spli |cut -f2 |tr "-" "\\t" >{wildcards.line}.y
        paste <(cat {wildcards.line}.x.spli  |cut -f1 ) {wildcards.line}.y <(cat {wildcards.line}.sim.bed.tem |cut -f 2-) >{wildcards.line}.sim.bed.tem1
        cat {wildcards.line}.sim.bed.tem1 |grep -v "UNKNOW"  |cut -f 1-5,8,9,11 |awk 'OFS="\\t"{{print $1,$2,$3,$6,$4,$5,$7,$8}}' >{wildcards.line}.sim.iter.END 
        """




rule process_line1_samSD_iter: ##yes
    threads: workflow.cores
    input:
        "{base_dir}03_nonref/02_ITER/2_SD_GENE/ALL.PAIR",
        "{base_dir}03_nonref/02_ITER/3_PAIR_PATH/output_split/{line}.sim.iter.END",
    output:
        updaten="{base_dir}03_nonref/02_ITER/3_PAIR_PATH/{line}/t2tsdminimap/all.end.statistics.filt"
    shell:
        """
        mkdir -p {base_dir}/03_nonref/02_ITER/3_PAIR_PATH/{wildcards.line}
        cd {base_dir}03_nonref/02_ITER/3_PAIR_PATH/{wildcards.line}
        Rscript {script_dir}/ref_SD/sam_sd/scripts/T2Tmatch.r {base_dir}/03_nonref/02_ITER/2_SD_GENE/ALL.PAIR "{base_dir}03_nonref/02_ITER/3_PAIR_PATH/output_split/{wildcards.line}.sim.iter.END" 
        cat AL_sim.txt |grep -v "nosam" |tail -n +2|cut -f1,2 |tr "\\t" "\\n" |less -S |sort |uniq >reprocess.pair
        cat AL_sim.txt |grep -v "nosam" |tail -n +2|cut -f1,2 | sort |uniq >reprocess.pairall
        cat AL_sim.txt |grep "nosam" >processnosam.txt ||true ##(这是第二种情况，是找不到对应的区域，相当于是变化极大)
        cat AL_sim.txt |grep -v "nosam" |tail -n +2  >AL_sim_delnosam.txt #B       A       sam1    sim1    sam1_s  sam1_e  sam2    sim2    sam2_s  sam2_e ## B对应2 A对应1 
        [ -d t2tsdminimap ] && rm -r  t2tsdminimap
        [ ! -d t2tsdminimap ] && mkdir -p t2tsdminimap
        cd t2tsdminimap
        fa={data_dir}FA/{wildcards.line}.fa
      [ -f all.paf ] && rm all.paf
      while IFS=$'\t' read -r col1 col2 col3 col4 col5 col6 col7 col8 col9 col10
      do
      minimap2 -c --eqx <(samtools faidx  $fa "$col3":"$col5"-"$col6") <(samtools faidx  $fa "$col7":"$col9"-"$col10" ) -A 5 -B 4 -O 40 -E 1 -s 3000 -t {threads} >>all.paf
      done < ../AL_sim_delnosam.txt
      
      python {script_dir}/ref_SD/sam_sd/scripts/paf2bed.py  --paf  all.paf  --o  all.end.statistics
      cat all.end.statistics  |awk '$10>=0.9 && $11>=1000 && $12>=0.5' >all.end.statistics.filt
     """




rule process_line1_samSD_sim_iter: ##yes
    input:
        rules.process_line1_samSD_iter.output
    output:
        updaten="{base_dir}03_nonref/02_ITER/3_PAIR_PATH/{line}/t2tsdminimap/all.end.statistics.filt.add.sim"
    shell:
        """
        mkdir -p {base_dir}/03_nonref/02_ITER/3_PAIR_PATH/{wildcards.line}
        cd {base_dir}/03_nonref/02_ITER/3_PAIR_PATH/{wildcards.line}/t2tsdminimap
        Rscript -e 'library(data.table)
        library(dplyr)
        data<-fread("all.end.statistics.filt")
        if (file.size("../AL_sim_delnosam.txt") == 0) {{
            data2 <- data.table(refsou=character(), quesou=character(), B=character(),
                               A=character(), A_sim=double(), B_sim=double())
        }} else {{
            data2<-fread("../AL_sim_delnosam.txt", header=FALSE)
            colnames(data2)<-c("B","A","sam1","A_sim", "sam1_s", "sam1_e", "sam2","B_sim","sam2_s","sam2_e" )## B对应2 A对应1 
            data2$quesou <- paste0(data2$sam1, ":", data2$sam1_s, "-", data2$sam1_e)
            data2$refsou <- paste0(data2$sam2, ":", data2$sam2_s, "-", data2$sam2_e)
        }}
        data_mer<- distinct(merge(distinct(data),data2[,c("refsou","quesou","B","A","A_sim","B_sim")],by=c("refsou","quesou"),all.x=TRUE))
        data_mer <- data_mer %>%
        add_count(A, B, name = "pair_frequency")
        fwrite(data_mer,"all.end.statistics.filt.add.sim",sep="\\t")'
     """





rule process_line1_samSD_sim1_iter: ##yes
    input:
        rules.process_line1_samSD_sim_iter.output
    output:
        updaten="{base_dir}03_nonref/02_ITER/3_PAIR_PATH/{line}/t2tsdminimap/RM.OK"
    shell:
        """
        cd {base_dir}/03_nonref/02_ITER/3_PAIR_PATH/{wildcards.line}/t2tsdminimap
        head -n 1 all.end.statistics.filt.add.sim>header
        cat header <(cat all.end.statistics.filt.add.sim |tail -n +2 |awk '$21==1 && $19>=0.95 && $20>=0.95 && $15>=0.95 && $16>=0.95' )   >T2T.fix.sd
        cat header <(cat all.end.statistics.filt.add.sim |tail -n +2 |awk '!($21==1 && $19>=0.95 && $20>=0.95 && $15>=0.95 && $16>=0.95)') >T2T.poly.sd
        cat T2T.poly.sd |tail -n +2 |awk '{{print $1"\\n"$2}}'   |tr ":" "\\t" >tem
        paste <(cat tem|cut -f1)   <(cat tem  |cut -f2|tr "-" "\\t") >tem1
        bash {script_dir}/ref_SD/sam_sd/scripts/transe.sh tem1 tem2
        cat tem2|bedtools sort |bedtools merge >t2trm
        sam=$(head -n 1  t2trm |cut -f1 |tr "#" "\\t" |awk '{{print $1"#"$2"#"}}')
        bedtools coverage -a t2trm -b <(cat {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF3/RMTRFSAT.region |awk -v sam=$sam '{{print sam$1"\\t"$2"\\t"$3}}' ) |awk '$7!=1'  >rmin.in
        echo "A"
        fa={data_dir}FA/{wildcards.line}.fa
        bash {script_dir}/ref_SD/sam_sd/scripts/run_rm_trf.sh rmin.in {wildcards.line} "x"  {script_dir}/ref_SD/sam_sd/scripts/ $fa  ##这步为跑trf和rm  
        touch RM.OK
     """




rule process_line1_samSD_sim2_iter: ##yes
    input:
        rules.process_line1_samSD_sim1_iter.output
    output:
        updaten="{base_dir}03_nonref/02_ITER/3_PAIR_PATH/{line}/t2tsdminimap/iter.END"
    shell:
        """
        cd {base_dir}/03_nonref/02_ITER/3_PAIR_PATH/{wildcards.line}/t2tsdminimap
        sam=$(head -n 1  t2trm |cut -f1 |tr "#" "\\t" |awk '{{print $1"#"$2"#"}}')
        cat <(cat {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF3/RMSAT.sat |awk -v sam=$sam 'OFS="\\t"{{print sam$1,$2,$3,"Satellite"}}') <(cat rm.out |cut -f 1-3,5 )  >allsat
        cat rm_trf.s.bed  <(cat {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF3/RMTRF.rmtrf  |awk -v sam=$sam 'OFS="\\t"{{print sam$1,$2,$3}}' ) >allrmtrf
        bash {script_dir}/ref_SD/sam_sd/scripts/transe.sh allrmtrf allrmtrf.trane
        bash {script_dir}/ref_SD/sam_sd/scripts/endfilt.sh allsat allrmtrf.trane T2T.poly.sd filin.bedend
        Rscript -e 'library(data.table)
        data<-fread("filin.bedend")
        data2<-fread("T2T.fix.sd")
        END=rbind(data,data2,fill=TRUE)
        fwrite(END,"iter.END",sep="\\t")'
     """



# rule merge_split_pair: ##yes
#     input:
#         rules.merge_pair.output
#     output:
#         "{base_dir}/03_nonref/02_ITER/2_SD_GENE/{line}/processend/y.temp"
#     shell:
#         '''
#         cd  {base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/processend
#         if [ -s filt_split.path ]; then
#             cat filt_split.path  |awk 'OFS="\\t"{{print $12,$10,$11}}' >x.temp
#             bedtools intersect -a x.temp -b x.temp -wa -wb -f 0.95 -r  |awk '$2!=$5 && $3!=$6' >y.temp
#         else
#             touch filt_split.path
#             touch y.temp
#         fi
        
#         '''


rule filt_pair: ##yes
    input:
        expand("{base_dir}/03_nonref/02_ITER/2_SD_GENE/{line}/processend/y.temp", line=lines,base_dir=base_dir)
    output:
        "{base_dir}/03_nonref/02_ITER/2_SD_GENE/allpair.sort.END.e"
    shell:
        '''
        cd {base_dir}/03_nonref/02_ITER/2_SD_GENE/
        python {script_dir}nonref_SD/scripts/filter2.py --b {base_dir} --s {sam_list}
        less -S allpair.sort.END |cut -f 2-5 |sort |uniq >allpair.sort.END.e
        '''


rule gene_simapa2: 
    input:
        W="{base_dir}/02_refSD/sam_cor/Wpath/{sam}.W",  # WCOM=rules.gene_Wpath.output,
        pain="{base_dir}/03_nonref/02_ITER/2_SD_GENE/allpair.sort.END.e"
    output:
        output_bed="{base_dir}03_nonref/02_ITER/3_PAIR_PATH/output/{sam}can_sd.corregion.bed",  # 目标输出文件
        time_output="{base_dir}03_nonref/02_ITER/3_PAIR_PATH/time/{sam}.output.txt",  # 时间输出
        time_log="{base_dir}03_nonref/02_ITER/3_PAIR_PATH/time/{sam}.txt",  # 日志输出
    params:
        dbpath="{base_dir}/02_refSD/sam_cor/"  # 数据库路径
    shell:
        '''
        cd {base_dir}/03_nonref/02_ITER/3_PAIR_PATH
        python {script_dir}/ref_SD/sam_sd/scripts/iterpansd.py --W {input.W} --S {wildcards.sam} --i {input.pain} --o {output.output_bed} --p {params.dbpath} > {output.time_output} 2> {output.time_log} ##这里面有个bedtools路径需要改 iterpansd.py 也可以改为两步骤 iterpansd1.py iterpansd2.py  
        '''

rule pair_trans: ##yes
    input:
        expand("{base_dir}/03_nonref/02_ITER/2_SD_GENE/{line}/processend/other.end.filt",base_dir=base_dir,line=lines),
        pain="{base_dir}/03_nonref/02_ITER/2_SD_GENE/allpair.sort.END.e"
    output:
        "{base_dir}/03_nonref/02_ITER/2_SD_GENE/ALLPAIR/{line}.SD.trans" 
    shell:
        '''
        mkdir -p {base_dir}/03_nonref/02_ITER/2_SD_GENE/ALLPAIR/
        cd {base_dir}/03_nonref/02_ITER/2_SD_GENE/ALLPAIR/
        cat {base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/processend/other.end.filt  |awk '{{print $1":"$2"-"$3"\\t"$4":"$5"-"$6}}' >{wildcards.line}.SD.pair
        python {script_dir}nonref_SD/scripts/trans_pair.py --i {wildcards.line}.SD.pair --tran {base_dir}/03_nonref/02_ITER/2_SD_GENE/df.pair.END   --o {wildcards.line}.SD.trans

        
        '''

rule gene_uniqtran:
    input:
        expand("{base_dir}/03_nonref/02_ITER/2_SD_GENE/ALLPAIR/{line}.SD.trans",base_dir=base_dir,line=lines),
    output:
        f"{base_dir}/03_nonref/02_ITER/2_SD_GENE/tranall.uniq"
    run:
        import subprocess
        import pandas as pd
        commo="cat "+base_dir+"/03_nonref/02_ITER/2_SD_GENE/ALLPAIR/*.trans |sort |uniq >"+base_dir+"/03_nonref/02_ITER/2_SD_GENE/tranall"
        subprocess.run(commo, shell=True)
        T2Tpos = pd.read_csv(base_dir+"/03_nonref/02_ITER/2_SD_GENE/tranall",sep="\t",header=None)
        T2Tpos['sorted_pair'] = T2Tpos.apply(lambda row: tuple(sorted([row[0], row[1]])), axis=1)
        T2Tpos_unique = T2Tpos.drop_duplicates(subset='sorted_pair').drop(columns='sorted_pair')
        T2Tpos_unique.to_csv(base_dir+"/03_nonref/02_ITER/2_SD_GENE/tranall.uniq", index=False, header=False,sep="\t")



rule gene_align:
    threads: workflow.cores
    input:
        W="{base_dir}/02_refSD/sam_cor/Wpath/{sam}.W",
        corpath="{base_dir}03_nonref/02_ITER/3_PAIR_PATH/output/{sam}can_sd.corregion.bed",
        staal=f"{base_dir}/03_nonref/02_ITER/2_SD_GENE/tranall.uniq"
    output:
        "{base_dir}/03_nonref/02_ITER/2_SD_GENE/{sam}/ALIGN/{sam}.all1.end.statistics"
    shell:
        '''
        mkdir -p {base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.sam}/ALIGN
        cd {base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.sam}/ALIGN
        cat {input.W} |cut -f 2-6 |awk 'OFS="\\t"{{print $0,$1"_"$2"_"$3"_"$4"_"$5}}' |less -S >{wildcards.sam}.init.W
        cat "{base_dir}03_nonref/02_ITER/3_PAIR_PATH/output/{wildcards.sam}can_sd.corregion.bed" |tail -n +2| sed "s/_rows_/\\t/" | less -S >{wildcards.sam}.pos
        python {script_dir}nonref_SD/scripts/trans_pair_w.py --pos {wildcards.sam}.pos --W {wildcards.sam}.init.W --o {wildcards.sam}.uniqpair --trans "{base_dir}/03_nonref/02_ITER/2_SD_GENE/tranall.uniq"
        less -S {wildcards.sam}.uniqpair |tr ":" "\\t" |awk 'BEGIN{{OFS="\\t"}} {{gsub("-", "\\t", $2); gsub("-", "\\t", $4); print}}' -  |cut -f 1-6 >{wildcards.sam}.minimapin
        less -S {wildcards.sam}.minimapin |sort |uniq |awk '!($1==$4 && (($5<=$2 && $6>=$2)||($5<=$3 && $6>=$3)||($2<=$5 && $3>=$5)||($2<=$6 && $3>=$6)))'  >{wildcards.sam}.minimapin1
        fa={DATA_dir}/FA/{wildcards.sam}.fa
        less -S {wildcards.sam}.minimapin1 |cut -f 1-3 |sort |uniq >{wildcards.sam}.left
        rm -f {wildcards.sam}.paf
        while IFS=$'\\t' read -r col1 col2 col3
        do
            awk -F "\\t" -v col1="$col1" -v col2="$col2" -v col3="$col3" '$1==col1 && $2==col2 && $3==col3' {wildcards.sam}.minimapin1 > {wildcards.sam}.right
            cat {wildcards.sam}.right
            minimap2 -c --eqx <(samtools faidx $fa "$col1:$col2-$col3") <(samtools faidx $fa $(cat {wildcards.sam}.right |awk '{{print $4":"$5"-"$6}}'))   -A 5 -B 4 -O 40 -E 1 -s 3000 -t {threads} >> {wildcards.sam}.paf
        done <{wildcards.sam}.left
        python {script_dir}/ref_SD/sam_sd/scripts/paf2bed.py  --paf  {wildcards.sam}.paf  --o {wildcards.sam}.all1.end.statistics
        '''


rule run_rm_sam:
    input:
        "{base_dir}/03_nonref/02_ITER/2_SD_GENE/{sam}/ALIGN/{sam}.all1.end.statistics"
    output:
        "{base_dir}/03_nonref/02_ITER/2_SD_GENE/{sam}/ALIGN/{sam}.eebed.rev.out",
        "{base_dir}03_nonref/02_ITER/2_SD_GENE/{sam}/ALIGN/{sam}.ITER.SD.al"
    shell:
        '''
        cd {base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.sam}/ALIGN
        [ -d "lefdic" ] && rm -r lefdic
        mkdir lefdic
        [ -d "rigdic" ] && rm -r rigdic
        mkdir rigdic
        samfa={DATA_dir}/FA/{wildcards.sam}.fa
        cat {wildcards.sam}.all1.end.statistics |tail -n +2 |cut -f 1-3 >./lefdic/lef.bed
        cat {wildcards.sam}.all1.end.statistics |tail -n +2|cut -f 4-6 >./rigdic/rig.bed
        cd lefdic
        bash {script_dir}nonref_SD/scripts/run_rm_trf.sh lef.bed $samfa
        cd ..
        cd rigdic
        bash {script_dir}nonref_SD/scripts/run_rm_trf.sh rig.bed $samfa
        cd ..
        cat lefdic/rm_trf.s.bed rigdic/rm_trf.s.bed  |bedtools sort |bedtools merge >rm_trf.ee.bed
        cat lefdic/rm.out rigdic/rm.out >rm.ee.out
        cat {wildcards.sam}.all1.end.statistics |cut -f 1-12 >{wildcards.sam}.eebed 
        bash {script_dir}nonref_SD/scripts/endfilt.sh {wildcards.sam}.eebed rm.ee.out rm_trf.ee.bed {wildcards.sam}.eebed.rev.out
        cd {base_dir}03_nonref/02_ITER/2_SD_GENE/{wildcards.sam}/ALIGN/
        python {script_dir}/SD_SUM/scripts/trans_pair2.py --pos "{base_dir}03_nonref/02_ITER/2_SD_GENE/{wildcards.sam}/ALIGN/{wildcards.sam}.pos" --W {wildcards.sam}.init.W --o {wildcards.sam} --pair "{base_dir}03_nonref/02_ITER/2_SD_GENE/tranall.uniq"
        python {script_dir}/SD_SUM/scripts/construct_dict.py --pair "{base_dir}03_nonref/02_ITER/2_SD_GENE/tranall.uniq" --sam {wildcards.sam} --scp {script_dir}/ref_SD/sam_sd/scripts/filter_sam_SD.r
        
        '''


rule sta_end:
    input:
        expand("{base_dir}/03_nonref/02_ITER/2_SD_GENE/{sam}/ALIGN/{sam}.eebed.rev.out",base_dir=base_dir, sam=ALLSAM)
    output:
        "{base_dir}/03_nonref/non_ref.OK"
    shell:
        '''
        touch {output}
        '''



