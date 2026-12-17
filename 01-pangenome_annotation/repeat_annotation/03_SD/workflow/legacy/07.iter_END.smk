sd_aligner = workflow.basedir + "/../scripts/refine_alignment.py"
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







rm=base_dir+"/01_intersim/RM.bed"


ALLSAM=name ###including reference
lines=name
PAF_PARTS = ["{:02d}".format(i) for i in range(1, 51)]

SAMRMTRF=base_dir+"/02_refSD/sam_cor/2_ALIGN/" ###每个样本对应的RM和TRF的区域

rule all:
    input:
        f"{base_dir}03_nonref/exist.OK",
        expand("{base_dir}03_nonref/01_simpath/{chr}.SPLI.OK",base_dir=base_dir, chr=allchrom),
        f"{base_dir}03_nonref/01_simpath/CHR.AL.OK",
        expand("{base_dir}03_nonref/01_simpath/{line}/{line}.OK",base_dir=base_dir, line=lines),
        expand("{base_dir}03_nonref/02_ITER/1_SD_CANPATH/output/{line}.path.OK",base_dir=base_dir, line=lines),
        expand("{base_dir}03_nonref/02_ITER/1_SD_CANPATH/output_split/{line}.cor.sam",base_dir=base_dir, line=lines),
        expand("{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/newin",base_dir=base_dir, line=lines),
        expand("{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/filt/beforegroup.txt",base_dir=base_dir, line=lines),
        expand("{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/SPLIT.OK",base_dir=base_dir, line=lines),
        f"{base_dir}03_nonref/02_ITER/2_SD_GENE/gene_paf.OK",
        expand("{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/minimapspnow/all1.end.statistics",base_dir=base_dir, line=lines),
        expand("{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/processend/filin.bedend",base_dir=base_dir, line=lines),
        expand("{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/processend/{line}.iter_sd.in",base_dir=base_dir, line=lines),









rule EXIST_VALI: ##yes
    input:
        expand("{candi_dir}02_index_construction/inter_seg/{chr}/sim_n.out",candi_dir=candi_dir, chr=allchrom)
    output:
        f"{base_dir}03_nonref/exist.OK"
    shell:
        '''
        mkdir -p {base_dir}03_nonref/
        cd {base_dir}03_nonref/
        touch {output}
        '''


rule gene_samsim_spli: ##yes
    input:
        rules.EXIST_VALI.output
    output:
        expand("{base_dir}03_nonref/01_simpath/{chr}.win.txt",base_dir=base_dir, chr=allchrom)
    shell:
        '''
        mkdir -p {base_dir}03_nonref/01_simpath/
        cd {base_dir}03_nonref/01_simpath/
        for subchr in {allchrom}; do
        cat {candi_dir}02_index_construction/inter_seg/${{subchr}}/sim_n.out   |cut -f 2- >${{subchr}}.sim.temp
        cat {candi_dir}02_index_construction/inter_seg/${{subchr}}/sim_n.out   |cut -f 1 >${{subchr}}.win.txt
        done
        '''

######ADD ACRO FILTER RULE


rule gene_samsim: ##yes
    input:
        rules.gene_samsim_spli.output
    output:
        # corespos=f"{base_dir}03_nonref/01_simpath/CHM13_APG_HPRC_HGSVC.pos_iter.txt",
        "{base_dir}03_nonref/01_simpath/{chr}.SPLI.OK"
    shell:
        '''
        mkdir -p {base_dir}03_nonref/01_simpath/
        cd {base_dir}03_nonref/01_simpath/
        IFS=$'\\t' read -r -a col_names < <(head -n 1 {wildcards.chr}.sim.temp)
        cols=${{#col_names[@]}}
        for ((j=1; j<=cols; j++)); do
            cut -f$j {wildcards.chr}.sim.temp > {wildcards.chr}_"${{col_names[j-1]}}.txt"
        done 
        for ((j=1; j<=cols; j++)); do
            paste {wildcards.chr}.win.txt {wildcards.chr}_"${{col_names[j-1]}}.txt" |tail -n +2 |tr ":" "\\t" |tr "-" "\\t"  |grep -v "e" |grep -v "win"  |awk '$4>=0.3'  |bedtools sort |bedtools merge > {wildcards.chr}_"${{col_names[j-1]}}.sim.sd.bed" 
        done 
        rm {wildcards.chr}_T2TCHM13.sim.sd.bed
        quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {refname} |cut -f2)
        cat {candi_dir}02_index_construction/inter_seg/{wildcards.chr}/chm13.sim |cut -f 2- |tail -n +2 |tr ":" "\\t" |tr "-" "\\t" |grep -v "e" |grep -v "win"  |awk '$4>=0.3'   |bedtools sort |bedtools merge > {wildcards.chr}_${{quename}}.sim.sd.bed
        touch {wildcards.chr}.SPLI.OK
        '''


rule check_point: ##yes
    input:
        expand("{base_dir}03_nonref/01_simpath/{chr}.SPLI.OK",base_dir=base_dir, chr=allchrom)
    output:
        f"{base_dir}03_nonref/01_simpath/CHR.AL.OK"
    shell:
        '''
        touch {output}
        '''


rule gene_samsim_inte:  ##yes
    input:
        rules.check_point.output
    output:
        "{base_dir}03_nonref/01_simpath/{line}.sim"
    shell:
        """
        cd {base_dir}03_nonref/01_simpath/
        quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
        
        [ -f {wildcards.line}.sim ] && rm {wildcards.line}.sim
        for subchr in {allchrom}; do
        target_file="${{subchr}}_{wildcards.line}.sim.sd.bed"
            
        if [ -f "$target_file" ]; then
            cat "$target_file" >> {wildcards.line}.sim
        fi

        target_file="${{subchr}}_${{quename}}.sim.sd.bed"
        if [ -f "$target_file" ]; then
            cat "$target_file" >> {wildcards.line}.sim
        fi
        done
        """


rule spli_chrom_iter:
    input:
        rules.gene_samsim_inte.output,
        mask=config["mask"],
    output:
        "{base_dir}03_nonref/01_simpath/{line}/{line}.OK"
    shell:
        '''
        mkdir -p {base_dir}03_nonref/01_simpath/{wildcards.line}
        cd {base_dir}03_nonref/01_simpath/{wildcards.line}
        bedtools coverage -a {base_dir}03_nonref/01_simpath/{wildcards.line}.sim  -b {input.mask:q}  |awk '$7==0'  |cut -f 1-3 >CAN.delacro
        quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
        input_file="{candi_dir}/01_preproc/conti_path/${{quename}}_REFcor.pos"
        tail -n +2 "$input_file" | cut -f 11 |less -S |tr "@" "\\t" |awk '{{print $1"#"$2"#"$3}}' >{wildcards.line}.lef.tem
        tail -n +2 "$input_file" | cut -f 9,10,12 > {wildcards.line}.rig.tem
        paste {wildcards.line}.lef.tem {wildcards.line}.rig.tem >{wildcards.line}.tem
        
        for subchr in {allchrom}; do
        cat CAN.delacro | awk -v chr=${{subchr}} '$1 ~ (chr "$")'  > can.mer.${{subchr}}.bed
        chrval=$(cat "{candi_dir}01_preproc/chr_pair.lis.END" |grep ${{subchr}}$ |cut -f2)
        bedtools intersect -a can.mer.${{subchr}}.bed -b <(cat "{candi_dir}01_preproc/spli_reg/${{subchr}}.posCHM.txt" |awk -v chr=$chrval 'OFS="\\t"{{print chr,$2,$3,$4,$5}}' ) -wa -wb|awk 'OFS="\\t"{{print $1":"$2"-"$3,$4,$5,$6,$7,$8}}' >can.mer.${{subchr}}.inter.txt
        # Rscript {script_dir}/ref_SD/sam_sd/scripts/SDgenepath.r can.mer.${{subchr}}.inter.txt can.mer.${{subchr}}.path.txt
        bedtools intersect -a can.mer.${{subchr}}.bed -b {wildcards.line}.tem -wa -wb  |cut -f 1-3,7>${{quename}}_${{subchr}}can_sd.in
      
        done
        rm *{wildcards.line}*tem
        touch {wildcards.line}.OK
        '''




rule gene_simapa: ##yes
    input:
        rules.spli_chrom_iter.output
    output:
         "{base_dir}03_nonref/02_ITER/1_SD_CANPATH/output/{line}.path.OK"
    shell:
        '''
        cd {base_dir}03_nonref/02_ITER/1_SD_CANPATH
        mkdir -p {base_dir}03_nonref/02_ITER/1_SD_CANPATH/output
        quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
        
        for subchr in {allchrom}; do
        python {script_dir}/nonref_SD/scripts/1.iter_pansd_sam.py  --S ${{quename}} --c ${{subchr}} --l {base_dir}03_nonref/01_simpath/{wildcards.line}/ --p {graph_anchor} --i {base_dir}03_nonref/01_simpath/{wildcards.line}/can.mer.${{subchr}}.inter.txt --o  "{base_dir}03_nonref/02_ITER/1_SD_CANPATH/output/{wildcards.line}_${{subchr}}can_sd.cor.higncon"
        done
        cd {base_dir}03_nonref/02_ITER/1_SD_CANPATH/output
        touch {wildcards.line}.path.OK

        '''



rule split_sim_iter:
    input:
        rules.gene_simapa.output
    output:
        "{base_dir}03_nonref/02_ITER/1_SD_CANPATH/output_split/{line}.cor.sam"
    shell:
        """
        mkdir -p {base_dir}03_nonref/02_ITER/1_SD_CANPATH/output_split/
        cd {base_dir}03_nonref/02_ITER/1_SD_CANPATH/output_split/
        for file in {base_dir}/03_nonref/02_ITER/1_SD_CANPATH/output/{wildcards.line}_chr*; do
          tail -n +2 "$file"
        done > {wildcards.line}.sim.bed.tem
        cat {wildcards.line}.sim.bed.tem |cut -f1 >{wildcards.line}.x
        cat {wildcards.line}.x |tr ":"  "\\t" >{wildcards.line}.x.spli
        cat {wildcards.line}.x.spli |cut -f2 |tr "-" "\\t" >{wildcards.line}.y
        paste <(cat {wildcards.line}.x.spli  |cut -f1 ) {wildcards.line}.y <(cat {wildcards.line}.sim.bed.tem |cut -f 2-) >{wildcards.line}.sim.bed.tem1
        cat {wildcards.line}.sim.bed.tem1 |grep -v "UNKNOW" |grep "chr" |cut -f 1-5,8,9,11 |awk 'OFS="\\t"{{print $1,$2,$3,$6,$4,$5,$7,$8}}' >{wildcards.line}.sim.bed.END 
        cat {wildcards.line}.sim.bed.END |cut -f8 |sed -E 's/_([012])$/#\\1/' >{wildcards.line}.name.chan
        paste <(cat {wildcards.line}.sim.bed.END |cut -f 1-7) {wildcards.line}.name.chan >{wildcards.line}.sim.bed.END.n
        cat {wildcards.line}.sim.bed.END.n |awk 'OFS="\\t"{{print $8"#"$4,$5,$6}}' >{wildcards.line}.cor.sam
        
        """



rule gene_win_sim:
    input:
        samsim=rules.split_sim_iter.output,
        samother="{base_dir}02_refSD/sam_cor/2_ALIGN/other/{line}.other",
        samdup="{base_dir}02_refSD/sam_cor/2_ALIGN/DUPPANSD/{line}.dupsd"
    output:
        "{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/newin"
    shell:
        """
        mkdir -p {base_dir}03_nonref/02_ITER/2_SD_GENE/{wildcards.line}
        cd {base_dir}03_nonref/02_ITER/2_SD_GENE/{wildcards.line}
        bedtools subtract  -a {input.samother} -b  <(cat {input.samdup}|cut -f 1-3)  >{wildcards.line}.other_n
        bedtools intersect -a <(cat {input.samsim} |sed 's/\\.0//g') -b {wildcards.line}.other_n |bedtools sort |bedtools merge >winbef.bed
        bedtools makewindows -b winbef.bed -w 1000 -s 500 > {output}
        """



rule prallel_kmercal: ##yes
    input:
        win_bed=rules.gene_win_sim.output
    output:
        output_bed="{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/filt/beforegroup.txt", #    threads: 7

    shell:
        """
        cd {base_dir}03_nonref/02_ITER/2_SD_GENE/{wildcards.line}
        rm -r filt || true
        rm *.txt || true
        rm *.pkl || true
        python {script_dir}/ref_SD/SD_cordi/scripts/simcountnew.py --fa {data_dir}/FA/{wildcards.line}.fa --i newin
        python {script_dir}/ref_SD/SD_cordi/scripts/writxt.py ## 30 cores
        rm *.pkl || true
        python {script_dir}/nonref_SD/scripts/para_kmer_wri_n.py --s {script_dir}/nonref_SD/scripts/filtpair.r
        rm *.txt || true
        """


rule cluster_expand: ##yes
    threads: workflow.cores
    input:
        bef=rules.prallel_kmercal.output
    output:
        outbed="{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/SPLIT.OK"
    shell:
        """
        cd {base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/filt
        if [ -s "beforegroup.init" ]; then
            cp beforegroup.init ./beforegroup.txt
        else
            cp {input.bef} ./beforegroup.init
        fi
        cat beforegroup.txt  |cut -f 1-3| sort|uniq -c|awk '$1>100' >x
        cat beforegroup.txt  |cut -f 4-6| sort|uniq -c|awk '$1>100' >y
        cat x y|awk 'OFS="\\t"{{print $2,$3,$4}}' >rmin
        bedtools coverage -a rmin -b {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF2/RMTRFSAT.region |awk '$7!=1' >rmin.in
        fa={data_dir}FA/{wildcards.line}.fa
        if [ -s "rmin.in" ]; then
            bash {script_dir}/ref_SD/sam_sd/scripts/run_rm_trf.sh rmin.in {wildcards.line} "x"  {script_dir}/ref_SD/sam_sd/scripts/ $fa  ##这步为跑trf和rm  
        else
            touch rm.out
            touch rm_trf.s.bed
        fi
        bedtools coverage -a rmin -b <(cat rm_trf.s.bed {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF2/RMTRF.rmtrf)  |awk '$7>=0.9'|cut -f 1-3 >del.pair
        if [ -s del.pair ]; then
          awk 'NR==FNR {{a[$1,$2,$3]; next}} !($1,$2,$3) in a' del.pair beforegroup.txt >beforegroup.filt1.txt
          awk 'NR==FNR {{a[$1,$2,$3]; next}} !($4,$5,$6) in a' del.pair beforegroup.filt1.txt >beforegroup.filt.txt
          cp beforegroup.filt.txt beforegroup.txt
        fi
        
        cp beforegroup.txt ../
        Rscript {script_dir}/nonref_SD/scripts/splitgroup.r {base_dir}03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/filt/split {base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/
        cd split
        python {script_dir}/nonref_SD/scripts/gene_chr_para.py -b {base_dir}03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/filt/split/ -f $fa -t {threads} 
        # snakemake -s /home/jmhan/pansdall/SD1.smk  --config base_dir={base_dir}03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/filt/split/ fa=$fa -j 40 ##记得路径加/
        touch  {output.outbed}
        """



rule expandt2trmtrf: ##yes
    input:
        ha=rules.cluster_expand.output,
    output:
        outbed="{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/expand.out",
    shell:
        """
        cd {base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/filt/split
        cat {base_dir}03_nonref/02_ITER/1_SD_CANPATH/output_split/{wildcards.line}.sim.bed.END.n |awk 'OFS="\\t"{{print $1,$2,$3,$8"#"$4,$5,$6}}' |sed 's/\\.0//g' >winsim_t2t.bed
        bash {script_dir}/nonref_SD/scripts/expandall.sh "{base_dir}01_intersim/rm_trf_cut1M.bed"  {data_dir}FA/{wildcards.line}.fa.fai  {script_dir}/ref_SD/sam_sd/scripts/expand_pansd.r ###bash /home/jmhan/pansdall/expandall.sh /home/jmhan/pangenome/WGSfea/allW/APG3allWnew/scripts/t2trmtrf.cut1M.bed  /home/jmhan/allfa/CHM13-APGp1-HPRCp1-HGSVCp3fa/C001-CHA-E01-Mat.fa.fai  /home/jmhan/pangenome/WGSfea/sdseq/expand_pansd.r
        rm rigin|| true
        rm lefin|| true
        rm *pair|| true
        rm *end.txt|| true
        cp {base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/filt/split/expand.out {output.outbed}
        """

rule expandt2trmtrf1: ##yes
    input:
        f"{base_dir}03_nonref/02_ITER/2_SD_GENE/{{line}}/expand.out",
    output:
        parts = expand(f"{base_dir}03_nonref/02_ITER/2_SD_GENE/{{{{line}}}}/minimapsplit/part_{{i}}",i=["{:02d}".format(i) for i in range(1, 51)])
    shell:
        """
        mkdir -p {base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/minimapsplit
        cd {base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/minimapsplit
        split -n l/50 {input} --numeric-suffixes=1 --suffix-length=0 part_
        """


rule gene_expan_end: ##yes
    input:
        expand("{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/expand.out",line=lines,base_dir=base_dir)
    output:
        "{base_dir}03_nonref/02_ITER/2_SD_GENE/gene_expand.OK"
    shell:
        '''
        touch {output}
        '''


rule minimap_reg: ##yes
    threads: 4
    input:
        last=rules.gene_expan_end.output,
        allmini="{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/minimapsplit/part_{i}"
    output:
        paf="{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/minimapspnow/part_{i}.paf"
    shell:
        '''
        cd "{base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/minimapsplit"
        if [ -s {input.allmini} ]; then
        prefix=$(basename {input.allmini})
        minimap_dir="{base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/minimapspnow"
        less -S {input.allmini} |awk '$1==$4 && $2<=$6 && $3>=$5' >$minimap_dir/$prefix.inter ||true
        if [ -s $minimap_dir/$prefix.inter ];then
        cat $minimap_dir/$prefix.inter |sort -k1,1 -k2,2n -k3,3n  | awk 'OFS="\\t" {{print $1,$2+1,$3,$4,$5+1,$6}}' > $minimap_dir/$prefix.inter.bed
        less -S $minimap_dir/$prefix.inter.bed |cut -f 1-3 |sort |uniq >$minimap_dir/$prefix.left
        while IFS=$'\\t' read -r col1 col2 col3
        do
        awk -v col1="$col1" -v col2="$col2" -v col3="$col3" '$1==col1 && $2==col2 && $3==col3' $minimap_dir/$prefix.inter.bed > $minimap_dir/$prefix.right
        python {sd_aligner:q} minimap2 <(samtools faidx {data_dir}FA/{wildcards.line}.fa  "$col1:$col2-$col3")  <(samtools faidx {data_dir}FA/{wildcards.line}.fa  $(cat $minimap_dir/$prefix.right |awk '{{print $4":"$5"-"$6}}'))  -c --eqx -A 5 -B 4 -O 40 -E 1 -s 1000 -t {threads} -r 1000,1000 -P >> {output.paf}
        done < $minimap_dir/$prefix.left
        fi
        



        cat {input.allmini} |sort -k1,1 -k2,2n -k3,3n  | awk 'OFS="\\t" {{print $1,$2+1,$3,$4,$5+1,$6}}' > $minimap_dir/$prefix.bed
        
        less -S $minimap_dir/$prefix.bed |cut -f 1-3 |sort |uniq >$minimap_dir/$prefix.left
        while IFS=$'\\t' read -r col1 col2 col3
        do
            awk -v col1="$col1" -v col2="$col2" -v col3="$col3" '$1==col1 && $2==col2 && $3==col3' $minimap_dir/$prefix.bed > $minimap_dir/$prefix.right
            python {sd_aligner:q} minimap2 <(samtools faidx {data_dir}FA/{wildcards.line}.fa $(cat $minimap_dir/$prefix.right |awk '{{print $4":"$5"-"$6}}')) <(samtools faidx {data_dir}FA/{wildcards.line}.fa "$col1:$col2-$col3")  -c --eqx -A 5 -B 4 -O 40 -E 1 -s 1000 -t {threads} >> {output.paf}
        done < $minimap_dir/$prefix.left
        else
        touch {output.paf}
        fi
        '''



rule mini_comple:##yes
    input:
        expand("{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/minimapspnow/part_{i}.paf", i=PAF_PARTS, line=lines, base_dir=base_dir)
    output:
        "{base_dir}03_nonref/02_ITER/2_SD_GENE/gene_paf.OK"
    shell:
        """
        touch {output}
        """




rule combine_minimap: ##yes
    input:
        expand("{base_dir}03_nonref/02_ITER/2_SD_GENE/{{line}}/minimapspnow/part_{i}.paf", i=PAF_PARTS, base_dir=base_dir)
    output:
        "{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/minimapspnow/all1.end.statistics"
    threads: 1  # 限制线程数为1
    shell:
        """
        minimap_dir="{base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/minimapspnow"
        find $minimap_dir -name "*.paf" -exec cat {{}} + > $minimap_dir/repea_mini
        python {script_dir}/ref_SD/sam_sd/scripts/paf2bed.py  --paf  $minimap_dir/repea_mini  --o  $minimap_dir/all1.end.statistics
        """


rule update_rmtrf_al_iter1:
    input:
        rules.combine_minimap.output
    output:
        output_bed="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/RMTRF3/RMTRF.OK"
    shell:
        """
        mkdir -p {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF3
        cd {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF3
        cat <(cat {base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/filt/rmin.in |cut -f 1-3)  ../RMTRF2/RMTRFSAT.region  |bedtools sort |bedtools merge >RMTRFSAT.region.temp
        cat {base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/filt/rm_trf.s.bed  ../RMTRF2/RMTRF.rmtrf >RMTRF.rmtrf.temp
        cat <(cat ../RMTRF2/RMSAT.sat |awk 'OFS="\\t"{{print $0,"Satellite"}}') <(cat {base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/filt/rm.out |cut -f 1-3,5 )  >RMSAT.sat.temp
        mv RMTRFSAT.region.temp  RMTRFSAT.region
        mv RMTRF.rmtrf.temp  RMTRF.rmtrf
        mv RMSAT.sat.temp  RMSAT.sat
        touch RMTRF.OK
        """



rule filter_pair_basetheres:
    input:
        rules.update_rmtrf_al_iter1.output
    output:
        output_bed="{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/processend/filin.bedend"
    shell:
        """
        mkdir -p {base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/processend ##modify
        cd {base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/processend
        cat "{base_dir}03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/minimapspnow/all1.end.statistics"| awk '$10>=0.85 && $11>=850 && $12>=0.5' >all1.end.statistics.filt
        
        cat all1.end.statistics.filt |tail -n +2 |awk 'OFS="\\t"{{print $1,$2,$3"\\n"$4,$5,$6}}' >rmin
        bedtools coverage -a rmin -b {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF3/RMTRFSAT.region |awk '$7!=1' >rmin.in
        fa={data_dir}FA/{wildcards.line}.fa
        if [ -s "rmin.in" ]; then
            bash {script_dir}/ref_SD/sam_sd/scripts/run_rm_trf.sh rmin.in {wildcards.line} "x"  {script_dir}/ref_SD/sam_sd/scripts/ $fa  ##这步为跑trf和rm  
        else
            touch rm.out
            touch rm_trf.s.bed
        fi
        cat <(cat {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF3/RMSAT.sat |awk 'OFS="\\t"{{print $0,"Satellite"}}') <(cat rm.out |cut -f 1-3,5 )  >allsat
        cat rm_trf.s.bed {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF3/RMTRF.rmtrf  >allrmtrf
        bash {script_dir}/ref_SD/sam_sd/scripts/transe.sh allrmtrf allrmtrf.trane
        bash {script_dir}/ref_SD/sam_sd/scripts/endfilt_12.sh allsat allrmtrf.trane all1.end.statistics.filt filin.bedend

        """






# rule filter_process: ##yes ###算啦好像本来生成的新的就很少，就先这样不cluster了
#     input:
#         rules.combine_minimap.output
#     output:
#         "{base_dir}/03_nonref/02_ITER/2_SD_GENE/{line}/samuniq.pair",
#         "{base_dir}/03_nonref/02_ITER/2_SD_GENE/{line}/processend/other.end"
#     threads: 1  
#     shell:
#         """
#         mkdir -p {base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/processend ##modify
#         cd {base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/processend
#         cat {input} | awk '$10>=0.85 && $11>=850 && $12>=0.5' >all1.end.statistics.filt
#         less -S all1.end.statistics.filt  |tail -n +2 |cut -f 1-3  |bedtools sort |bedtools merge >s1.bed
#         awk 'OFS="\\t"{{if ($2 == 0) $2 = 1}}1' s1.bed > s1.bedo
#         less -S all1.end.statistics.filt  |tail -n +2 |cut -f 4-6  |bedtools sort |bedtools merge >s2.bed
#         awk 'OFS="\\t"{{if ($2 == 0) $2 = 1}}1' s2.bed > s2.bedo
#         s1=$(cat s1.bed|awk '{{sum+=($3-$2)}}END{{print sum}}')
#         s2=$(cat s2.bed|awk '{{sum+=($3-$2)}}END{{print sum}}')
#         samfa={DATA_dir}/FA/{wildcards.line}.fa
#         if (( $(echo "$s1 < $s2" | bc -l) )); then ##前三列长度更短
#             echo "1"
#             bash {script_dir}nonref_SD/scripts/run_rm_trf.sh s1.bedo $samfa
#             cat all1.end.statistics.filt |cut -f 1-12 |tail -n +2  >all1.end.statistics.filt.in
#         else  ##后三列长度更短
#             echo "2"
#             bash {script_dir}nonref_SD/scripts/run_rm_trf.sh s2.bedo $samfa
#             cat all1.end.statistics.filt |awk 'OFS="\\t"{{print $4,$5,$6,$1,$2,$3,$7,$8,$9,$10,$11,$12}}' |tail -n +2  >all1.end.statistics.filt.in
#         fi

#         bash {script_dir}nonref_SD/scripts/endfilt.sh all1.end.statistics.filt.in rm.out rm_trf.s.bed other.end
#         ### 删除掉现在T2T(或者是说现在已经有的SDpair)有的SDpair____这里看一下怎么从一个一直迭代添加的数据库中获取
#         ## modify
#         cat  <(cat {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/t2tsdminimap/T2Thave.bed |cut -f 1-6)  <(cat {base_dir}/02_refSD/sam_cor/2_ALIGN/{wildcards.line}/t2tsdminimap/T2Thave.bed |awk 'OFS="\\t"{{print $4,$5,$6,$1,$2,$3}}') >haved.pair
#         bedtools intersect -a <(cat other.end |cut -f 1-12) -b <(cat haved.pair |cut -f 1-6) -f 0.8 -r -wa -wb|awk '$4==$16' >a
#         bedtools intersect -a <(less -S a |awk 'OFS="\\t"{{print $4,$5,$6,$1,$2,$3,$7,$8,$9,$10,$11,$12}}' ) -b <(less -S a |awk 'OFS="\\t"{{print $16,$17,$18,$13,$14,$15}}') -wa -wb  -f 0.8 -r|less -S |awk 'OFS="\\t"{{print $4,$5,$6,$1,$2,$3,$7,$8,$9,$10,$11,$12}}' >lef.del.pair
#         bedtools intersect -a <(cat other.end |awk 'OFS="\\t"{{print $4,$5,$6,$1,$2,$3,$7,$8,$9,$10,$11,$12}}') -b <(cat haved.pair |cut -f 1-6) -f 0.8 -r -wa -wb|awk '$4==$16' >a
#         bedtools intersect -a <(less -S a |awk 'OFS="\\t"{{print $4,$5,$6,$1,$2,$3,$7,$8,$9,$10,$11,$12}}' ) -b <(less -S a |awk 'OFS="\\t"{{print $16,$17,$18,$13,$14,$15}}') -wa -wb  -f 0.8 -r|less -S  |cut -f 1-12>right.del.pair
#         grep -v -f <(cat lef.del.pair right.del.pair  |sort |uniq) <(cat  other.end |cut -f 1-12) >samuniq.pair
#         cd ..
#         cp ./processend/samuniq.pair {base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/samuniq.pair
#         """

rule filter_otherend:
    input:
        rules.filter_pair_basetheres.output
    output:
        "{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/processend/{line}.iter_sd.in"
    shell:
        '''
        cd "{base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/processend"
        cat filin.bedend  |tail -n +2  >other.end
        cat filin.bedend |tail -n +2 |cut -f 1-6 >x
        cat x |awk 'OFS="\\t"{{print $4,$5,$6,$1,$2,$3}}' >y

        bedtools intersect -a x -b x -wa -wb |awk '$4==$10' |awk '$5<$12 && $6>$11' |awk '!($2==$8 && $3==$9 && $5==$11 && $6==$12)' >inter.x
        bedtools intersect -a y -b x -wa -wb |awk '$4==$10' |awk '$5<$12 && $6>$11' |awk '!($2==$8 && $3==$9 && $5==$11 && $6==$12)' >inter.y

        cat inter.x |awk 'OFS="\\t"{{print $1":"$2"-"$3"@"$4":"$5"-"$6,$7":"$8"-"$9"@"$10":"$11"-"$12}}' |sort |uniq >inter.reg.x
        cat inter.y |awk 'OFS="\\t"{{print $4":"$5"-"$6"@"$1":"$2"-"$3,$7":"$8"-"$9"@"$10":"$11"-"$12}}' |sort |uniq >inter.reg.y
        cat inter.reg.x inter.reg.y |sort |uniq >inter.reg.z
        if [ -s inter.reg.z ]; then
            Rscript {script_dir}/nonref_SD/scripts/filter_SD.r
        else
            cat other.end >other.end.filt
        fi     
        quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2) 
        input_file="{candi_dir}/01_preproc/conti_path/${{quename}}_REFcor.pos"
        tail -n +2 "$input_file" |  cut -f 12 |less -S |tr "@" "\\t" |awk 'OFS="\\t"{{print $1"#"$2"#"$3,$4,$5}}'>{wildcards.line}.lef.tem
        tail -n +2 "$input_file" | cut -f 12 > {wildcards.line}.rig.tem
        paste {wildcards.line}.lef.tem {wildcards.line}.rig.tem >{wildcards.line}.tem
        cat other.end.filt |awk 'OFS="\\t"{{print $1,$2,$3"\\n"$4,$5,$6}}' >uniqpair.bed
        bedtools intersect -a uniqpair.bed -b {wildcards.line}.tem -wa -wb  |cut -f 1-3,7>{wildcards.line}.iter_sd.in
        '''


