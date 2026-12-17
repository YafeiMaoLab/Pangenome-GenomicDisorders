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

rule all:
    input:
        f"{base_dir}01_intersim/SAT.bed",
        expand("{base_dir}02_refSD/sam_cor/1_SD_CANPATH/split/{chr}.alldfe.bed",base_dir=base_dir, chr=allchrom),
        expand("{base_dir}02_refSD/sam_cor/1_SD_CANPATH/output/{line}_{chr}can_sd.cor.higncon",base_dir=base_dir, chr=allchrom,line=lines),
        expand("{base_dir}02_refSD/sam_cor/1_SD_CANPATH/candi/{line}.OK",base_dir=base_dir, chr=allchrom,line=lines),
        expand("{base_dir}02_refSD/sam_cor/1_SD_CANPATH/output_split/{line}.sim.can.END",base_dir=base_dir,line=lines),
        expand("{base_dir}02_refSD/sam_cor/1_SD_CANPATH/output_split/{line}.sim.sd.END",base_dir=base_dir,line=lines),
        expand("{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/RMTRF/RMTRFSAT.region",base_dir=base_dir,line=lines),
        expand("{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/t2tsdminimap/all.end.statistics.filt",base_dir=base_dir,line=lines),
        expand("{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/t2tsdminimap/all.end.statistics.filt.add.sim",base_dir=base_dir,line=lines),
        expand("{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/t2tsdminimap/RM.OK",base_dir=base_dir,line=lines),
        expand("{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/t2tsdminimap/T2T_SD.END",base_dir=base_dir,line=lines),
        expand("{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/can/all.end.statistics",base_dir=base_dir,line=lines),
        expand("{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/RMTRF1/RMTRF.OK",base_dir=base_dir,line=lines),
        expand("{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/can/filin.bedend",base_dir=base_dir,line=lines),
        expand("{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/SDend",base_dir=base_dir,line=lines),
        f"{base_dir}02_refSD/sam_cor/2_ALIGN/SAM_SD.OK"





# rule gene_Wpath:
#     input:
#         {sam_list}
#     output:
#         out2 = expand("{base_dir}02_refSD/sam_cor/Wpath/{sam}.W", base_dir=base_dir, sam=ALLSAM),
        
#     shell:
#         '''
#         mkdir -p {base_dir}02_refSD/sam_cor/Wpath
#         cd {base_dir}02_refSD/sam_cor/Wpath
#         cat {DATA_dir}/example_mc.gfa | awk '$1=="W" {{print > ($2 ".W")}}'
#         cat {DATA_dir}/example_mc.gfa | awk '$1=="S"' | cut -f 2-3 > reg.S
#         '''


# rule gene_seg:
#   input:
#       rules.gene_Wpath.output
#   output:
#       f"{base_dir}02_refSD/sam_cor/Wpath/seg_db.OK"
#   run:
#       db_path = base_dir+'02_refSD/sam_cor/seg_db'
#       if os.path.exists(db_path):
#           shutil.rmtree(db_path)
#       env = lmdb.open(db_path, map_size=100 * 1024 * 1024 * 1024)  # 请根据需求修改路径和大小
#       nodedf = pd.read_csv(base_dir+"02_refSD/sam_cor/Wpath/reg.S",sep="\t",header=None)
#       node_dict = dict(zip(nodedf[0], nodedf[1]))
#       with env.begin(write=True) as txn:
#           for k, v in node_dict.items():
#               txn.put(str(k).encode('utf-8'), msgpack.packb(v))
#       # with env.begin() as txn:
#       #     [msgpack.unpackb(txn.get(key.encode('utf-8'))) for key in ['2','150','10']] #endfa['fa']=list(map(fasta_dict.get, letters_to_find))  #end.isnull().values.any()
#       file_path = f"{base_dir}02_refSD/sam_cor/Wpath/seg_db.OK"
#       open(file_path, 'w').close()


# rule gene_db: ##yes
#     input:
#         W="{base_dir}02_refSD/sam_cor/Wpath/{sam}.W",
#         S=rules.gene_seg.output,
#     output:
#         time_log="{base_dir}02_refSD/sam_cor/db/time/{sam}.txt",  # 日志输出
#         dirrec= directory("{base_dir}02_refSD/sam_cor/db/{sam}")  # 数据库目录
#     params:
#         dbpath="{base_dir}02_refSD/sam_cor/"  # 数据库路径
#     shell:
#         """
#         mkdir -p {output.dirrec}  # 创建数据库目录
#         mkdir -p {base_dir}02_refSD/sam_cor/db/time
#         /usr/bin/time -v python {script_dir}/ref_SD/sam_sd/scripts/inter_genedb.py --W {input.W} --S {wildcards.sam}  --p {params.dbpath}  2> {output.time_log}
#         """


# rule sta_gene_db: ##yes
#     input:
#         expand("{base_dir}02_refSD/sam_cor/db/time/{sam}.txt",base_dir=base_dir, sam=ALLSAM),
#     output:
#         f"{base_dir}02_refSD/sam_cor/db_check.OK"
#     shell:
#         '''
#         touch {output}
#         '''


rule gene_Sat: ##yes
    input:
        RM=f"{base_dir}01_intersim/RM.bed"
    output:
        f"{base_dir}01_intersim/SAT.bed"
    shell:
        """
        cd {base_dir}/01_intersim/
        cat {input.RM}  |grep "Satellite" >SAT.bed
        """


rule spli_chrom:
    input:
        sd=f"{base_dir}02_refSD/ref_cor/filt/split/END/REF.end",
        can=f"{base_dir}01_intersim/candidate.merge",
        mask=config["mask"],
    output:
        expand("{base_dir}02_refSD/sam_cor/1_SD_CANPATH/split/SD.single.{chr}.bed",base_dir=base_dir, chr=allchrom),
        expand("{base_dir}02_refSD/sam_cor/1_SD_CANPATH/split/can.mer.{chr}.bed",base_dir=base_dir, chr=allchrom)
    shell:
        '''
        mkdir -p {base_dir}02_refSD/sam_cor/1_SD_CANPATH/split
        cd {base_dir}02_refSD/sam_cor/1_SD_CANPATH/split
        bedtools coverage -a {input.sd}  -b {input.mask:q}  |awk '$16==0'  |cut -f 1-12 |awk 'OFS="\\t"{{print $4,$5,$6,$1,$2,$3,$7,$8,$9,$10,$11,$12}}' >tem
        bedtools coverage -a tem -b {input.mask:q}   |awk '$16==0' |cut -f 1-12 |awk 'OFS="\\t"{{print $4,$5,$6,$1,$2,$3,$7,$8,$9,$10,$11,$12}}' >SD.delacro
        cat SD.delacro |awk 'OFS="\\t"{{print $1":"$2"-"$3"\\t"$4":"$5"-"$6}}'  >sd.edge
        cat SD.delacro |awk 'OFS="\\t"{{print $1,$2,$3"\\n"$4,$5,$6}}' |less -S |sort |uniq |bedtools sort >SD_sing
        cat {input.can} |sort |uniq  |bedtools sort >CAN
        bedtools subtract -a CAN -b {input.mask:q}  >CAN.delacro
        for subchr in {allchrom}; do
        cat SD_sing | awk -v chr=${{subchr}} '$1 ~ (chr "$")'  > SD.single.${{subchr}}.bed
        cat CAN.delacro | awk -v chr=${{subchr}} '$1 ~ (chr "$")'  > can.mer.${{subchr}}.bed
        done
        '''


rule chrom_gene_path:
    input:
        rules.spli_chrom.output
    output:
        "{base_dir}02_refSD/sam_cor/1_SD_CANPATH/split/{chr}.alldfe.bed"
    shell:
        '''
        cd {base_dir}02_refSD/sam_cor/1_SD_CANPATH/split
        chrval=$(cat "{candi_dir}01_preproc/chr_pair.lis.END" |grep "{wildcards.chr}$" |cut -f2)
        bedtools intersect -a SD.single.{wildcards.chr}.bed -b <(cat "{candi_dir}01_preproc/spli_reg/{wildcards.chr}.posCHM.txt" |awk -v chr=$chrval 'OFS="\\t"{{print chr,$2,$3,$4,$5}}' ) -wa -wb|awk 'OFS="\\t"{{print $1":"$2"-"$3,$4,$5,$6,$7,$8}}' >SD.single.{wildcards.chr}.inter.txt
        bedtools intersect -a can.mer.{wildcards.chr}.bed -b <(cat "{candi_dir}01_preproc/spli_reg/{wildcards.chr}.posCHM.txt" |awk -v chr=$chrval 'OFS="\\t"{{print chr,$2,$3,$4,$5}}' ) -wa -wb|awk 'OFS="\\t"{{print $1":"$2"-"$3,$4,$5,$6,$7,$8}}' >can.mer.{wildcards.chr}.inter.txt
        Rscript {script_dir}/ref_SD/sam_sd/scripts/SDgenepath.r SD.single.{wildcards.chr}.inter.txt SD.single.{wildcards.chr}.path.txt
        Rscript {script_dir}/ref_SD/sam_sd/scripts/SDgenepath.r can.mer.{wildcards.chr}.inter.txt can.mer.{wildcards.chr}.path.txt
        cat SD.single.{wildcards.chr}.path.txt can.mer.{wildcards.chr}.path.txt >{wildcards.chr}.alldfe.bed
        '''

rule check_point:
    input:
        expand("{base_dir}02_refSD/sam_cor/1_SD_CANPATH/split/{chr}.alldfe.bed",base_dir=base_dir, chr=allchrom)
    output:
        f"{base_dir}02_refSD/sam_cor/1_SD_CANPATH/split/path.alldfe.bed"
    shell:
        '''
        cd {base_dir}02_refSD/sam_cor/1_SD_CANPATH/split
        mkdir -p {base_dir}02_refSD/sam_cor/1_SD_CANPATH/output/
        touch path.alldfe.bed

        '''



rule process_line1:  ##yes
    input:
        rules.check_point.output
    output:
        "{base_dir}02_refSD/sam_cor/1_SD_CANPATH/candi/{line}.OK"
    shell:
        """
        cd {base_dir}02_refSD/sam_cor/1_SD_CANPATH/candi/
        quename=$(awk -F '\t' -v sample={wildcards.line:q} '$1 == sample {{print $2}}' {candi_dir}01_preproc/cor_name.bed)
        test -n "$quename"
        tmp=$(mktemp -d .{wildcards.line}.XXXXXX)
        trap 'rm -rf -- "$tmp"' EXIT
        
        input_file="{candi_dir}/01_preproc/conti_path/${{quename}}_REFcor.pos"
        tail -n +2 "$input_file" | cut -f 11 |less -S |tr "@" "\\t" |awk '{{print $1"#"$2"#"$3}}' >"$tmp/left"
        tail -n +2 "$input_file" | cut -f 9,10,12 > "$tmp/right"
        paste "$tmp/left" "$tmp/right" >"$tmp/positions"
        for subchr in {allchrom}; do
        cat ../split/can.mer.${{subchr}}.bed ../split/SD.single.${{subchr}}.bed >"$tmp/${{subchr}}.bed"
        bedtools intersect -a "$tmp/${{subchr}}.bed" -b "$tmp/positions" -wa -wb  |cut -f 1-3,7>${{quename}}_${{subchr}}can_sd.in
        done
        touch {wildcards.line}.OK
        """




rule process_line2:  ##yes
    input:
         expand("{base_dir}02_refSD/sam_cor/1_SD_CANPATH/candi/{line}.OK",base_dir=base_dir, chr=allchrom,line=lines)
    output:
        "{base_dir}02_refSD/sam_cor/1_SD_CANPATH/candi/AL.OK"
    shell:
        """
        cd {base_dir}02_refSD/sam_cor/1_SD_CANPATH/candi/
        touch AL.OK
        """



rule process_line:  ##yes
    input:
        rules.process_line2.output
    output:
        "{base_dir}02_refSD/sam_cor/1_SD_CANPATH/output/{line}_{chr}can_sd.cor.higncon"
    shell:
        """
        cd {base_dir}02_refSD/sam_cor/1_SD_CANPATH
        quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
        python {script_dir}/ref_SD/sam_sd/scripts/1.iter_pansd.py --S ${{quename}} --c {wildcards.chr} --l {base_dir}02_refSD/sam_cor/1_SD_CANPATH/candi/ --p {graph_anchor} --i {base_dir}02_refSD/sam_cor/1_SD_CANPATH/split/{wildcards.chr}.alldfe.bed --o {output}

        """









rule check_process_line:
    input:
        expand("{base_dir}02_refSD/sam_cor/1_SD_CANPATH/output/{line}_{chr}can_sd.cor.higncon",base_dir=base_dir, chr=allchrom,line=lines)
    output:
        f"{base_dir}02_refSD/sam_cor/1_SD_CANPATH/check_process_line.OK"
    shell:
        """
        touch {output}
        """



# rule split_sim:
#     input:
#         rules.check_process_line.output
#     output:
#         "{base_dir}02_refSD/sam_cor/1_SD_CANPATH/output_split/{line}.sim.sd.END",
#         "{base_dir}02_refSD/sam_cor/1_SD_CANPATH/output_split/{line}.sim.can.END"
#     shell:
#         """
#         mkdir -p {base_dir}02_refSD/sam_cor/1_SD_CANPATH/output_split/
#         cd {base_dir}02_refSD/sam_cor/1_SD_CANPATH/output_split/
#         cat {base_dir}02_refSD/sam_cor/1_SD_CANPATH/output/{wildcards.line}_chr* >{wildcards.line}.sim.bed.tem
#         cat {wildcards.line}.sim.bed.tem |grep -v "UNKNOW" |grep "chr" |tr ":" "\\t" |tr "-" "\\t"  |cut -f 1-5,8,9,11 |awk 'OFS="\\t"{{print $1,$2,$3,$6,$4,$5,$7,$8}}' >{wildcards.line}.sim.bed.END 
#         grep -F -f {base_dir}02_refSD/sam_cor/1_SD_CANPATH/split/CAN.delacro {wildcards.line}.sim.bed.END  >{wildcards.line}.sim.can.END
#         grep -v -F -f {base_dir}02_refSD/sam_cor/1_SD_CANPATH/split/CAN.delacro {wildcards.line}.sim.bed.END  >{wildcards.line}.sim.sd.END
#         """





rule split_sim:
    input:
        rules.check_process_line.output
    output:
        "{base_dir}02_refSD/sam_cor/1_SD_CANPATH/output_split/{line}.sim.sd.END",
        "{base_dir}02_refSD/sam_cor/1_SD_CANPATH/output_split/{line}.sim.can.END"
    shell:
        """
        mkdir -p {base_dir}02_refSD/sam_cor/1_SD_CANPATH/output_split/
        cd {base_dir}02_refSD/sam_cor/1_SD_CANPATH/output_split/
        cat {base_dir}02_refSD/sam_cor/1_SD_CANPATH/output/{wildcards.line}_chr* >{wildcards.line}.sim.bed.tem
        cat {wildcards.line}.sim.bed.tem |cut -f1 >{wildcards.line}.x
        cat {wildcards.line}.x |tr ":"  "\\t" >{wildcards.line}.x.spli
        cat {wildcards.line}.x.spli |cut -f2 |tr "-" "\\t" >{wildcards.line}.y
        paste <(cat {wildcards.line}.x.spli  |cut -f1 ) {wildcards.line}.y <(cat {wildcards.line}.sim.bed.tem |cut -f 2-) >{wildcards.line}.sim.bed.tem1
        cat {wildcards.line}.sim.bed.tem1 |grep -v "UNKNOW" |grep "chr" |cut -f 1-5,8,9,11 |awk 'OFS="\\t"{{print $1,$2,$3,$6,$4,$5,$7,$8}}' >{wildcards.line}.sim.bed.END 
        grep -F -f {base_dir}02_refSD/sam_cor/1_SD_CANPATH/split/CAN.delacro {wildcards.line}.sim.bed.END  >{wildcards.line}.sim.can.END
        grep -v -F -f {base_dir}02_refSD/sam_cor/1_SD_CANPATH/split/CAN.delacro {wildcards.line}.sim.bed.END  >{wildcards.line}.sim.sd.END
        """


# ########NEXT STEP
# rule init_sd_can: ##yes
#     input:
#         rules.process_line.output
#     output:
#         output_bed="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/{line}.sd"
#     shell:
#         """
#         mkdir -p {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}
#         cd {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}
#         less -S {base_dir}02_refSD/sam_cor/Wpath/{wildcards.line}.W | cut -f 2-6 | awk 'OFS="\\t"{{print $0,$1"_"$2"_"$3"_"$4"_"$5}}' > init.W
#         cat "{base_dir}02_refSD/sam_cor/1_SD_CANPATH/output/{wildcards.line}can_sd.corregion.bed" | sed \"s/_rows_/\\t/\" |tail -n +2 >{wildcards.line}.sd.pos
#         Rscript {script}splidtcansd.r {base_dir}02_refSD/sam_cor/1_SD_CANPATH/alldfe.txt {base_dir}02_refSD/sam_cor/1_SD_CANPATH/alldfe1.txt {wildcards.line} {wildcards.line}.sd.pos init.W
#         """


rule geneRMTRF: ##yes
    input:
        rules.split_sim.output,
        rules.gene_Sat.output
    output:
        output_bed="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/RMTRF/RMTRFSAT.region"
    shell:
        """
        mkdir -p {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}
        cd {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}
        [ -d RMTRF ] && rm -r  RMTRF
        [ ! -d RMTRF ] && mkdir -p RMTRF
      cd RMTRF  
      cat {base_dir}02_refSD/sam_cor/1_SD_CANPATH/output_split/{wildcards.line}.sim.bed.END |awk 'OFS="\\t"{{print $4,$5,$6,$1,$2,$3,$7,$8}}'>allrm
     awk '{{
    diff1 = $3 - $2; 
    diff2 = $6 - $5; 
    min = (diff1 < diff2) ? diff1 : diff2;  
    max = (diff1 > diff2) ? diff1 : diff2;  
    print $0"\\t"(max == 0 ? 0 : min / max);   
    }}' allrm >allrm.sim2

    less -S allrm.sim2 |awk '$7>=0.99 && $9>=0.99' >higncovn
    bedtools intersect -a {base_dir}/01_intersim/rm_trf.bed -b  <(cat higncovn|awk 'OFS="\\t"{{print $4,$5,$6,$1,$2,$3}}') -wa -wb >rm_inter_higncov
    bedtools subtract -a <(cat higncovn|awk 'OFS="\\t"{{print $4,$5,$6,$1,$2,$3}}') -b {base_dir}/01_intersim/rm_trf.bed -A  |cut -f 4-6 |sed 's/\\.0//g'|bedtools sort |bedtools merge   >rm_inter_higncov.no
    Rscript {script_dir}/ref_SD/sam_sd/scripts/cal_RMTRF.r
    mv ALL.HIGHCOV.RMTRF ./RMTRF.END
    cat <(cat RMTRF.END |cut -f 1-3 |bedtools sort |bedtools merge) <(cat rm_inter_higncov.no) >RMTRF.region ###这个大样本区域
    cat RMTRF.END |cut -f 4-6 |bedtools sort |bedtools merge >RMTRF.rmtrf ###这个大样本区域对应的重复序列情况
    shopt -s nullglob
    bedtools intersect -a <(cat {base_dir}/01_intersim/SAT.bed|cut -f 1-3) -b  <(cat higncovn|awk 'OFS="\\t"{{print $4,$5,$6,$1,$2,$3}}') -wa -wb >rm_inter_higncov
    bedtools subtract -a <(cat higncovn|awk 'OFS="\\t"{{print $4,$5,$6,$1,$2,$3}}') -b <(cat {base_dir}/01_intersim/SAT.bed|cut -f 1-3) -A|cut -f 4-6|sed 's/\\.0//g' |bedtools sort |bedtools merge >rm_inter_higncov.no
    Rscript {script_dir}/ref_SD/sam_sd/scripts/cal_RMTRF.r
    mv ALL.HIGHCOV.RMTRF ./RMSAT.END
    cat <(cat RMSAT.END |cut -f 1-3 |bedtools sort |bedtools merge) <(cat rm_inter_higncov.no) >RMSAT.region ###这个大样本区域
    cat RMSAT.END |cut -f 4-6 |bedtools sort |bedtools merge >RMSAT.sat ###这个大样本区域对应的重复序列情况
    rm rm_inter_higncov.no
    rm allrm.sim2
    rm higncovn
    bedtools intersect -a RMSAT.region -b RMTRF.region >RMTRFSAT.region
    shopt -u nullglob
    """


rule process_line1_samSD: ##yes
    threads: workflow.cores
    input:
        samnow=rules.geneRMTRF.output,
        trfrm="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/RMTRF/RMTRFSAT.region"
    output:
        updaten="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/t2tsdminimap/all.end.statistics.filt"
    shell:
        """
        mkdir -p {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}
        cd {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}
        Rscript {script_dir}/ref_SD/sam_sd/scripts/T2Tmatch.r {base_dir}02_refSD/sam_cor/1_SD_CANPATH/split/sd.edge {base_dir}02_refSD/sam_cor/1_SD_CANPATH/output_split/{wildcards.line}.sim.sd.END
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
      python {sd_aligner:q} minimap2 <(samtools faidx  $fa "$col3":"$col5"-"$col6") <(samtools faidx  $fa "$col7":"$col9"-"$col10" ) -c --eqx -A 5 -B 4 -O 40 -E 1 -s 1000 -t {threads} >>all.paf
      done < ../AL_sim_delnosam.txt
      
      python {script_dir}/ref_SD/sam_sd/scripts/paf2bed.py  --paf  all.paf  --o  all.end.statistics
      cat all.end.statistics  |awk '$10>=0.9 && $11>=1000 && $12>=0.5' >all.end.statistics.filt
     """



rule process_line1_samSD_sim: ##yes
    input:
        rules.process_line1_samSD.output
    output:
        updaten="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/t2tsdminimap/all.end.statistics.filt.add.sim"
    shell:
        """
        mkdir -p {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}
        cd {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}/t2tsdminimap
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
        data_mer<- distinct(merge(data,data2[,c("refsou","quesou","B","A","A_sim","B_sim")],by=c("refsou","quesou"),all.x=TRUE))
        data_mer <- data_mer %>%
        add_count(A, B, name = "pair_frequency")
        fwrite(data_mer,"all.end.statistics.filt.add.sim",sep="\\t")'
     """





rule process_line1_samSD_sim1: ##yes
    input:
        rules.process_line1_samSD_sim.output
    output:
        updaten="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/t2tsdminimap/RM.OK"
    shell:
        """
        cd {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}/t2tsdminimap
        head -n 1 all.end.statistics.filt.add.sim>header
        cat header <(cat all.end.statistics.filt.add.sim |tail -n +2 |awk '$21==1 && $19>=0.95 && $20>=0.95 && $15>=0.95 && $16>=0.95' )   >T2T.fix.sd
        cat header <(cat all.end.statistics.filt.add.sim |tail -n +2 |awk '!($21==1 && $19>=0.95 && $20>=0.95 && $15>=0.95 && $16>=0.95)') >T2T.poly.sd
        cat T2T.poly.sd |tail -n +2 |awk '{{print $1"\\n"$2}}'   |tr ":" "\\t" >tem
        paste <(cat tem|cut -f1)   <(cat tem  |cut -f2|tr "-" "\\t") >tem1
        bash {script_dir}/ref_SD/sam_sd/scripts/transe.sh tem1 tem2
        cat tem2|bedtools sort |bedtools merge >t2trm
        sam=$(head -n 1  t2trm |cut -f1 |tr "#" "\\t" |awk '{{print $1"#"$2"#"}}')
        bedtools coverage -a t2trm -b <(cat ../RMTRF/RMTRFSAT.region |awk -v sam=$sam '{{print sam$1"\\t"$2"\\t"$3}}' ) |awk '$7!=1'  >rmin.in
        echo "A"
        fa={data_dir}FA/{wildcards.line}.fa
        bash {script_dir}/ref_SD/sam_sd/scripts/run_rm_trf.sh rmin.in {wildcards.line} "x"  {script_dir}/ref_SD/sam_sd/scripts/ $fa  ##这步为跑trf和rm  
        touch RM.OK
     """




rule process_line1_samSD_sim2: ##yes
    input:
        rules.process_line1_samSD_sim1.output
    output:
        updaten="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/t2tsdminimap/T2T_SD.END"
    shell:
        """
        cd {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}/t2tsdminimap
        sam=$(head -n 1  t2trm |cut -f1 |tr "#" "\\t" |awk '{{print $1"#"$2"#"}}')
        cat <(cat ../RMTRF/RMSAT.sat |awk -v sam=$sam 'OFS="\\t"{{print sam$1,$2,$3,"Satellite"}}') <(cat rm.out |cut -f 1-3,5 )  >allsat
        cat rm_trf.s.bed  <(cat ../RMTRF/RMTRF.rmtrf  |awk -v sam=$sam 'OFS="\\t"{{print sam$1,$2,$3}}' ) >allrmtrf
        bash {script_dir}/ref_SD/sam_sd/scripts/transe.sh allrmtrf allrmtrf.trane
        bash {script_dir}/ref_SD/sam_sd/scripts/endfilt.sh allsat allrmtrf.trane T2T.poly.sd filin.bedend
        Rscript -e 'library(data.table)
        data<-fread("filin.bedend")
        data2<-fread("T2T.fix.sd")
        END=rbind(data,data2,fill=TRUE)
        fwrite(END,"T2T_SD.END",sep="\\t")'
     """




# rule process_line1_samSD: ##yes
#     input:
#         samnow=rules.process_line.output,
#         trfrm="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/RMTRF/RMTRFSAT.region"
#     output:
#         output_bed="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/filin.bedend",
#         updaten="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/t2tsdminimap/rm_trf.s.bed",
#         updaten1="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/t2tsdminimap/T2Thave.bed",
#         updaten2="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/t2tsdminimap/filin.bedend",
#         EN="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/{line}.ref.SD.al"
#     shell:
#         """
#         mkdir -p {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}
#         cd {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}
#         less -S {wildcards.line}.sd | tail -n +2 | awk 'OFS="\\t"{{print $7"#"$9,$10+$3,$10+$4}}' > allt2tsdcoorend.tsv
#         less -S {wildcards.line}.sd |tail -n +2 |awk 'OFS="\\t"{{print $9,$10+$3,$10+$4}}' |less -S > allt2tsdcoorend_true.tsv
#         less -S {wildcards.line}.can |tail -n +2 |awk 'OFS="\\t"{{print $7"#"$9,$10+$3,$10+$4}}' |less -S >candidateall.tsv
#         less -S {wildcards.line}.can |tail -n +2 |awk 'OFS="\\t"{{print $9,$10+$3,$10+$4}}' |less -S >candidateall_true.tsv
#         Rscript {script}T2Tmatch.r {base_dir}02_refSD/sam_cor/1_SD_CANPATH/sd.edge {wildcards.line}.sd
#         cat <(less -S process.txt |grep -v "nosam" |tail -n +2 |cut -f1,2 |tr "\\t" "\\n" |less -S |sort |uniq) <(cat end.txt |tail -n +2|cut -f1,2 |tr "\\t" "\\n") |less -S >reprocess.pair
#         cat <(less -S process.txt|grep -v "nosam" |tail -n +2 |cut -f1,2) <(cat end.txt |tail -n +2 |cut -f1,2) |less -S >reprocess.pairall
#         grep -Ff <(cut -f1 reprocess.pair) {wildcards.line}.sd > {wildcards.line}.multicoordi.inte.tsv
#         less -S {wildcards.line}.multicoordi.inte.tsv |awk 'OFS="\\t"{{print $2,$7"@"$9"@"$10"@"$11"@"$3"@"$4}}' |less -S  >cor.id
#         Rscript {script}intepair.r
#         less -S pairall |cut -f 3,4 |less -S |tr "@" "\\t" |less -S |awk 'OFS="\\t"{{print $2,$3+$5,$3+$6,$8,$9+$11,$9+$12}}' |less -S |tail -n +2 >pairidall
#         paste pairidall <(cat pairall | tail -n +2|cut -f 2) <(cat pairall|tail -n +2 |cut -f 1) >T2T2SAM
#         less -S T2T2SAM  |awk 'OFS="\\t"{{print $1":"$2"-"$3,$7,$4":"$5"-"$6,$8}}' |awk 'OFS="\\t"{{print $1,$2"\\n"$3,$4}}' |less -S  |sort |uniq>T2T2SAM.pair
#         echo "X"
#         less -S process.txt |grep "nosam" >processnosam.txt ||true ##(这是第二种情况，是找不到对应的区域，相当于是变化极大)
#         echo "X1"
#         [ -d t2tsdminimap ] && rm -r  t2tsdminimap
#         [ ! -d t2tsdminimap ] && mkdir -p t2tsdminimap
#         cd t2tsdminimap
#         fa=$(find {data_dir}+"FA/"{wildcards.line}*.fa)
#         cat $fa >{wildcards.line}.fa
#         samtools faidx {wildcards.line}.fa
#         echo "A"

#       [ -f all.paf ] && rm all.paf
#       while IFS=$'\\t' read -r col1 col2 col3 col4 col5 col6
#       do
#       minimap2 -c --eqx <(samtools faidx  $fa "$col1":"$col2"-"$col3") <(samtools faidx  $fa "$col4":"$col5"-"$col6" ) -A 5 -B 4 -O 40 -E 1 -s 1000 -t 12 >>all.paf
#       done < ../pairidall
#       python {script}paf2bed.py  --paf  all.paf  --o  all.end.statistics
#       less -S all.end.statistics  |awk '$10>=0.9 && $11>=1000 && $12>=0.5' >all.end.statistics.filt
#       less -S all.end.statistics.filt  |awk '$15>=0.8 && $16>=0.8' >T2Thave.temp
#       if [ -s "T2Thave.temp" ]; then
#       Rscript {script_dir}/ref_SD/sam_sd/scripts/filter_sam_SD.r T2Thave.temp T2Thave.bed
#       else
#       touch T2Thave.bed
#       fi

#       less -S all.end.statistics.filt | awk '!($15>=0.8 && $16>=0.8)' > T2Tpolymor.bed 
#       less -S T2Tpolymor.bed | awk '$15>=0.95 || $16>=0.95' >T2Tpolymor1.temp ##(√) ###这部分就不计算trf和repeatmasker了
      
#       if [ -s "T2Tpolymor1.temp" ]; then
#       Rscript {script_dir}/ref_SD/sam_sd/scripts/filter_sam_SD.r T2Tpolymor1.temp T2Tpolymor1.bed
#       else
#       touch T2Tpolymor1.bed
#       fi

#       less -S T2Tpolymor.bed | awk '!($15>=0.95 || $16>=0.95)' > T2Tpolymor1other.bed
#       cut -f 14 T2Tpolymor1other.bed >all_values.txt
#       Rscript -e 'library(data.table)
#         data<-fread("all_values.txt")
#         data2<-fread("../T2T2SAM.pair",header=FALSE)
#         colnames(data2)<-c("quesou","T2T")
#         df <- merge(data, data2, by = "quesou", all.x = TRUE)
#         fwrite(df,"other_T2T",sep="\\t")'
#     echo "B"
#     if [ -s "other_T2T" ] && [ $(wc -l < "other_T2T") -gt 1 ]; then
#         less other_T2T |awk 'OFS="\\t"{{print $2,$1}}' | sort | uniq | tr ":" "\\t" | awk 'BEGIN {{OFS="\\t"}} {{gsub("-", "\\t", $2); gsub("-", "\\t", $4); print}}' | less -S |grep -v "T2T" |less -S >t2trm
#         bedtools intersect -a t2trm -b <(cat {rm} |cut -f 1-3) -wa -wb >groupin
#         bedtools subtract -a t2trm -b <(cat {rm} |cut -f 1-3) -A |cut -f 4-6>groupin.ana
#         Rscript {script}expand_rmtrf.r "groupin" "{wildcards.line}.fa.fai" "rm_in" 2 ##这里的2表示左右扩的时候多扩两倍
#         cat "rm_in" groupin.ana >rm_in.end
#         bedtools coverage -a rm_in.end -b ../RMTRF/RMTRFSAT.region |awk '$7!=1' >rmin.in
#         bash {script}run_rm_trf.sh rmin.in {wildcards.line} {RMsoft} {script} ##这步为跑trf和rm  
#     else
#         touch rm.out
#         touch rm_trf.s.bed
#         touch rmin.in
#     fi
#     echo "C"
       
#       cat <(cat ../RMTRF/RMSAT.sat |awk 'OFS="\\t"{{print $0,"Satellite"}}') <(cat rm.out |cut -f 1-3,5 )  >allsat
#       cat rm_trf.s.bed ../RMTRF/RMTRF.rmtrf  >allrmtrf
#       bash {script}transe.sh allrmtrf allrmtrf.trane
#       bash {script}endfilt.sh allsat allrmtrf.trane T2Tpolymor1other.bed filin.bedend
#       cd ..
#       cd ..
#       cp ./{wildcards.line}/t2tsdminimap/filin.bedend {output.output_bed}
#        cd {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}
#        cat process.txt end.txt | grep -v "sam" >sim.txt
#         cat {wildcards.line}.sd | tail -n +2 |awk 'OFS="\\t"{{print $2,$9":"$10+$3"-"$10+$4,$5}}' >pos.dic
#         Rscript {script_dir}/SD_SUM/scripts/t2t_mer_al.r  {wildcards.line} {base_dir}02_refSD/sam_cor/1_SD_CANPATH/sd.edge
#        """


# #####很重要的三个文件！！！RMTRFSAT.region RMSAT.sat RMTRF.rmtrf 
# rule process_line2_samSD: ##yes
#     input:
#         rules.process_line1_samSD.output,
#         samsim=rules.process_line.output
#     output:
#         output_bed="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/can/filin.bedend",
#         updaten="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/can/rm_trf.s.bed",
#         updaten1="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/can/groupin.ana",
#         updaten2="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/can/rm_in"
#     shell:
#         """
#         mkdir -p {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}
#         cd {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}
#         [ -d can ] && rm -r  can
#         [ ! -d can ] && mkdir -p can
         
#       cd can
#       paste <(cat ../{wildcards.line}.sd  |cut -f2|tr ":" "\\t" |tr "-" "\\t" ) <(cat ../{wildcards.line}.sd  |cut -f 3-4,9-10|awk 'OFS="\\t"{{print $3,$4+$1,$4+$2}}')  |less -S |tail -n +2 >t2tsdrm
#       bedtools intersect -a t2tsdrm -b <(cat {base_dir}/01_intersim/rm_trf.bed |cut -f 1-3) -wa -wb >groupinsd
#       echo "A"
#       paste <(cat ../{wildcards.line}.can  |cut -f2|tr ":" "\\t" |tr "-" "\\t" ) <(cat ../{wildcards.line}.can  |cut -f 3-4,9-10|awk 'OFS="\\t"{{print $3,$4+$1,$4+$2}}')  |less -S |tail -n +2 >t2trm
#       bedtools intersect -a t2trm -b <(cat {base_dir}/01_intersim/rm_trf.bed |cut -f 1-3) -wa -wb >groupin
#       bedtools subtract -a t2trm -b <(cat  {base_dir}/01_intersim/rm_trf.bed |cut -f 1-3 |bedtools sort |bedtools merge) -A  |cut -f 4-6>groupin.ana
#       Rscript {script}expand_rmtrf.r "groupin" "../t2tsdminimap/{wildcards.line}.fa.fai" "rm_in" 1
#       bash {script}transe.sh rm_in rm_in.transe
#       mv rm_in.transe rm_in
#       cat ../t2tsdminimap/T2Thave.bed   ../t2tsdminimap/T2Tpolymor1.bed ../t2tsdminimap/filin.bedend |cut -f 1-12 >t2tcoresbon.end ##*****************
#       bedtools subtract -a <(cat rm_in groupin.ana) -b <(cat t2tcoresbon.end |awk 'OFS="\\t"{{print $1,$2,$3"\\n"$4,$5,$6}}') >candidat.sub
#       bedtools subtract -a <(cat  candidat.sub |bedtools sort |bedtools merge) -b  ../allt2tsdcoorend_true.tsv >candidat.sub2
#       [ -f allSDsample.fa ] && rm allSDsample.fa
#       fa="../t2tsdminimap/{wildcards.line}.fa"
#       echo "B"
#       while IFS= read -r lin
#       do
#           chr=$(echo "$lin" | cut -f1)
#           start=$(echo "$lin" | cut  -f2)
#           end=$(echo "$lin" | cut  -f3)
#           samtools faidx $fa "$chr:$start-$end" >> allSDsample.fa
#       done < ../allt2tsdcoorend_true.tsv
#       samtools faidx $fa $(cat candidat.sub2|awk '{{print $1":"$2"-"$3}}' |tr "\\n" "\\t" )  >candidat.sub2.fa
#       minimap2 -c --eqx candidat.sub2.fa allSDsample.fa -A 5 -B 4 -O 40 -E 1 -s 1000 -t 12 > t2tsdsec2.paf
#       python {script}paf2bed.py  --paf  t2tsdsec2.paf  --o  all.end.statistics
#       less -S all.end.statistics  |awk '$10>=0.9 && $11>=1000 && $12>=0.5' >all.end.statistics.filt
#     less -S all.end.statistics.filt |tail -n +2 |awk 'OFS="\\t"{{print $1,$2,$3"\\n"$4,$5,$6}}' >rminref
#     bedtools coverage -a rminref -b ../RMTRF/RMTRFSAT.region |awk '$7!=1' >rmin.in
#     cp ../t2tsdminimap/{wildcards.line}.fa ./
#      echo "C"

#     if [ -s "rmin.in" ]; then
#         bash {script}run_rm_trf.sh rmin.in {wildcards.line} {RMsoft} {script} ##这步为跑trf和rm
#     else
#         touch rm.out
#         touch rm_trf.s.bed
#     fi

#     echo "D"
#     cat <(cat ../RMTRF/RMSAT.sat |awk 'OFS="\\t"{{print $0,"Satellite"}}') <(cat rm.out |cut -f 1-3,5 )  >allsat
#     cat rm_trf.s.bed ../RMTRF/RMTRF.rmtrf  >allrmtrf
#     bash {script}transe.sh allrmtrf allrmtrf.trane
#     bash {script}endfilt.sh allsat allrmtrf.trane all.end.statistics.filt filin.bedend



# """



#####很重要的三个文件！！！RMTRFSAT.region RMSAT.sat RMTRF.rmtrf 
rule process_line2_samSD: ##yes
    threads: workflow.cores
    input:
        rules.process_line1_samSD_sim2.output,
    output:
        updaten2="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/can/all.end.statistics"
    shell:
        """
        mkdir -p {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}
        cd {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}
        [ -d can ] && rm -r  can
        [ ! -d can ] && mkdir -p can
      cd can
      awk -f {script_dir}/ref_SD/sam_sd/scripts/resolve_candidate_contigs.awk {data_dir}FA/{wildcards.line}.fa.fai {base_dir}02_refSD/sam_cor/1_SD_CANPATH/output_split/{wildcards.line}.sim.can.END >t2trm
      bedtools intersect -a t2trm -b <(cat {base_dir}/01_intersim/rm_trf.bed |cut -f 1-3 |awk 'OFS="\\t"{{print $1,$2+1,$3}}') -wa -wb >groupin
      bedtools subtract -a t2trm -b <(cat  {base_dir}/01_intersim/rm_trf.bed |cut -f 1-3 |bedtools sort |bedtools merge|awk 'OFS="\\t"{{print $1,$2+1,$3}}') -A  |cut -f 4-6>groupin.ana
      Rscript {script_dir}/ref_SD/sam_sd/scripts/expand_rmtrf.r "groupin" {data_dir}FA/{wildcards.line}.fa.fai "rm_in" 1
      bash {script_dir}/ref_SD/sam_sd/scripts/transe.sh rm_in rm_in.transe
      mv rm_in.transe rm_in
      cat ../t2tsdminimap/T2T_SD.END |tail -n +2 |awk 'OFS="\\t"{{print $1,$2,$3"\\n"$4,$5,$6}}' |sort |uniq>T2TSD.in
      cat T2TSD.in |bedtools sort |bedtools merge >t2tcoresbon.end ##*****************
      bedtools subtract -a <(cat rm_in groupin.ana |sed 's/\\.0//g') -b t2tcoresbon.end  >candidat.sub
      [ -f allSDsample.fa ] && rm allSDsample.fa
      fa={data_dir}FA/{wildcards.line}.fa
      echo "B"
      # while IFS= read -r lin
      # do
      #     chr=$(echo "$lin" | cut -f1)
      #     start=$(echo "$lin" | cut  -f2)
      #     end=$(echo "$lin" | cut  -f3)
      #     samtools faidx $fa "$chr:$start-$end" >> allSDsample.fa
      # done < T2TSD.in
      bedtools getfasta -fi "$fa" -bed T2TSD.in -fo allSDsample.fa
      samtools faidx $fa $(cat candidat.sub|bedtools sort |bedtools merge|awk '{{print $1":"$2"-"$3}}' |tr "\\n" "\\t" )  >candidat.sub.fa
      python {sd_aligner:q} minimap2 candidat.sub.fa allSDsample.fa -c --eqx -A 5 -B 4 -O 40 -E 1 -s 1000 -t {threads} > t2tsdsec2.paf
      python {script_dir}/ref_SD/sam_sd/scripts/paf2bed.py  --paf  t2tsdsec2.paf  --o  all.end.statistics
      cat all.end.statistics  |awk '$10>=0.9 && $11>=1000 && $12>=0.5' >all.end.statistics.filt
    
"""

rule update_rmtrf_can1:
    input:
        rmnow=rules.process_line2_samSD.output
    output:
        output_bed="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/RMTRF1/RMTRF.OK"
    shell:
        """
        mkdir -p {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF1
        cd {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF1
        sam=$(head -n 1  ../t2tsdminimap/t2trm |cut -f1 |tr "#" "\\t" |awk '{{print $1"#"$2"#"}}')
        cat <(cat {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}/t2tsdminimap/rmin.in |cut -f 1-3)  <(cat {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF/RMTRFSAT.region |awk -v sam=$sam 'OFS="\\t"{{print sam$1,$2,$3}}')  >RMTRFSAT.region.temp
        cat {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}/t2tsdminimap/rm_trf.s.bed  <(cat {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF/RMTRF.rmtrf |awk -v sam=$sam 'OFS="\\t"{{print sam$1,$2,$3}}')>RMTRF.rmtrf.temp
        cat <(cat {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF/RMSAT.sat |awk -v sam=$sam 'OFS="\\t"{{print sam$1,$2,$3}}') <(cat {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}/t2tsdminimap/rm.out |grep "Satellite" |cut -f 1-3 )  >RMSAT.sat.temp
        mv RMTRFSAT.region.temp  RMTRFSAT.region
        mv RMTRF.rmtrf.temp  RMTRF.rmtrf
        mv RMSAT.sat.temp  RMSAT.sat
        touch RMTRF.OK
        """



rule filter_dup_sd:
    input:
        rmnow=rules.update_rmtrf_can1.output
    output:
        filtered="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/can/filin.bedend",
        intervals="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/can/rminref",
        rm="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/can/rm.out",
        rmtrf="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/can/rm_trf.s.bed"
    shell:
        """
        cd {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}/can
        cat all.end.statistics.filt |tail -n +2 |awk 'OFS="\\t"{{print $1,$2,$3"\\n"$4,$5,$6}}' >rminref
        bedtools coverage -a rminref -b ../RMTRF1/RMTRFSAT.region |awk '$7!=1' >rmin.in
        fa={data_dir}FA/{wildcards.line}.fa
        if [ -s "rmin.in" ]; then
            bash {script_dir}/ref_SD/sam_sd/scripts/run_rm_trf.sh rmin.in {wildcards.line} "x"  {script_dir}/ref_SD/sam_sd/scripts/ $fa  ##这步为跑trf和rm  
        else
            : > rm.out
            : > rm_trf.s.bed
        fi
        echo "D"
        cat <(cat ../RMTRF1/RMSAT.sat |awk 'OFS="\\t"{{print $0,"Satellite"}}') <(cat rm.out |cut -f 1-3,5 )  >allsat
        cat rm_trf.s.bed ../RMTRF1/RMTRF.rmtrf  >allrmtrf
        bash {script_dir}/ref_SD/sam_sd/scripts/transe.sh allrmtrf allrmtrf.trane
        bash {script_dir}/ref_SD/sam_sd/scripts/endfilt_12.sh allsat allrmtrf.trane all.end.statistics.filt filin.bedend
        """



rule merge_end_samSD: ##yes
    input:
        rules.filter_dup_sd.output.filtered,
    output:
        "{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/SDend"
    threads: 1
    shell:
        """
        cd {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}
        mkdir -p endfilt && cd endfilt
        rm -f *
        fa={data_dir}FA/{wildcards.line}.fa
        
        tail -n +2 {input:q} >filin.bedend
        if [ ! -s filin.bedend ]; then
            : > {output:q}
            exit 0
        fi

        shopt -s nullglob
        collect_filtered() {{
            local file
            for file in *_other.csv; do
                printf '%s\\n' "${{file%_other.csv}}"
            done >chlist
            if [ -s chlist ]; then
                Rscript {script_dir}/ref_SD/sam_sd/scripts/run2filt.r
            fi
            for file in *beforeminus0.9.csv *nomatch.csv *after.csv *nointe.csv; do
                tail -n +2 "$file"
            done | tr "," "\\t" | awk -F'\\t' '$10>=0.9 && $11>=1000 && $12>=0.5' | sort -u >ourend
        }}

        Rscript {script_dir}/ref_SD/sam_sd/scripts/ednfilt.r filin.bedend "$fa" {script_dir}/ref_SD/sam_sd/scripts/paf2bed.py {sd_aligner:q}
        collect_filtered
        if [ ! -s ourend ]; then
            : > {output:q}
            exit 0
        fi

        cd ..
        mkdir -p endfilt1 && cd endfilt1
        rm -f *
        cut -f 1-12 ../endfilt/ourend >panSD_T2T.bed
        Rscript {script_dir}/ref_SD/sam_sd/scripts/endfilt2.r panSD_T2T.bed "$fa" {script_dir}/ref_SD/sam_sd/scripts/paf2bed.py {sd_aligner:q}
        collect_filtered
        cut -f 1-12 ourend | sort -u > {output:q}
        """


rule update_can_reg:
    input:
       expand("{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/SDend",base_dir=base_dir,line=lines), #  rmnow=rules.filter_dup_sd.output  之后改一下 20260402
    output:
        "{base_dir}02_refSD/sam_cor/2_ALIGN/other/{line}.other",
        "{base_dir}02_refSD/sam_cor/2_ALIGN/T2TPANSD/{line}.t2tsd",
        "{base_dir}02_refSD/sam_cor/2_ALIGN/DUPPANSD/{line}.dupsd"
    shell:
        """
        cd {base_dir}02_refSD/sam_cor/2_ALIGN/
        mkdir -p {base_dir}02_refSD/sam_cor/2_ALIGN/other
        mkdir -p {base_dir}02_refSD/sam_cor/2_ALIGN/T2TPANSD
        mkdir -p {base_dir}02_refSD/sam_cor/2_ALIGN/DUPPANSD
        cat {wildcards.line}/can/candidat.sub |sort |uniq >./other/{wildcards.line}".other"
        cat {wildcards.line}/t2tsdminimap/T2T_SD.END  |sort |uniq >./T2TPANSD/{wildcards.line}".t2tsd"
        cat {wildcards.line}/SDend  |sort |uniq >./DUPPANSD/{wildcards.line}".dupsd"
        """





rule update_rmtrf_al:
    input:
        expand("{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/SDend",base_dir=base_dir,line=lines), ## rules.merge_end_samSD.output 之后改一下 20260402
        intervals=rules.filter_dup_sd.output.intervals,
        rm=rules.filter_dup_sd.output.rm,
        rmtrf=rules.filter_dup_sd.output.rmtrf,
    output:
        output_bed="{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/RMTRF2/RMTRF.OK"
    shell:
        """
        mkdir -p {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF2
        cd {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}/RMTRF2
        cat <(cut -f 1-3 {input.intervals:q})  ../RMTRF1/RMTRFSAT.region  |bedtools sort |bedtools merge >RMTRFSAT.region.temp
        cat {input.rmtrf:q}  ../RMTRF1/RMTRF.rmtrf >RMTRF.rmtrf.temp
        cat <(cat ../RMTRF1/RMSAT.sat |awk 'OFS="\\t"{{print $0,"Satellite"}}') <(cat {base_dir}02_refSD/sam_cor/2_ALIGN/{wildcards.line}/can/rm.out |cut -f 1-3,5 )  >RMSAT.sat.temp
        mv RMTRFSAT.region.temp  RMTRFSAT.region
        mv RMTRF.rmtrf.temp  RMTRF.rmtrf
        mv RMSAT.sat.temp  RMSAT.sat
        touch RMTRF.OK
        """




rule summa:
    input:
        expand("{base_dir}02_refSD/sam_cor/2_ALIGN/{line}/RMTRF2/RMTRF.OK",base_dir=base_dir,line=lines),
        expand("{base_dir}02_refSD/sam_cor/2_ALIGN/other/{line}.other",base_dir=base_dir,line=lines),
        expand("{base_dir}02_refSD/sam_cor/2_ALIGN/T2TPANSD/{line}.t2tsd",base_dir=base_dir,line=lines),
        expand("{base_dir}02_refSD/sam_cor/2_ALIGN/DUPPANSD/{line}.dupsd",base_dir=base_dir,line=lines)
    output:
        f"{base_dir}02_refSD/sam_cor/2_ALIGN/SAM_SD.OK"
    shell:
        """
        touch {output}
        """