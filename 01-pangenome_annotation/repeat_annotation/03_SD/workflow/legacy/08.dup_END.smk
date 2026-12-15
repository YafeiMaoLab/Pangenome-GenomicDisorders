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
        f"{base_dir}03_nonref/03_DUP/2_SD_GENE/PATH_SPLIT/CHR_spli.OK",
        expand("{base_dir}03_nonref/03_DUP/2_SD_GENE/{line}/processend/{line}.dup_sd.in",base_dir=base_dir, line=lines)


rule filter_process: ##yes ###算啦好像本来生成的新的就很少，就先这样不cluster了
    input:
        "{base_dir}02_refSD/sam_cor/2_ALIGN/DUPPANSD/{line}.dupsd"
    output:
        "{base_dir}03_nonref/03_DUP/2_SD_GENE/{line}/processend/{line}.dup_sd.in"
    threads: 1  
    shell:
        """
        mkdir -p {base_dir}/03_nonref/03_DUP/2_SD_GENE/{wildcards.line}/processend ##modify
        cd {base_dir}/03_nonref/03_DUP/2_SD_GENE/{wildcards.line}/processend
        cat "{base_dir}02_refSD/sam_cor/2_ALIGN/DUPPANSD/{wildcards.line}.dupsd" > other.end
        cat other.end |cut -f 1-6 >x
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
        bedtools intersect -a uniqpair.bed -b {wildcards.line}.tem -wa -wb  |cut -f 1-3,7>{wildcards.line}.dup_sd.in
        """


rule gene_path_dup:
    input:
        rules.filter_process.output
    output:
        "{base_dir}03_nonref/03_DUP/2_SD_GENE/{line}/processend/{line}.path"
    shell:
        '''
        cd "{base_dir}/03_nonref/03_DUP/2_SD_GENE/{wildcards.line}/processend"
        : > {output:q}
        BASE_DIR="{graph_anchor}"
        quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2) 
        awk '{{print $4}}' {wildcards.line}.dup_sd.in| sort | uniq | while read -r ID; do
            BED_FILE="${{BASE_DIR}}/${{quename}}_${{ID}}.bed"
            if [[ -f "$BED_FILE" ]]; then
                echo "Processing ID: $ID"
                grep "$ID" {wildcards.line}.dup_sd.in |sort |uniq >in
                sam=$(head -n 1 in |cut -f1)
                cat $BED_FILE | cut -f 5-  |awk -v sam=$sam 'OFS="\\t"{{print sam,$0}}' >compare
                bedtools intersect -a in -b compare -wa -wb >> {wildcards.line}.path
                echo "Saved ${{ID}}_intersect"
            else
                echo "Warning: File $BED_FILE not found."
            fi

        done
        '''



rule genge_cor_dup: ##yes
    input:
        expand("{base_dir}03_nonref/03_DUP/2_SD_GENE/{line}/processend/{line}.path", line=lines,base_dir=base_dir)
    output:
        "{base_dir}03_nonref/03_DUP/2_SD_GENE/cor.pos.END"
    shell:
        '''
        cd {base_dir}/03_nonref/03_DUP/2_SD_GENE/
        cat {candi_dir}/01_preproc/conti_path/*REFcor.list >cor.pos
        cat cor.pos |tr "@" "\\t" |cut -f3 >lef.tem
        cat cor.pos |cut -f2 >rig.tem
        paste lef.tem rig.tem >cor.pos.END
        '''



rule path_to_json_dup:
    input:
        path_file = rules.gene_path_dup.output,
        cor_file=rules.genge_cor_dup.output
    output:
        json_file = "{base_dir}03_nonref/03_DUP/2_SD_GENE/{line}/processend/{line}.json"
    threads: 1
    run:
        df = pd.read_csv(str(input.path_file), sep='\t', header=None) if os.path.getsize(str(input.path_file)) else pd.DataFrame()
        cor_ID = pd.read_csv(str(input.cor_file), sep='\t', header=None)
        cor_dict = dict(zip(cor_ID[1], cor_ID[0]))
        if df.empty:
            result_dict = {}
        else:
            df['chrom'] = df[3].map(cor_dict).fillna(df[3])
            df['ID'] =df['chrom'].astype(str) + '@' + df[0].astype(str) + '@' + df[1].astype(str) + '@' + df[2].astype(str)
            result_dict = df.groupby('ID')[8].apply(list).to_dict()
        with open(output.json_file, 'w', encoding='utf-8') as f:
            json.dump(result_dict, f, indent=4, ensure_ascii=False)





rule merge_pair_dup: ##yes
    input:
        expand("{base_dir}03_nonref/03_DUP/2_SD_GENE/{line}/processend/{line}.json", line=lines,base_dir=base_dir)
    output:
        f"{base_dir}03_nonref/03_DUP/2_SD_GENE/PATH_SPLIT/PATH.SPLI.OK"
    shell:
        '''
        cd {base_dir}/03_nonref/03_DUP/2_SD_GENE/
        mkdir -p {base_dir}/03_nonref/03_DUP/2_SD_GENE/PATH_SPLIT
        cat {candi_dir}/01_preproc/conti_path/*REFcor.list >cor.pos
        cat cor.pos |tr "@" "\t" |cut -f3 >lef.tem
        cat cor.pos |cut -f2 >rig.tem
        paste lef.tem rig.tem >cor.pos.END
        python {script_dir}/nonref_SD/scripts/dup_simi_json.py --input_pattern {base_dir}/03_nonref/03_DUP/2_SD_GENE/ --num_workers {threads}
        cd {base_dir}/03_nonref/03_DUP/2_SD_GENE/PATH_SPLIT
        shopt -s nullglob
        for subchr in {allchrom}; do
            for path_file in ../*/processend/*."${{subchr}}".filtered.path; do
                awk '!/fromchr/' "$path_file"
            done >"${{subchr}}.filtered.path"
        done
        touch PATH.SPLI.OK
        '''

rule gene_cor_id_dup: ##每个其他样本的区域找到所有样本的对应关系
    input:
        rules.merge_pair_dup.output
    output:
        "{base_dir}03_nonref/03_DUP/2_SD_GENE/PATH_SPLIT/CHR_spli.OK"
    shell:
        """
        cd {base_dir}/03_nonref/03_DUP/2_SD_GENE/PATH_SPLIT
        cat {candi_dir}/01_preproc/conti_path/*_REFcor.pos  |grep -v "REFSAM" >al.POS
        python {script_dir}/nonref_SD/scripts/check_corID.py --path_a_dir {base_dir}/03_nonref/03_DUP/2_SD_GENE/PATH_SPLIT/ --file_b al.POS
        touch CHR_spli.OK
        """


