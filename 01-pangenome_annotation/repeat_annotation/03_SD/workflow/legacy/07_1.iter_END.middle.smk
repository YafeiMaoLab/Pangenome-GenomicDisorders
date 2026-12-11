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
        expand("{base_dir}03_nonref/02_ITER/3_PAIR_PATH/output/{line}.path.OK",base_dir=base_dir, line=lines)







rule gene_path_iter:
    input:
        "{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/processend/{line}.iter_sd.in"
    output:
        "{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/processend/{line}.path"
    shell:
        '''
        cd "{base_dir}/03_nonref/02_ITER/2_SD_GENE/{wildcards.line}/processend"
        : > {output:q}
        BASE_DIR="{graph_anchor}"
        quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2) 
        awk '{{print $4}}' {wildcards.line}.iter_sd.in| sort | uniq | while read -r ID; do
            BED_FILE="${{BASE_DIR}}/${{quename}}_${{ID}}.bed"
            if [[ -f "$BED_FILE" ]]; then
                echo "Processing ID: $ID"
                grep "$ID" {wildcards.line}.iter_sd.in |sort |uniq  >in
                sam=$(head -n 1 in |cut -f1)
                cat $BED_FILE | cut -f 5-  |awk -v sam=$sam 'OFS="\\t"{{print sam,$0}}' >compare
                bedtools intersect -a in -b compare -wa -wb >> {wildcards.line}.path
                echo "Saved ${{ID}}_intersect"
            else
                echo "Warning: File $BED_FILE not found."
            fi

        done
        '''



rule genge_cor: ##yes
    input:
        expand("{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/processend/{line}.path", line=lines,base_dir=base_dir)
    output:
        "{base_dir}03_nonref/02_ITER/2_SD_GENE/cor.pos.END"
    shell:
        '''
        cd {base_dir}/03_nonref/02_ITER/2_SD_GENE/
        cat {candi_dir}/01_preproc/conti_path/*REFcor.list >cor.pos
        cat cor.pos |tr "@" "\\t" |cut -f3 >lef.tem
        cat cor.pos |cut -f2 >rig.tem
        paste lef.tem rig.tem >cor.pos.END
        '''



rule path_to_json:
    input:
        path_file = rules.gene_path_iter.output,
        cor_file=rules.genge_cor.output
    output:
        json_file = "{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/processend/{line}.json"
    threads: 1
    run:
        try:
            df = pd.read_csv(str(input.path_file), sep='\t', header=None)
        except pd.errors.EmptyDataError:
            df = pd.DataFrame()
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


rule merge_pair: ##yes
    input:
        expand("{base_dir}03_nonref/02_ITER/2_SD_GENE/{line}/processend/{line}.json", line=lines,base_dir=base_dir)
    output:
        f"{base_dir}03_nonref/02_ITER/2_SD_GENE/PATH_SPLIT/PATH.SPLI.OK"
    shell:
        '''
        cd {base_dir}/03_nonref/02_ITER/2_SD_GENE/
        mkdir -p {base_dir}/03_nonref/02_ITER/2_SD_GENE/PATH_SPLIT
        cat {candi_dir}/01_preproc/conti_path/*REFcor.list >cor.pos
        cat cor.pos |tr "@" "\t" |cut -f3 >lef.tem
        cat cor.pos |cut -f2 >rig.tem
        paste lef.tem rig.tem >cor.pos.END
        python {script_dir}/nonref_SD/scripts/dup_simi_json.py --input_pattern {base_dir}/03_nonref/02_ITER/2_SD_GENE/ --num_workers {threads}
        cd {base_dir}/03_nonref/02_ITER/2_SD_GENE/PATH_SPLIT
        for subchr in {allchrom}; do
        cat {base_dir}/03_nonref/02_ITER/2_SD_GENE/*/processend/*.${{subchr}}.filtered.path |grep -v "fromchr" >${{subchr}}.filtered.path
        done
        touch PATH.SPLI.OK
        '''

rule gene_cor_id: ##每个其他样本的区域找到所有样本的对应关系
    input:
        rules.merge_pair.output
    output:
        "{base_dir}03_nonref/02_ITER/2_SD_GENE/PATH_SPLIT/CHR_spli.OK"
    shell:
        """
        cd {base_dir}/03_nonref/02_ITER/2_SD_GENE/PATH_SPLIT
        cat {candi_dir}/01_preproc/conti_path/*_REFcor.pos  |grep -v "REFSAM" >al.POS
        python {script_dir}/nonref_SD/scripts/check_corID.py --path_a_dir {base_dir}/03_nonref/02_ITER/2_SD_GENE/PATH_SPLIT/ --file_b al.POS
        touch CHR_spli.OK
        """




rule process_line_iter_n:  ##yes
    input:
        f"{base_dir}03_nonref/02_ITER/2_SD_GENE/PATH_SPLIT/CHR_spli.OK" #rules.gene_cor_id.output 之后改一下20260410
    output:
        "{base_dir}03_nonref/02_ITER/3_PAIR_PATH/output/{line}.path.OK" ##{line}_{chr}can_sd.cor.higncon
    shell:
        """
        mkdir -p {base_dir}/03_nonref/02_ITER/3_PAIR_PATH/output
        cd {base_dir}/03_nonref/02_ITER/3_PAIR_PATH
        quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
        for subchr in {allchrom}; do
        python {script_dir}/nonref_SD/scripts/iter_path.py --S ${{quename}} --c ${{subchr}} --l {base_dir}/03_nonref/02_ITER/2_SD_GENE/PATH_SPLIT/final_results/ --p {graph_anchor} --i {base_dir}03_nonref/02_ITER/2_SD_GENE/PATH_SPLIT/${{subchr}}.filtered.path --o {base_dir}03_nonref/02_ITER/3_PAIR_PATH/output/{wildcards.line}_${{subchr}}can_sd.cor.higncon
        done
        mkdir -p {base_dir}/03_nonref/02_ITER/3_PAIR_PATH/output
        cd {base_dir}/03_nonref/02_ITER/3_PAIR_PATH/output
        touch {wildcards.line}.path.OK
        """
