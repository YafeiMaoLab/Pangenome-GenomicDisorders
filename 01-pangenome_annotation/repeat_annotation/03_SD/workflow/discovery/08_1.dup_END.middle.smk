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
        expand("{base_dir}03_nonref/03_DUP/3_PAIR_PATH/output/{line}.filtercsv.OK",base_dir=base_dir,line=lines),
        expand("{base_dir}03_nonref/03_DUP/3_PAIR_PATH/output/{line}.path.OK",base_dir=base_dir,line=lines),






rule para_Index_dup:
    input:
        f"{base_dir}03_nonref/03_DUP/2_SD_GENE/PATH_SPLIT/CHR_spli.OK",
    output:
        "{base_dir}03_nonref/03_DUP/2_SD_GENE/PATH_SPLIT/index.OK"
    shell:
        """
        cd {base_dir}/03_nonref/03_DUP/2_SD_GENE/PATH_SPLIT
        python {script_dir}/nonref_SD/scripts/construct_index.py --num_workers {threads}
        touch index.OK
        """





rule process_line_iter_n:
    input:
        rules.para_Index_dup.output
    output:
        "{base_dir}03_nonref/03_DUP/3_PAIR_PATH/output/{line}.filtercsv.OK"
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



rule gene_path_dup:
    input:
        "{base_dir}03_nonref/03_DUP/3_PAIR_PATH/output/{line}.filtercsv.OK" 
    output:
        "{base_dir}03_nonref/03_DUP/3_PAIR_PATH/output/{line}.path.OK"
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






        






        






        





