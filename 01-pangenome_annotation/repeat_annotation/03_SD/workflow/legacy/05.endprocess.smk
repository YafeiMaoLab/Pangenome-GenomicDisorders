sd_aligner = workflow.basedir + "/../scripts/refine_alignment.py"
graph_anchor=config["graph_anchor"]
import os, re
import os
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
lines = name
ref_fa=data_dir+"FA/"+refname+".fa"
reffai=pd.read_csv(ref_fa+'.fai',sep="\t",header=None)
split_cols = reffai[0].str.split('#', expand=True)
allchrom=[chrom for chrom in list(split_cols[2]) if chrom not in ['chrY', 'chrM', 'NC_012920.1']]
if config.get("chromosomes"):
    allchrom = [chrom for chrom in allchrom if chrom in config["chromosomes"]]

split_dir = os.path.join(base_dir, "02_refSD_mer/ref_cor/filt/split/minimapsplit")
minimap_dir1 = os.path.join(base_dir, "02_refSD/ref_cor/filt/split/minimapspnow")
minimap_dir2 = os.path.join(base_dir, "02_refSD_mer/ref_cor/filt/split/minimapspnow")
allclus_dir = os.path.join(base_dir, "02_refSD/ref_cor/filt/split/endfilt")
allclus_dir1= os.path.join(base_dir, "02_refSD/ref_cor/filt/split/endfilt1")
END= os.path.join(base_dir, "02_refSD/ref_cor/filt/split/END")
fasta_file1=ref_fa
fasta_file2=ref_fa

rule all:
    input:
        os.path.join(minimap_dir1, "res/refine.bed"),
        os.path.join(minimap_dir2, "res/refine.bed"),
        os.path.join(allclus_dir, "ourend"),
        os.path.join(allclus_dir1, "SDend"),
        os.path.join(END, "REF.end"),
        


rule refine_combine:
    input:
        f"{base_dir}/02_refSD/ref_cor/filt/split/check.OK",
        os.path.join(minimap_dir1, "other.sd")
    output:
        os.path.join(minimap_dir1, "res/refine.bed")
    shell:
        """
        cd {minimap_dir1}
        cat  {minimap_dir1}/res/*.txt | awk 'OFS="\\t"{{print $4,$18,$19,$1,$20,$21,$16,$17,$22,$13,$14,$15}}' >{minimap_dir1}/res/refine || touch {minimap_dir1}/res/refine
        bash  {script_dir}/ref_SD/SD_cordi/scripts/endfilt.sh {base_dir}/01_intersim/RM.bed  {base_dir}/01_intersim/rm_trf.bed {minimap_dir1}/res/refine {output}

        """


rule refine_combine2:
    input:
        f"{base_dir}/02_refSD_mer/ref_cor/filt/split/check.OK",
        os.path.join(minimap_dir2, "other.sd")
    output:
        os.path.join(minimap_dir2, "res/refine.bed")
    shell:
        """
        cd {minimap_dir2}
        cat  {minimap_dir2}/res/*.txt | awk 'OFS="\\t"{{print $4,$18,$19,$1,$20,$21,$16,$17,$22,$13,$14,$15}}' >{minimap_dir2}/res/refine || touch {minimap_dir2}/res/refine
        bash  {script_dir}/ref_SD/SD_cordi/scripts/endfilt.sh {base_dir}/01_intersim/RM.bed  {base_dir}/01_intersim/rm_trf.bed {minimap_dir2}/res/refine {output}

        """




rule merge_end:
    input:
        refineres=os.path.join(minimap_dir1, "res/refine.bed"),
        minires=os.path.join(minimap_dir1, "other.sd"),
        refineres1=os.path.join(minimap_dir2, "res/refine.bed"),
        minires1=os.path.join(minimap_dir2, "other.sd"),
    output:
        os.path.join(allclus_dir, "ourend")
    threads: 1  
    shell:
        """
        mkdir -p {base_dir}/02_refSD/ref_cor/filt/split/endfilt && cd {base_dir}/02_refSD/ref_cor/filt/split/endfilt
        cat {input.refineres} {input.minires} {input.refineres1} {input.minires1} >other.sd
        Rscript {script_dir}/ref_SD/SD_cordi/scripts/ednfilt.r other.sd  {fasta_file1} {script_dir}/ref_SD/SD_cordi/scripts/cigar_call.py {sd_aligner:q}
        ls |grep "csv"|less -S |tr "_" "\\t" |less -S |tail -n +3 |awk 'OFS="_"{{print $1,$2}}' |sort |uniq |less -S >chlist
        Rscript {script_dir}/ref_SD/SD_cordi/scripts/run2filt.r
        echo "A"
        shopt -s nullglob
        cat *beforeminus0.9.csv *nomatch.csv *after.csv *nointe.csv  >reg.temp 
        shopt -u nullglob
        echo "D"
        cat  reg.temp | tr "," "\\t" | tail -n  +2 |awk -F'\\t' '$10>=0.9 && $11>=1000 && $12>=0.5{{print $0}}'|less -S |grep -v "V1" |sort |uniq >{output}
        echo "B"
        cd ..
        """


rule merge_end2:
    input:
        os.path.join(allclus_dir, "ourend")
    output:
        os.path.join(allclus_dir1, "SDend")
    threads: 1  
    shell:
        """
        mkdir -p {base_dir}/02_refSD/ref_cor/filt/split/endfilt1 && cd {base_dir}/02_refSD/ref_cor/filt/split/endfilt1
        less -S  {input} |cut -f 1-12 >panSD_T2T.bed
        Rscript {script_dir}/ref_SD/SD_cordi/scripts/endfilt2.r panSD_T2T.bed  {fasta_file1} {script_dir}/ref_SD/SD_cordi/scripts/cigar_call.py {sd_aligner:q}
        ls |grep "csv"|less -S |tr "_" "\\t" |less -S |tail -n +3 |awk 'OFS="_"{{print $1,$2}}' |sort |uniq |less -S >chlist
        Rscript {script_dir}/ref_SD/SD_cordi/scripts/run2filt.r
        shopt -s nullglob
        cat *beforeminus0.9.csv *nomatch.csv *after.csv *nointe.csv  | tr "," "\\t" | tail -n  +2 |awk -F'\\t' '$10>=0.9 && $11>=1000 && $12>=0.5{{print $0}}'|less -S |grep -v "V1" |sort |uniq >{output}
        shopt -u nullglob
        """



rule GENE_ENDSD:
    input:
        os.path.join(allclus_dir1, "SDend")
    output:
        os.path.join(END, "REF.end")
    threads: 1  
    shell:
        """
        cd {END}
        cat {input} |cut -f 1-12 |grep -v "chrY" >T2Tchm13v1.1SD_delchrY.txt
        cat {base_dir}/01_intersim/RM.bed | grep Satellite | cut -f 1-3 | bedtools sort -i - |  bedtools merge -i - | bedtools coverage -header -a <(cat T2Tchm13v1.1SD_delchrY.txt |tail -n +2) -b -  >end1.statistics.ascov.txt
        less -S  end1.statistics.ascov.txt |awk '$16<=0.7{{print $0}}' |cut -f 1-12  >end1.statistics.ascov.end
        bedtools coverage -a <(less -S end1.statistics.ascov.end) -b  {base_dir}/01_intersim/rm_trf.bed|less -S |awk '{{print $0,$15-$14}}' |awk '$17>=500{{print $0}}' |cut -f 1-12 >SDend1.txt
        less -S SDend1.txt |awk 'OFS="\\t"{{print $4,$5,$6,$1,$2,$3,$7,$8,$9,$10,$11,$12}}' |less -S >SDend1.txt.lef
        bedtools coverage -a <(less -S SDend1.txt.lef) -b  {base_dir}/01_intersim/rm_trf.bed|less -S |awk '{{print $0,$15-$14}}' |awk '$17>=500{{print $0}}'   >SDend1.txt
        less -S SDend1.txt | awk '!($1==$4 && (($5<=$2 && $6>=$2)||($5<=$3 && $6>=$3)||($2<=$5 && $3>=$5)||($2<=$6 && $3>=$6)))' |sort |uniq |awk 'OFS="\\t"{{print $4,$5,$6,$1,$2,$3,$7,$8,$9,$10,$11,$12}}' >{output}
        """
