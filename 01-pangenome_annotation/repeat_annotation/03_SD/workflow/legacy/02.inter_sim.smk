graph_anchor=config["graph_anchor"]
import os, re
candi_dir=config['candi_dir'] ###之前complex region decomposition对应的结果
base_dir=config['base_dir']
script_dir=config['script_dir']
data_dir=config['data_dir']
regpara=config['reg']
cen_mask=config['cen']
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
allchrom=[c for c in split_cols[2] if c not in {"chrM", "chrMT", "MT", "NC_012920.1", "CN1v1_Hap_chrM"}]
if config.get("chromosomes"):
    allchrom = [chrom for chrom in allchrom if chrom in config["chromosomes"]]


if 'RM' in config:
    RMfile = config['RM']
else:
    RMfile = None


if 'TRF' in config:
    TRFfile = config['TRF']
else:
    TRFfile = None




rule all:
	input:
		expand("{base_dir}prepro.OK",base_dir=base_dir, chr=allchrom),


rule gene_can_interseghomo:
		input:
			scores=expand("{candi_dir}02_index_construction/inter_seg/{chr}/reg.simout", candi_dir=candi_dir, chr=allchrom),
			reference=expand("{candi_dir}02_index_construction/inter_seg/{chr}/chm13.sim", candi_dir=candi_dir, chr=allchrom),
			windows=f"{candi_dir}01_preproc/cor_window.bed"
		output:
			f"{base_dir}01_intersim/input.rev" ,
			f"{base_dir}01_intersim/candidate.merge" 
		shell:
			'''
			cd "{base_dir}/01_intersim/"
			cat {input.scores:q}|cut -f 1-2 |grep -v "win" >simmax.al.add
			cat {input.reference:q} |cut -f 2-3 |grep -v "win" >ref.add
			python {script_dir}/inter_sim/scripts/mer.py simmax.al.add ref.add out
			cat out |awk '$2>=0.3' |less -S  |tr ":" "\\t" |tr "-" "\\t"  |bedtools sort | bedtools merge -d 200000 >candidate.merge
			bedtools intersect -a  {input.windows:q} -b candidate.merge  -wa  >input.rev

			'''


rule GENE_TRF_RM:
		input:
			{VCF}
		output:
			f"{base_dir}01_intersim/rm_trf.bed",
			f"{base_dir}01_intersim/rm_trf_cut1M.bed" ,
			f"{base_dir}01_intersim/refNmask.fa" 
		shell:
			'''
			cd "{base_dir}/01_intersim/"
			if [ -n "{RMfile}" ]; then
                [ -f RM.bed ] && rm RM.bed
	            echo "RM exists, link it"
	            ln -s {RMfile} ./RM.bed
	        else
	            echo "RM not provided, running RM pipeline"
	            cp {ref_fa} ./reg.fa
				RepeatMasker -x -parallel {threads} -species human reg.fa -e ncbi
				if [ -s reg.fa.out ]; then
				    RM2Bed.py reg.fa.out  ##如果没有out文件说明没有TE在这里
				    cat reg.fa_rm.bed | awk 'OFS="\\t"{{gsub(/[:,-]/,"\\t",$1); print}}' |awk 'OFS="\\t"{{print $1,$4+$2,$5+$2,$6,$7,$8,$9,$10,$11,$12}}' >RM.bed
				else
				    touch RM.bed
				fi
			fi
			
			if [ -n "{TRFfile}" ]; then
                [ -f TRF.bed ] && rm TRF.bed
                echo "TRF exists, link it"
                ln -s {TRFfile} ./TRF.bed
            else
                    echo "TRF not provided, running TRF pipeline"
                    cp {ref_fa} ./reg.fa
                    trf reg.fa  2 7 7 80 10 50 500 -h -l 20 -ngs >trf.out
                    python {script_dir}/inter_sim/scripts/trf2bed.py --i trf.out --o TRF.bed
            fi

			cat RM.bed <(cat TRF.bed 2>/dev/null | tail -n +2) 2>/dev/null | cut -f 1-3 |bedtools sort| bedtools merge > rm_trf.bed  ####?????????
			bedtools maskfasta -fi {ref_fa}  -bed rm_trf.bed -fo refNmask.fa -mc
			cat rm_trf.bed |awk '($3-$2)<1000000{{print $0}}' > rm_trf_cut1M.bed

			'''

rule clear_inter_sim:
	input:
		rules.gene_can_interseghomo.output,
		rules.GENE_TRF_RM.output
	output:
		f"{base_dir}prepro.OK" 
	shell:
		'''
		cd "{base_dir}/01_intersim/"
		find . -maxdepth 1 -type f ! -name 'rm_trf_cut1M.bed' ! -name 'TRF.bed'  ! -name 'rm_trf.bed'  ! -name 'RM.bed' ! -name 'refNmask.fa' ! -name 'input.rev' ! -name 'candidate.merge'  ! -name 'sim.out' -delete
		touch {output}

		'''







# python /home/jmhan/project/APG/github_final/PanSD/script/reference_SD/simcountnew.py -fa refNmask.fa -i input.rev ## 1 cores
# python /home/jmhan/project/APG/github_final/PanSD/script/reference_SD/writxt.py ## 30 cores


# snakemake -s /home/jmhan/project/APG/github_final/PanSD/script/reference_SD/SD.smk  -j 30 ## 2min
# fold="/home/jmhan/project/APG/github_final/PanSD/output/reference/"
# cp ./filt/beforegroup.txt ./
# ##是不是要加一下split文件夹新建
# Rscript /home/jmhan/project/APG/github_final/PanSD/script/reference_SD/1.group.r $fold"/filt/split/" $fold  ##1min
# cd $fold"/filt/split/"
# snakemake -s /home/jmhan/project/APG/github_final/PanSD/script/reference_SD/SD1.smk  -j 30 ###注意一下至少需要300G的内存

# snakemake -s /home/jmhan/project/APG/github_final/PanSD/script/reference_SD/endprocess.smk -j 1


