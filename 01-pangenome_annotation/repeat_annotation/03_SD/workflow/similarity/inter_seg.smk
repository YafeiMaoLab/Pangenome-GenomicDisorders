from pathlib import Path

graph_refine_script = str(Path(workflow.basedir).parent / "scripts/graph_refine_parallel.py")

base_dir=config['base_dir']
script_dir=config['script_dir']
data_dir=config['data_dir']
regpara=config['reg']
cen_mask=config['cen']

acro_mask=config['acro']

pro_name=config['name']
# VCF=data_dir+pro_name+".vcf"
VCF=config["vcf"]
GFA=config.get("gfa", data_dir+pro_name+".gfa")
GFABASE=config.get("gfabase", "gfabase")
kmer_db_dir=config["kmer_db_dir"].rstrip("/")+"/"

# BED=data_dir+name+".bed" 
sam_list=config['sam_lis'] #"/home/jmhan/project/APG_v1/run_decom/data/sam.lis"

import pandas as pd
samdf = pd.read_csv(sam_list,sep="\t",header=None)
refname=list(samdf[samdf[2]=="reference"][1])[0]
samname=list(samdf[samdf[2]!="reference"][1])
name=list(samdf[1])
lines = name
ref_fa=data_dir+"FA/"+refname+".fa"
reffai=pd.read_csv(ref_fa+'.fai',sep="\t",header=None)
split_cols = reffai[0].str.split('#', expand=True)
allchrom=list(split_cols[2])
allchrom = [chrom for chrom in split_cols[2] if chrom not in ["chrM", "chrMT", "MT", "NC_012920.1", "CN1v1_Hap_chrM", "CN1v1_Hap_chrY"]]
if config.get("chromosomes"):
    allchrom = [chrom for chrom in allchrom if chrom in config["chromosomes"]]


rule all:
	input:
		expand("{base_dir}02_index_construction/inter_seg/{chr}/chm13.sim",base_dir=base_dir, chr=allchrom),
		# expand("{base_dir}02_index_construction/inter_seg/{chr}/reg.vcfcor",base_dir=base_dir, chr=allchrom),
		expand("{base_dir}02_index_construction/inter_seg/{chr}/results.pkl",base_dir=base_dir, chr=allchrom),
		# expand("{base_dir}02_index_construction/inter_seg/{chr}/reg.sdsim.2k",base_dir=base_dir, chr=allchrom),
		expand("{base_dir}02_index_construction/inter_seg/{chr}/reg.out_n",base_dir=base_dir, chr=allchrom),
		expand("{base_dir}01_preproc/spli_vcf/{chr}/sam_cor/sam_cor.OK",base_dir=base_dir, chr=allchrom),
		expand("{base_dir}01_preproc/spli_vcf/{chr}/sam_cor/grouped.tsv",base_dir=base_dir, chr=allchrom),
		expand("{base_dir}02_index_construction/inter_seg/{chr}/gene_seq.inte",base_dir=base_dir, chr=allchrom),
		expand("{base_dir}02_index_construction/inter_seg/{chr}/gene_seq2.inte",base_dir=base_dir, chr=allchrom),
		expand("{base_dir}02_index_construction/inter_seg/{chr}/gene_sd_vscore_SDsd.OK",base_dir=base_dir, chr=allchrom),
		expand("{base_dir}02_index_construction/inter_seg/{chr}/reg.simout",base_dir=base_dir, chr=allchrom),
		expand("{base_dir}02_index_construction/inter_seg/{chr}/sim_n.out",base_dir=base_dir, chr=allchrom),







# rule gene_anchor:
# 	input:
# 		f"{base_dir}01_preproc/gene_prep.OK",
# 		"{base_dir}01_preproc/spli_vcf/{chr}/sam_cor/sam_cor.OK"
# 	output:
# 		"{base_dir}01_preproc/spli_vcf/{chr}/sam_anchor/sam_anchor.OK"
# 	shell:
# 		'''
# 		mkdir -p "{base_dir}01_preproc/spli_vcf/{wildcards.chr}/sam_anchor"
# 		cd "{base_dir}01_preproc/spli_vcf/{wildcards.chr}/sam_anchor"
# 		python {script_dir}/index_construction/scripts/confli_refine/gene_anchor_graph.py --w {base_dir}01_preproc/ --CHR  {wildcards.chr}
# 		touch sam_anchor.OK

# 		'''




rule gene_chrpair:
	input:
		f"{base_dir}01_preproc/spli_win/split.OK",
	output:
		f"{base_dir}01_preproc/chr_pair.lis.END",
	shell:
		'''
		cd "{base_dir}01_preproc/"
		output_file="chr_pair.lis"
		> "$output_file"
		for f in {base_dir}/01_preproc/spli_win/*_cor_window.bed; do
		    if [ -f "$f" ]; then
		        head -n 1 "$f" >> "$output_file"
		    fi
		done
		cat "$output_file"  |cut -f1 >rig 
		cat rig|awk -F'#' '{{print $NF}}' >lef
		paste lef rig >chr_pair.lis.END
		rm lef
		rm rig
		'''


# ### generate the continues region of each sample
# rule split_reg_csv: ##
# 	input:
# 		reg=f"{base_dir}01_preproc/reg.posCHM.csv"
# 	output:
# 		f"{base_dir}01_preproc/spli_reg/gene_reg_csv_split.OK"
# 	shell:
# 		"""
# 		mkdir -p "{base_dir}01_preproc/spli_reg"
# 		cd "{base_dir}01_preproc/spli_reg"
# 		awk '{{print > ($1 ".posCHM.csv")}}' {input.reg}
# 		touch gene_reg_csv_split.OK


# 		"""







rule gene_interseg_homo_var:
		threads: workflow.cores
		input:
			kmer_db_dir+"inter_seg_kmer.pkl",
			ref_fa,
			# f"{base_dir}01_preproc/gene_prep.OK",
			f"{base_dir}01_preproc/spli_win/split.OK",
			"{base_dir}01_preproc/spli_vcf/{chr}/reg.vcfcor"
		output:
			"{base_dir}02_index_construction/inter_seg/{chr}/chm13.sim"
		shell:
			"""
		    mkdir -p "{base_dir}02_index_construction/inter_seg/{wildcards.chr}"
		    cd "{base_dir}02_index_construction/inter_seg/{wildcards.chr}"
		    win=$(ls {base_dir}01_preproc/spli_win/*{wildcards.chr}_cor_window.bed)
		    python {script_dir}/index_construction/scripts/seg_homo/ref_sim.py --w  ${{win}}   --d {kmer_db_dir} --o chm13.sim --p {threads} --r {ref_fa} ##后面这些脚本内部的相关数据都要处理一下
			"""

rule gene_reg_out_bysam:
    threads: max(1, workflow.cores // min(2, max(1, len(allchrom))))
    input:
        geno="{base_dir}01_preproc/spli_vcf/{chr}/geno.vcf",
        sim="{base_dir}02_index_construction/inter_seg/{chr}/chm13.sim",
        names=f"{base_dir}01_preproc/chr_pair.lis.END",
        windows="{base_dir}01_preproc/spli_win/{chr}_cor_window.bed",
        code=str(Path(graph_refine_script).with_name("similarity_samples.py"))
    output:
        "{base_dir}01_preproc/spli_vcf/{chr}/sam_cor/sam_cor.OK"
    shell:
        r"""
        ref=$(awk -v chr={wildcards.chr:q} '$1 == chr {{ print $2 }}' {input.names:q})
        mkdir -p $(dirname {output:q})
        cd $(dirname {output:q})
        python {input.code:q} variants --windows {input.windows:q} --vcf {input.geno:q} --reference "$ref" --threads {threads}
        touch {output:q}
        """


rule gene_reg_out_bysam2: ##from  gene_reg_out_bysam
		input:
			"{base_dir}01_preproc/spli_vcf/{chr}/sam_cor/sam_cor.OK"
		output:
			"{base_dir}01_preproc/spli_vcf/{chr}/sam_cor/grouped.tsv"
		shell:
		    '''
		mkdir -p "{base_dir}01_preproc/spli_vcf/{wildcards.chr}/sam_cor"
		cd "{base_dir}01_preproc/spli_vcf/{wildcards.chr}/sam_cor"
		chrval=$(cat "{base_dir}01_preproc/chr_pair.lis.END" |grep "{wildcards.chr}$" |cut -f2)
		awk '{{print FILENAME "\\t" $0}}' *.var.inter |sed "s/.var.inter//g" |awk 'OFS="\\t"{{print $1"@"$2,$3,$4,$5,$6,$7}}' >inter.END
		awk '{{print FILENAME "\\t" $0}}' *dot |sed "s/.dot//g" |awk 'OFS="\\t"{{print $1"@"$2,$3,$4,$5}}' >dot.al
		
		Rscript -e '
		library(data.table)
		data<-fread("inter.END")
		library(dplyr)
		result <- data %>%
		  group_by(V1, V2, V3) %>%
		  summarise(
		    min_col5 = min(V5),
		    max_col6 = max(V6)
		  )
		result <- result %>%
		  ungroup() %>%  
		  mutate(
		    group_id = group_indices(., min_col5, max_col6)  # 按 min_col5 和 max_col6 重新分组编号
		  )

		new_df <- result %>%
		group_by(group_id) %>%
		slice(1) %>%  
		ungroup()
		result$s=pmin(result$V2,result$min_col5)
		result$e=pmax(result$V3,result$max_col6)
		fwrite(result,"END_new.win.al",sep="\\t",col.names=FALSE)
		' 
		cat  END_new.win.al |awk 'OFS="\\t"{{print $1,$7,$8,$2,$3,$4,$5,$6}}' >END_new.win.al.transloc
		bedtools coverage -a END_new.win.al.transloc  -b dot.al   >cov.al
		cat cov.al |awk '$12>0'|cut -f 1-8 >cor.dot.1 ##需要通过graph纠正的 conflict也要纠正
		cat cov.al |awk '$12==0' |cut -f 1-8 >cor.2 ##vcf可以计算的
		python -c '
import polars as pl
df=pl.read_csv("cor.2",separator="\\t",has_header=False)		
df = df.with_columns(
    pl.col("column_1")
      .str.split_exact("@", 1)
      .struct.rename_fields(["left", "right"])
      .alias("tmp")
).unnest("tmp")
grouped = (
df
.group_by(["right","column_2", "column_3", "column_4", "column_5",])
.agg(pl.col("left").implode())
)
grouped_flat = grouped.with_columns(pl.col("left").list.join(",").alias("left"))
grouped_flat.write_csv("grouped.tsv",separator="\\t")
		'

		'''



rule gene_reg_out_bysam3:
    threads: max(1, workflow.cores // min(2, max(1, len(allchrom))))
    input:
        marker="{base_dir}01_preproc/spli_vcf/{chr}/sam_cor/sam_cor.OK",
        windows="{base_dir}01_preproc/spli_win/{chr}_cor_window.bed",
        code=str(Path(graph_refine_script).with_name("similarity_samples.py"))
    output:
        "{base_dir}01_preproc/spli_vcf/{chr}/sam_cor/ref_cor.al"
    shell:
        r"""
        cd $(dirname {output:q})
        python {input.code:q} coverage --windows {input.windows:q} --threads {threads}
        """


# rule gene_interseg_homo_var2:
# 		input:
# 			"{base_dir}02_index_construction/inter_seg/{chr}/chm13.sim",
# 			f"{base_dir}01_preproc/chr_pair.lis.END"
# 		output:
# 			"{base_dir}02_index_construction/inter_seg/{chr}/reg.vcfcor"
# 		shell:
# 			"""
# 		    mkdir -p "{base_dir}02_index_construction/inter_seg/{wildcards.chr}"
# 		    cd "{base_dir}02_index_construction/inter_seg/{wildcards.chr}"
# 		    echo "A"
# 		    win=$(ls {base_dir}02_index_construction/bub/*{wildcards.chr}_cor_window.bed)
# 		    echo $win"a"
# 		    chrval=$(cat "{base_dir}01_preproc/chr_pair.lis.END" |grep "{wildcards.chr}$" |cut -f2)
# 			echo "$chrval"
# 			cat "{base_dir}01_preproc/spli_vcf/{wildcards.chr}/reg.vcfcor"  |awk -v chr=$chrval 'OFS="\\t"{{print chr,$2,$3}}' |bedtools sort |bedtools merge >reg.vcfcor
# 			echo "B"
# 			bedtools intersect -a ${{win}} -b reg.vcfcor  -wa -wb >x
# 			echo "C"
# 			Rscript -e '
# 			library(data.table)
# 			data<-fread("x")
# 			library(dplyr)
# 			result <- data %>%
# 			  group_by(V1, V2, V3) %>%
# 			  summarise(
# 			    min_col5 = min(V5),
# 			    max_col6 = max(V6)
# 			  )
# 			result <- result %>%
# 			  ungroup() %>%  
# 			  mutate(
# 			    group_id = group_indices(., min_col5, max_col6)  # 按 min_col5 和 max_col6 重新分组编号
# 			  )

# 			new_df <- result %>%
# 			group_by(group_id) %>%
# 			slice(1) %>%  
# 			ungroup()
# 			fwrite(new_df,"new.win",sep="\\t",col.names=FALSE)
# 			fwrite(result,"new.win.al",sep="\\t",col.names=FALSE)
# 			'
# 			"""






rule gene_interseg_calsims2k: ##from gene_reg_out_bysam2 
		threads: workflow.cores
		input:
			rules.gene_reg_out_bysam2.output,
			"{base_dir}01_preproc/spli_vcf/{chr}/headern",
			"{base_dir}01_preproc/spli_vcf/{chr}/reg.vcf",
			"{base_dir}01_preproc/spli_reg/{chr}.posCHM.txt",
			f"{base_dir}01_preproc/chr_pair.lis.END",
		output:
			"{base_dir}02_index_construction/inter_seg/{chr}/results.pkl"       ##<2k
		shell:
			"""
		  cd "{base_dir}02_index_construction/inter_seg/{wildcards.chr}"
			##<2k
			bedtools coverage -a <(cat "{base_dir}01_preproc/spli_vcf/{wildcards.chr}/sam_cor/grouped.tsv" |tail -n +2) -b {acro_mask} |awk '$10==0' |cut -f 1-6 >new.win.al.delacro
			chrval=$(cat "{base_dir}01_preproc/chr_pair.lis.END" |grep "{wildcards.chr}$" |cut -f2)
			# bedtools coverage -a <(cat "{base_dir}01_preproc/spli_reg/{wildcards.chr}.posCHM.txt" |awk -v chr=$chrval 'OFS="\\t"{{print chr,$2,$3}}' ) -b <(cat new.win.short |cut -f 1,4,5 |awk 'OFS="\\t"{{print $1,$2-1000,$3+1000}}' |awk 'OFS="\\t"{{$2=($2<0)?1:$2}} 1') |nl -  |awk '$8>0'  |cut -f1  >reg.posid
			# awk 'NR==FNR {{lines[$1]; next}} FNR==1 || FNR in lines'  <(cat reg.posid |awk '{{print $1+1}}' )  {base_dir}01_preproc/spli_reg/{wildcards.chr}.posCHM.csv >reg.pos
			cp {base_dir}01_preproc/spli_vcf/{wildcards.chr}/headern ./
			python {script_dir}/index_construction/scripts/seg_homo/sim_correct_s2k.py   --vcf {base_dir}01_preproc/spli_vcf/{wildcards.chr}/reg.vcf  --w new.win.al.delacro  --p {threads} --r {ref_fa}

			"""





rule gene_refine_graph_seq: ##from gene_interseg_calsims2k 
		threads: max(1, workflow.cores // min(2, max(1, len(allchrom))))
		input:
			"{base_dir}02_index_construction/inter_seg/{chr}/results.pkl",
			graph_code=graph_refine_script
		output:
			"{base_dir}02_index_construction/inter_seg/{chr}/gene_seq.OK"
		shell:
			"""
			cd {base_dir}02_index_construction/inter_seg/{wildcards.chr}/
			python {script_dir}/index_construction/scripts/confli_refine/gene_refine.py --dot {base_dir}01_preproc/spli_vcf/{wildcards.chr}/sam_cor/cor.dot.1   --conflict	error.log			#cor.dot.1 and the error.log dict: sam:[window1,window2]
			python {input.graph_code:q} --preproc {base_dir}01_preproc/ --chrom {wildcards.chr} --round 1 --threads {threads}
			touch gene_seq.OK
			"""


rule gene_interseg_calsims2k_db: ##from gene_interseg_calsims2k 
		threads: workflow.cores
		input:
			kmer_db_dir+"inter_seg_kmer.pkl",
			ref_fa,
			"{base_dir}02_index_construction/inter_seg/{chr}/results.pkl"
		output:
			"{base_dir}02_index_construction/inter_seg/{chr}/reg.out_n"       ##<2k
		shell:
			"""
		  cd "{base_dir}02_index_construction/inter_seg/{wildcards.chr}"
			python {script_dir}/index_construction/scripts/seg_homo/sim_correct_s2k_db_n.py --d1 {kmer_db_dir} --p {threads} --r {ref_fa}

			"""
##samtools faidx /home/jmhan/project/HPRC_v2/run_decom/data/FA/CHM13.fa CHM13#0#chrX  >now.fa
## 




rule gene_vscore_inte_out:
    threads: min(19, max(1, workflow.cores // min(2, max(1, len(allchrom)))))
    input:
        ready=rules.gene_refine_graph_seq.output,
        db=kmer_db_dir+"inter_seg_kmer.pkl",
        ref=ref_fa,
        code=str(Path(graph_refine_script).with_name("similarity_kmer_shards.py"))
    output:
        "{base_dir}02_index_construction/inter_seg/{chr}/gene_seq.inte"
    shell:
        r"""
        cd $(dirname {output:q})
        python {input.code:q} --database {input.db:q} --reference {input.ref:q} --round 1 --threads {threads}
        touch {output:q}
        """


rule inint_inte:
	input:
		rules.gene_reg_out_bysam3.output,
		rules.gene_interseg_calsims2k_db.output,
		rules.gene_vscore_inte_out.output
	output:
	    "{base_dir}02_index_construction/inter_seg/{chr}/other.reg"
	shell:
		"""
		cd "{base_dir}02_index_construction/inter_seg/{wildcards.chr}"
		awk 'FNR != 1' {{1..19}}.reg.out.sub > combined.al
		win=$(ls {base_dir}01_preproc/spli_win/*{wildcards.chr}_cor_window.bed)
		bedtools coverage -a $win -b {acro_mask} |awk '$7==0' |cut -f 1-3 >new.win
		python {script_dir}/index_construction/scripts/confli_refine/other_absent.py --fill reg.out_n --dot combined.al --corres "{base_dir}01_preproc/spli_vcf/{wildcards.chr}/sam_cor/ref_cor.al"
		"""



rule gene_refine_graph_seq2:
		threads: max(1, workflow.cores // min(2, max(1, len(allchrom))))
		input:
			rules.inint_inte.output,
			graph_code=graph_refine_script
		output:
			"{base_dir}02_index_construction/inter_seg/{chr}/gene_seq2.OK"
		shell:
			"""
			cd {base_dir}02_index_construction/inter_seg/{wildcards.chr}/
			python {input.graph_code:q} --preproc {base_dir}01_preproc/ --chrom {wildcards.chr} --round 2 --threads {threads}
			touch gene_seq2.OK
			"""


rule gene_vscore_inte_out2:
    threads: min(19, max(1, workflow.cores // min(2, max(1, len(allchrom)))))
    input:
        ready=rules.gene_refine_graph_seq2.output,
        db=kmer_db_dir+"inter_seg_kmer.pkl",
        ref=ref_fa,
        code=str(Path(graph_refine_script).with_name("similarity_kmer_shards.py"))
    output:
        "{base_dir}02_index_construction/inter_seg/{chr}/gene_seq2.inte"
    shell:
        r"""
        cd $(dirname {output:q})
        python {input.code:q} --database {input.db:q} --reference {input.ref:q} --round 2 --threads {threads}
        touch {output:q}
        """


rule gene_interseg_df:
	input:
			rules.gene_interseg_calsims2k_db.output,
			rules.inint_inte.output,
			rules.gene_reg_out_bysam3.output,
			rules.gene_vscore_inte_out2.output,
			# "{base_dir}02_index_construction/inter_seg/{chr}/reg.out_n"
	output:
			"{base_dir}02_index_construction/inter_seg/{chr}/gene_sd_vscore_SDsd.OK",
			"{base_dir}02_index_construction/inter_seg/{chr}/sim_n.out",
	shell:
		"""
		cd "{base_dir}02_index_construction/inter_seg/{wildcards.chr}"
		awk 'FNR != 1' {{1..19}}.reg.out.sub2 > combined.al2
		python {script_dir}/index_construction/scripts/seg_homo/inte_sim_refine.py --fill reg.out_n --dot combined.al --dot2 combined.al2 --corres "{base_dir}01_preproc/spli_vcf/{wildcards.chr}/sam_cor/ref_cor.al"
		touch gene_sd_vscore_SDsd.OK
		"""



rule gene_interseg_inte:
		input:
			rules.gene_interseg_df.output
		output:
			"{base_dir}02_index_construction/inter_seg/{chr}/reg.simout" 
		shell:
			"""
			cd "{base_dir}02_index_construction/inter_seg/{wildcards.chr}"
			cat > temp2_script.R << 'EOF'
			library(dplyr)
			library(data.table)

			dfal <- data.frame()
			trimmed_var <- function(x, prop = 0.05) {{
			  x=x[!is.na(x)]
			  lower <- quantile(x, probs = prop, na.rm = TRUE)
			  upper <- quantile(x, probs = 1 - prop, na.rm = TRUE)
			  x_trimmed <- x[x >= lower & x <= upper]
			  if (length(x_trimmed) < 2) {{
			    NA
			  }} else {{
			    sd(x_trimmed)
			  }}
			}}
			library(data.table)
			library(dplyr)
			library(foreach)
			df <- fread("sim_n.out", header = TRUE)
			  win1 <- df$win
			  df <- df %>% mutate(across(everything(), as.numeric))
			  trimsd <- apply(df, 1, trimmed_var)
			  df <- df %>% mutate(sdrow_max = pmax(!!!select(., -c("win")), na.rm = TRUE))

			  df %>%
			    mutate(win = win1, sdtrimsd = trimsd) %>%
			    select(win, sdrow_max, sdtrimsd) %>%
			    fwrite(paste0("reg.simout"), sep = "\\t")

EOF
			Rscript temp2_script.R
			"""


rule x:
		input:
			expand("{base_dir}02_index_construction/inter_seg/{chr}/reg.simout",base_dir=base_dir, chr=allchrom),





# rule clear_interseg_fold: 
# 	input:
# 		rules.gene_interseg_inte.output
# 	output:
# 		f"{base_dir}02_index_construction/inter_seg/interseg_gene.OK"
# 	shell:
# 		"""
# 		cd "{base_dir}02_index_construction/inter_seg/"
# 		find . -maxdepth 1 -type f ! -name 'reg.simout' -delete
# 		[ -d "refin_dot" ] && rm -rf "refin_dot"
# 		touch "interseg_gene.OK"
# 		"""

