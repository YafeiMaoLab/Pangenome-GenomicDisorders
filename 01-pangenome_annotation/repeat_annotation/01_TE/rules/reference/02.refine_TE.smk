candi_dir=config['candi_dir'] ###Previous complex region decomposition results
base_dir=config['base_dir']
script_dir=config['script_dir']
data_dir=config['data_dir']
regpara=config['reg']
cen_mask=config['cen']
acro_mask=config['acro']
dup_file="/data/3/users/jmhan/HPRC2/spli_gfa_chrom/output2/cluster_output/dup.tem.al.END.add"
# less -S /data/3/users/jmhan/HPRC2/spli_gfa_chrom/output2/cluster_output/dup.tem.al.END |tr "@" "\t" |awk 'OFS="\t"{print $1"@"$2"@"$3"@"$4"@"$5,$6,$7+$4,$8+$4}' >/data/3/users/jmhan/HPRC2/spli_gfa_chrom/output2/cluster_output/dup.tem.al.END.add
# cd /data/3/users/jmhan/HPRC2/spli_gfa_chrom/output2/cluster_output/PARA
# cat *.fa_rm.final.bed >al.TE.dup.bed
# less -S al.TE.dup.bed |cut -f1 >x
# cat x |tr ":" "\t" |cut -f1 >y
# cat x |tr ":" "\t" |cut -f2 |tr "-" "\t" >z
# paste y z <(cat al.TE.dup.bed |cut -f2-) |awk 'OFS="\t"{print $1,$4+$2,$5+$2,$6,$7,$8,$9,$10,$11,$12}' |awk '$7 ~ /^(Retroposon|LTR|DNA|SINE|LINE)$/'|less -S  >dup.TE


if 'RM' in config:
    RMfile = config['RM']
else:
    RMfile = None


if regpara == "local":
	BED=data_dir+name+".bed" 
else:
	BED=None


pro_name=config['name']
# VCF=data_dir+pro_name+".vcf"
VCF=config.get("vcf", "")
GFA=data_dir+pro_name+".gfa"
GFABASE="/home/jmhan/pangenome/software/gfabase"

# BED=data_dir+name+".bed" 
sam_list=data_dir+"samlis.txt"


import pandas as pd
samdf = pd.read_csv("/home/jmhan/project/HPRC_v2/run_decom/data/samlis.txt",sep="\t",header=None)
refname=list(samdf[samdf[2]=="reference"][1])[0]
samname=list(samdf[samdf[2]!="reference"][1])
name=list(samdf[1])
lines = name
ref_fa=data_dir+"FA/"+refname+".fa"
reffai=pd.read_csv(ref_fa+'.fai',sep="\t",header=None)
split_cols = reffai[0].str.split('#', expand=True)
allchrom=list(split_cols[2])


rule all:
	input:
		expand("{base_dir}02_index_construction/TE_div/01_refine_data/{line}/check.in",base_dir=base_dir,line=lines),
		expand("{base_dir}02_index_construction/TE_div/01_refine_data/{line}/check1.in",base_dir=base_dir,line=lines),
		expand("{base_dir}02_index_construction/TE_div/01_refine_data/{line}/check2.in",base_dir=base_dir,line=lines),
		expand("{base_dir}02_index_construction/TE_div/01_refine_data/{line}/check3.in",base_dir=base_dir,line=lines),
		expand("{base_dir}02_index_construction/TE_div/01_refine_data/{line}/combine.OK",base_dir=base_dir,line=lines),





rule check_point_TE_res:
	input:
		expand("{candi_dir}02_index_construction/TE_div/{chr}/RM.OK",candi_dir=candi_dir, chr=allchrom)
	output:
		"{base_dir}02_index_construction/TE_div/01_refine_data/RM.OK"
	shell:
		'''
		mkdir -p "{base_dir}02_index_construction/TE_div/01_refine_data/"
		cd "{base_dir}02_index_construction/TE_div/01_refine_data/"
		[ -f test.seq.in.fai ] && rm test.seq.in.fai
		[ -f sv.RM_TE.bed ] && rm sv.RM_TE.bed
		for i in {{1..22}} X;do
		cat {candi_dir}/02_index_construction/TE_div/chr${{i}}/output_n.fasta.fai |awk -v chr=chr${{i}} 'OFS="\\t"{{print $0,chr}}'  >>test.seq.in.fai
		rm_dir="{candi_dir}/02_index_construction/TE_div/chr${{i}}"
		sed -e 's/^/output_/' -e 's/$/_n.fasta_rm.bed/' "$rm_dir/rm_batches.txt" | sort |
		while IFS= read -r bed; do cat -- "$rm_dir/$bed"; done | awk '$7 ~ /^(Retroposon|LTR|DNA|SINE|LINE)$/'|awk -v chr=chr${{i}} 'OFS="\\t"{{print $0,chr}}' >>sv.RM_TE.bed
		cat {candi_dir}/02_index_construction/TE_div/chr${{i}}/output_n.fasta |grep ">" >chr${{i}}.fasta.header
		echo $i
		done
		touch RM.OK
		'''




rule gene_sim_sv_reg:
	input:
		"{base_dir}02_index_construction/TE_div/pre_data/gene_path/output/spli.{line}_spli.OK",
		rules.check_point_TE_res.output
	output:
		"{base_dir}02_index_construction/TE_div/01_refine_data/{line}/check.in"
	shell:
		'''
		mkdir -p "{base_dir}02_index_construction/TE_div/01_refine_data/{wildcards.line}"
		cd "{base_dir}02_index_construction/TE_div/01_refine_data/{wildcards.line}"
		if [ "{wildcards.line}" = "{refname}" ]; then
        touch check.in
	    else
	    if [ ! -f "test.seq.in" ] || [ ! -s "test.seq.in" ]; then
		    cat {base_dir}02_index_construction/TE_div/pre_data/gene_path/output/{wildcards.line}* >{wildcards.line}.alsim.TE 
			cat {wildcards.line}.alsim.TE |awk '$1!=0' |grep -v "UNK" |grep -v "chrY">{wildcards.line}.alsim.TE.END
			quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
			NAME=$(echo $quename | sed 's/_1$/@1/' | sed 's/_2$/@2/'| sed 's/_0$/@0/')
			cat {dup_file} |grep $NAME >{wildcards.line}.dup
			[ -f test.seq.in ] && rm test.seq.in
			[ -f test.del.in ] && rm test.del.in
			for i in {{1..22}} X;do
			cat {base_dir}02_index_construction/TE_div/01_refine_data/chr${{i}}.fasta.header |grep $NAME |awk -v chr=chr${{i}} 'OFS=","{{print $0,chr}}'>>test.seq.in ||true
			cat {candi_dir}/02_index_construction/TE_div/chr${{i}}/DEL.in |grep $NAME|awk -v chr=chr${{i}} 'OFS="\\t"{{print $0,chr}}' >>test.del.in ||true
			echo $i

			done
		fi

		touch check.in
	    fi




		
        '''



rule gene_refine:
	input:
		rules.gene_sim_sv_reg.output
	output:
		"{base_dir}02_index_construction/TE_div/01_refine_data/{line}/check1.in"
	shell:
		'''
		cd "{base_dir}02_index_construction/TE_div/01_refine_data/{wildcards.line}"
		if [ "{wildcards.line}" = "{refname}" ]; then
			touch check1.in
		else
			if [ ! -f "refine.bed" ]; then
			quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
	        input_file="{candi_dir}/01_preproc/conti_path/${{quename}}_REFcor.pos"
	        tail -n +2 "$input_file" | cut -f 11 |less -S |tr "@" "\\t" |awk '{{print $1"#"$2"#"$3}}' >{wildcards.line}.lef.tem
	        tail -n +2 "$input_file" | awk 'OFS="\\t"{{print $9,$10,$12,$7,$8}}'> {wildcards.line}.rig.tem
	        paste {wildcards.line}.lef.tem {wildcards.line}.rig.tem >{wildcards.line}.tem
			bedtools coverage  -a {base_dir}/02_index_construction/TE_div/pre_data/RM_TE_final.bed -b {wildcards.line}.tem |awk '$14==1'  |cut -f 1-10>ref.TE.bed

			quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
			NAME=$(echo $quename | sed 's/_1$/#1/' | sed 's/_2$/#2/'| sed 's/_0$/#0/')
			fai={data_dir}FA/{wildcards.line}.fa.fai
			Rscript /home/jmhan/project/APG/github/06_Pan-TE_RUN/run/HPRC1/scripts/process_sv.r {base_dir}/02_index_construction/TE_div/01_refine_data/test.seq.in.fai
	        Rscript /home/jmhan/project/APG/github/06_Pan-TE_RUN/run/HPRC1/scripts/inter_TE.r ${{NAME}}# {wildcards.line}.alsim.TE.END {wildcards.line}.dup $fai {base_dir}/02_index_construction/TE_div/01_refine_data/sv.RM_TE.bed
	        fi
	    fi
        touch check1.in
        '''



rule gene_refine_RM:
	input:
		rules.gene_refine.output
	output:
		"{base_dir}02_index_construction/TE_div/01_refine_data/{line}/check2.in"
	shell:
		'''
		cd "{base_dir}02_index_construction/TE_div/01_refine_data/{wildcards.line}"
		if [ "{wildcards.line}" = "{refname}" ]; then
			touch check2.in
		else
			if [ ! -f "RM.in.fa.out" ]; then
				cat refine.bed |tail -n +2 |bedtools sort |bedtools merge |awk '$3-$2>20' >refine.bed.in
	            FA={data_dir}FA/{wildcards.line}.fa
				[ -f RM.in.fa ] && rm RM.in.fa
			    [ -f newid ] && rm newid
			    id=0
			    while IFS=$'\\t' read -r col1 col2 col3
			    do
			    echo $id
			    id=$((id + 1))
			    samtools faidx  $FA "$col1":"$col2"-"$col3" |sed "1s/.*/>$id/">>RM.in.fa
			    echo -e $col1":"$col2"-"$col3"\\t"$id >> newid
			    done < refine.bed.in
				RepeatMasker -x -parallel 15 -species human RM.in.fa -e ncbi
				RM2Bed.py RM.in.fa.out
	        else
	        	echo "exist"
	        fi
		fi
		touch check2.in
        '''



rule gene_refine_RM_bed:
	input:
		rules.gene_refine_RM.output
	output:
		"{base_dir}02_index_construction/TE_div/01_refine_data/{line}/check3.in"
	shell:
		'''
		cd "{base_dir}02_index_construction/TE_div/01_refine_data/{wildcards.line}"
		if [ "{wildcards.line}" = "{refname}" ]; then
			touch check3.in
		else
			if [ ! -f "rm.TE" ]; then
			cat newid|tr ":" "\\t"  >allcor.id
			Rscript -e 'library(data.table)
			  rmdf<-fread("RM.in.fa_rm.bed",header=FALSE)
			id=fread("allcor.id",header=FALSE)
			  colnames(id)=c("sam","s_e","chaname")

			if (nrow(rmdf) != 0) {{
			    colnames(rmdf)=c("chaname","s","e","r4","r5","r6","r7","r8","r9","r10")
			    end<-merge(rmdf,id,by="chaname",all.x = TRUE)
			  end$sinit <- sapply(strsplit(as.character(end$s_e), "-"), `[`, 1)
			  end$sinit <- sapply(strsplit(as.character(end$s_e), "-"), function(x) as.integer(x[1]))
			  end$ns=end$s+end$sinit
			  end$ne=end$e+end$sinit
			  end<-end[,c("sam","ns","ne","r4","r5","r6","r7","r8","r9","r10")]
			  fwrite(end, "rm.out", sep = "\\t", col.names = FALSE)
			}}else{{file.create("rm.out")}}
			'
			cat rm.out |awk '$7 ~ /^(Retroposon|LTR|DNA|SINE|LINE)$/' >rm.TE
			fi
		fi
		touch check3.in
        '''



rule combine_TE:
	input:
		rules.gene_refine_RM_bed.output
	output:
		"{base_dir}02_index_construction/TE_div/01_refine_data/{line}/combine.OK"
	shell:
		'''
		cd "{base_dir}02_index_construction/TE_div/01_refine_data/{wildcards.line}"
		
if [ "{wildcards.line}" = "{refname}" ]; then
touch combine.OK
else

		if [ ! -f "RM_TE_fixed.bed" ]; then
		quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
		NAME=$(echo $quename | sed 's/_1$/#1/' | sed 's/_2$/#2/'| sed 's/_0$/#0/')
		Rscript -e '
library(data.table)
data<-fread("rm.TE")
data2<-fread("not_refine.bed")
dup_te_path <- "/data/3/users/jmhan/HPRC2/spli_gfa_chrom/output2/cluster_output/PARA/dup.TE"
data2=data2[data2$V10!=-1]
data2=data2[data2$que_chr!=-1]
data2=data2[,c("que_chr","que_s","que_e","V4","V5","V6","V7","V8","V9","V10")]
args <- commandArgs(trailingOnly = TRUE)
name <- args[1]
data2$que_chr<-paste(name,data2$que_chr,sep="")
data2$anno="REF"
data$anno="SV_TE"
data3 <- if (file.size(dup_te_path) > 0) fread(dup_te_path) else data[0L]
data3[, anno := rep("DUP_TE", .N)]
out=rbind(data,data2,data3,use.names=FALSE)
library(dplyr)
df_fixed <- out %>%
group_by(anno) %>%
mutate(group_max = max(V10)) %>%    # Find the maximum ID per group
ungroup() %>%
mutate(group_idx = match(anno, unique(anno))) %>% 
group_by(group_idx) %>%
mutate(temp_id = first(group_max)) %>%
ungroup()
group_offsets <- out %>%
group_by(anno) %>%
summarise(max_val = max(V10), .groups = "drop") %>%
mutate(offset = lag(cumsum(max_val), default = 0))
df_final <- out %>%
left_join(group_offsets, by = "anno") %>%
mutate(V11 = V10 + offset) %>%
select(-max_val, -offset)
fwrite(df_final, "RM_TE_fixed.bed",sep="\\t",col.names = FALSE)
		'  $NAME"#"
		fi

fi
touch combine.OK

        '''









rule gene_t2t_ref_path:
	input:
		"x"
	output:
		expand("{base_dir}02_index_construction/TE_div/pre_data/spli_chr/RM_TE.{chr}.bed",base_dir=base_dir, chr=allchrom)
	shell:
		'''
		mkdir -p "{base_dir}02_index_construction/TE_div/pre_data/"
		cd "{base_dir}02_index_construction/TE_div/pre_data/"
		cat RM.bed  | awk '$7 ~ /^(Retroposon|LTR|DNA|SINE|LINE)$/' >RM_TE.bed
		Rscript -e '
		library(data.table)
		data <- fread("RM_TE.bed")
		library(dplyr)
		df_fixed <- data %>%
		  group_by(V1) %>%
		  mutate(group_max = max(V10)) %>%    # Find the maximum ID per group
		  ungroup() %>%
		  mutate(group_idx = match(V1, unique(V1))) %>% 
		  group_by(group_idx) %>%
		  mutate(temp_id = first(group_max)) %>%
		  ungroup()
		group_offsets <- data %>%
		  group_by(V1) %>%
		  summarise(max_val = max(V10), .groups = "drop") %>%
		  mutate(offset = lag(cumsum(max_val), default = 0))
		df_final <- data %>%
		  left_join(group_offsets, by = "V1") %>%
		  mutate(V10 = V10 + offset) %>%
		  select(-max_val, -offset)

		fwrite(df_final, "RM_TE_fixed.bed",sep="\\t",col.names = FALSE) '
		## RM_TE_fixed.bed corrects column 10 after chromosome sorting
		bedtools coverage -a RM_TE_fixed.bed  -b {acro_mask} |awk '$14>0' |cut -f10 >del.id
		awk 'NR==FNR {{del[$1]; next}} !($10 in del)' del.id RM_TE_fixed.bed > RM_TE_final.bed
		cat RM_TE_final.bed |cut -f 1-3 >RM_TE_3.bed
        mkdir -p "{base_dir}02_index_construction/TE_div/pre_data/spli_chr"
        cd "{base_dir}02_index_construction/TE_div/pre_data/spli_chr"
        for subchr in {allchrom}; do
        cat ../RM_TE_3.bed| awk -v chr=${{subchr}} '$1 ~ (chr "$")'  > RM_TE.${{subchr}}.bed
        done

        '''

rule chrom_gene_path_TE:
    input:
        rules.gene_t2t_ref_path.output
    output:
        "{base_dir}02_index_construction/TE_div/pre_data/spli_chr/{chr}.path.txt"
    shell:
        '''
        cd {base_dir}/02_index_construction/TE_div/pre_data/spli_chr/
        chrval=$(cat "{candi_dir}01_preproc/chr_pair.lis.END" |grep "{wildcards.chr}$" |cut -f2)
        bedtools intersect -a  RM_TE.{wildcards.chr}.bed -b <(cat "{candi_dir}01_preproc/spli_reg/{wildcards.chr}.posCHM.txt" |awk -v chr=$chrval 'OFS="\\t"{{print chr,$2,$3,$4,$5}}' ) -wa -wb|awk 'OFS="\\t"{{print $1":"$2"-"$3,$4,$5,$6,$7,$8}}' >TE.single.{wildcards.chr}.inter.txt
        Rscript {script_dir}/generate_paths.r TE.single.{wildcards.chr}.inter.txt {wildcards.chr}.path.txt
        '''


rule check_point_TE:
    input:
        expand("{base_dir}02_index_construction/TE_div/pre_data/spli_chr/{chr}.path.txt",base_dir=base_dir, chr=allchrom)
    output:
        f"{base_dir}/02_index_construction/TE_div/pre_data/spli_chr/path.alldfe.bed"
    shell:
        '''
        cd {base_dir}/02_index_construction/TE_div/pre_data/spli_chr/
        touch path.alldfe.bed
        '''



rule process_line1_TE:  ##yes
    input:
        rules.check_point_TE.output
    output:
        "{base_dir}02_index_construction/TE_div/pre_data/gene_path/{line}.pass"
    shell:
        """
        mkdir -p {base_dir}/02_index_construction/TE_div/pre_data/gene_path/
        cd {base_dir}/02_index_construction/TE_div/pre_data/gene_path/
        quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
        input_file="{candi_dir}/01_preproc/conti_path/${{quename}}_REFcor.pos"
        tail -n +2 "$input_file" | cut -f 11 |less -S |tr "@" "\\t" |awk '{{print $1"#"$2"#"$3}}' >{wildcards.line}.lef.tem
        tail -n +2 "$input_file" | cut -f 9,10,12 > {wildcards.line}.rig.tem
        paste {wildcards.line}.lef.tem {wildcards.line}.rig.tem >{wildcards.line}.tem
        for subchr in {allchrom}; do
        bedtools intersect -a ../spli_chr/RM_TE.${{subchr}}.bed -b {wildcards.line}.tem -wa -wb  |cut -f 1-3,7>${{quename}}_${{subchr}}can_sd.in
        done
        touch {wildcards.line}.pass
        """



rule process_line2_TE:  ##yes
    input:
         expand("{base_dir}02_index_construction/TE_div/pre_data/gene_path/{line}.pass",base_dir=base_dir, chr=allchrom,line=lines)
    output:
        "{base_dir}02_index_construction/TE_div/pre_data/gene_path/AL.OK"
    shell:
        """
        cd {base_dir}02_index_construction/TE_div/pre_data/gene_path/
        touch AL.OK
        """



rule process_line_TE:  ##yes
    input:
        rules.process_line2_TE.output
    output:
        "{base_dir}02_index_construction/TE_div/pre_data/gene_path/output/spli.{line}_spli.OK"
    shell:
        """
        quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
        for subchr in {allchrom}; do
        if [ -f {base_dir}02_index_construction/TE_div/pre_data/gene_path/output/{wildcards.line}_${{subchr}}can_sd.cor.higncon ]; then
            echo "File exists, skipping..."
        else
        python {script_dir}/iterate_reference_paths.py --S ${{quename}} --c ${{subchr}} --l {base_dir}/02_index_construction/TE_div/pre_data/gene_path/ --p /data/3/users/jmhan/HPRC2/graph_anchor/ --i {base_dir}02_index_construction/TE_div/pre_data/spli_chr/${{subchr}}.path.txt --o  {base_dir}02_index_construction/TE_div/pre_data/gene_path/output/{wildcards.line}_${{subchr}}can_sd.cor.higncon
		fi
		done
		mkdir -p "{base_dir}02_index_construction/TE_div/pre_data/gene_path/output/"
		cd "{base_dir}02_index_construction/TE_div/pre_data/gene_path/output/"
        touch spli.{wildcards.line}_spli.OK

        """




rule gene_seq_TEpos:
	input:
		f"{base_dir}02_index_construction/pre_data/RM.bed",
		f"{base_dir}02_index_construction/bub/split.OK",
		f"{base_dir}01_preproc/gene_prep.OK",
		f"{base_dir}01_preproc/spli_reg/gene_reg_split.OK",
		f"{base_dir}01_preproc/gene_db.OK"
	output:
		"{base_dir}/02_index_construction/TE_div/{chr}/DEL.in"
	shell:
		'''
		mkdir -p "{base_dir}02_index_construction/TE_div/{wildcards.chr}"
		cd "{base_dir}02_index_construction/TE_div/{wildcards.chr}"
		python {script_dir}/index_construction/scripts/te_div/graph_TE_addDEL_panTE.py --CHR {wildcards.chr} --r {ref_fa} --w {base_dir}01_preproc/ --p 20
		cat *ALIGN.csv |grep "@" |grep -v "DEL" >seq.in
		cat *ALIGN.csv |grep "@" |grep "DEL" >DEL.in ##Python output was reversed
		

		'''


rule gene_seq:
	input:
		f"{base_dir}01_preproc/gene_db.OK",
		"{base_dir}02_index_construction/TE_div/{chr}/DEL.in"
	output:
		"{base_dir}02_index_construction/TE_div/{chr}/output_n.fasta",
		"{base_dir}02_index_construction/TE_div/{chr}/SPLI.OK"
	shell:
		'''
		cd "{base_dir}02_index_construction/TE_div/{wildcards.chr}"
		python {script_dir}/index_construction/scripts/te_div/gene_seq.py
		cat output.fasta| sed "s/seq/\\n/g" >output_n.fasta
		samtools faidx output_n.fasta
		for i in {{1..100}};do
			file="output_${{i}}.fasta"
		    if [ -f "$file" ]; then
		    cat output_${{i}}.fasta| sed "s/seq/\\n/g" >output_${{i}}_n.fasta
			samtools faidx output_${{i}}_n.fasta
			fi
		done
		touch SPLI.OK
		'''





rule run_RM_TE:
	input:
		rules.gene_seq.output
	output:
		"{base_dir}02_index_construction/TE_div/{chr}/RM.OK"
	shell:
		'''
		cd "{base_dir}02_index_construction/TE_div/{wildcards.chr}"
		for i in {{1..100}};do
			file="output_${{i}}.fasta"
			if [ -f "$file" ]; then
			RepeatMasker -x -parallel 50 -species human output_${{i}}_n.fasta -e ncbi
			RM2Bed.py output_${{i}}_n.fasta.out
			fi
		done
		touch RM.OK

		

		'''




# rule run_RM_TE2:
# 	input:
# 		f"{base_dir}01_preproc/gene_db.OK",
# 		f"{base_dir}01_preproc/chr_pair.lis.END",
# 		"{base_dir}/02_index_construction/TE_div/{chr}/DEL.in"
# 	output:
# 		"{base_dir}02_index_construction/TE_div/{chr}/cor.OK"
# 	shell:
# 		'''
# 		chrval=$(cat "{base_dir}01_preproc/chr_pair.lis.END" |grep "{wildcards.chr}$" |cut -f2)  
# 		cd "{base_dir}02_index_construction/TE_div/{wildcards.chr}"
# 		if [ "{regpara}" = "local" ]; then
# 			cat "{base_dir}02_index_construction/pre_data/RM.bed" | awk 'OFS="\\t"{{gsub(/[:,-]/,"\\t",$1); print}}' |awk 'OFS="\\t"{{print $1,$4+$2,$5+$2,$6,$7,$8,$9,$10,$11,$12}}' >reg.fa_rm.bed.END
# 		else
# 			cat "{base_dir}02_index_construction/pre_data/RM.bed" |awk -v chr=$chrval '$1==chr' >{wildcards.chr}.RM
# 			cat {wildcards.chr}.RM |awk 'OFS="\\t"{{print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10}}' >reg.fa_rm.bed.END
# 		fi
# 		cat reg.fa_rm.bed.END | grep -v "Low_complexity" |grep -v "Satellite" |grep -v "Simple_repeat" |grep -v "Unknown" >ref.rm
# 		cat output_n.fasta |grep ">" >seg.temid
# 		python {script_dir}/index_construction/scripts/te_div/inte_seq.py --chr {wildcards.chr} --db {base_dir}01_preproc/seg_db
# 		cat reg.fa_rm.out |grep -v "Low_complexity" |grep -v "Satellite" |grep -v "Simple_repeat" |grep -v "Unknown" >reg.end.out
		
# 		cat *fa_rm.alseq >reg.end.alSDR ###All SDRs

# 		less -S reg.end.alSDR   |cut -f 1-3 |sort |uniq >ref.anchor
# 		less -S reg.end.alSDR   |cut -f 1-4 |sort |uniq >ref.anchor.sam
# 		cat DEL.in   |tr "@" "\\t" |awk -v chr={wildcards.chr} 'OFS="\\t"{{print chr,$8,$9,$2}}'  |sed "s/\.0//g"  >DEL.in.sam
# 		cat DEL.in.sam |cut -f 1-3 >DEL.in
# 		bedtools intersect -b DEL.in.sam -a reg.fa_rm.bed.END -wa -wb  |grep -v "Low_complexity" |grep -v "Satellite" |grep -v "Simple_repeat" |grep -v "Unknown" >ref.anchor.rm.del  || true
# 		bedtools intersect -b ref.anchor -a reg.fa_rm.bed.END -wa -wb -f 0.2  |grep -v "Low_complexity" |grep -v "Satellite" |grep -v "Simple_repeat" |grep -v "Unknown" >ref.anchor.rm || true
# 		cat DEL.in ref.anchor |sort |uniq >ref.anchoral || true
# 		bedtools intersect -b ref.anchoral -a reg.fa_rm.bed.END -wa -wb -f 0.2  |grep -v "Low_complexity" |grep -v "Satellite" |grep -v "Simple_repeat" |grep -v "Unknown" >ref.anchoral.rm || true
# 		cat DEL.in.sam ref.anchor.sam >ref.anchor.samal || true
# 		touch cor.OK
# 		'''





# rule gene_seq_dot_TE:
# 	input:
# 		rules.gene_seq_TEpos.output
# 	output:
# 		"{base_dir}/02_index_construction/TE_div/{chrom}/win.al.rm"
# 	shell:
# 		'''
# 		cd "{base_dir}02_index_construction/TE_div/{wildcards.chrom}"
# 		cat "{base_dir}01_preproc/cor_window.bed" |awk -v chr={wildcards.chrom} '$1==chr' >cor_window.bed
# 		cat > temp_script.R << 'EOF'
# 		library(data.table)
# 		library(parallel)
# 		data<-fread("reg.end.out")
# 		data1=fread("ref.anchor.samal")
# 		samlis=unique(data$V4)
# 		samlisdf=as.data.frame(samlis)
# 		fwrite(samlisdf,"sam.list",sep="\\t",col.names=FALSE)
# 		process_sample <- function(sam) {{
# 		data<-fread("reg.end.out")
# 		data1=fread("ref.anchor.samal")
# 		print(sam)
# 		samdf=data[data$V4==sam] ###Query repeat composition in SDRs
# 		samdf1=data1[data1$V4==sam] ###SDR coordinates
# 		fwrite(samdf,paste(sam,".out",sep=""),sep="\\t",col.names=FALSE)
# 		fwrite(samdf1,paste(sam,".outpos",sep=""),sep="\\t",col.names=FALSE)
# 		common=paste("bedtools intersect -a cor_window.bed  -b ",sam,".out"," -wa -wb >",sam,".win.out",sep="")
# 		system(common)
# 		common=paste("bedtools intersect -a cor_window.bed  -b ",sam,".outpos"," -wa -wb >",sam,".win.outpos",sep="")
# 		system(common)
# 		common=paste("bedtools subtract -a cor_window.bed  -b ",sam,".outpos"," -A >",sam,".win.nointer.outpos",sep="")
# 		system(common)
# 		common=paste("python {script_dir}/index_construction/scripts/te_div/mergeSDR.py --sam ",sam,sep="")
# 		system(common)
# 		common=paste("bedtools intersect -a ",sam,".win.txt  -b ",sam,".out"," -wa -wb >",sam,".win.outn",sep="")
# 		system(common)
# 		common=paste("bedtools intersect -a ",sam,".win.txt  -b ",sam,".outpos"," -wa -wb >",sam,".win.outposn",sep="")
# 		system(common)
# 		return(paste("Completed:", sam))
# 		}}
# 		results <- mclapply(samlis, process_sample, mc.cores = 30)		
# EOF
# 		Rscript temp_script.R
# 		bedtools intersect -a <(cat *win.txt cor_window.bed |sort |uniq) -b ref.rm -wa -wb |grep -v "Low_complexity" |grep -v "Satellite" |grep -v "Simple_repeat" |grep -v "Unknown" >win.al.rm 

# 		'''




# rule gene_seq_TE_final:
# 	input:
# 		rules.gene_seq_dot_TE.output
# 	output:
# 		"{base_dir}/02_index_construction/TE_div/{chrom}/TEEND"
# 	shell:
# 		'''
# 		cd "{base_dir}02_index_construction/TE_div/{wildcards.chrom}"
# 		python {script_dir}/index_construction/scripts/te_div/inte_allsam.py --chr {wildcards.chrom} --p 20
# 		python {script_dir}/index_construction/scripts/te_div/inte_sam2.py   --chr {wildcards.chrom}
# 		cat TEal.txt |tail -n +2 |cut -f 1-3 >TE.head
# 		Rscript {script_dir}/index_construction/scripts/te_div/filt_dot_cal.r	{base_dir}01_preproc/conti_path/allsampos	
# 		'''

# rule inte_clear_TE:
# 	input:
# 		expand("{base_dir}/02_index_construction/TE_div/{chrom}/TEEND",base_dir=base_dir,chrom=allchrom)
# 	output:
# 		en="{base_dir}/02_index_construction/TE_div/TEEND",
# 		log="{base_dir}/02_index_construction/TE_div/TE_gene.OK",
# 	shell:
# 		'''
# 		cat {base_dir}/02_index_construction/TE_div/*/TEEND >{output.en}
# 		cd "{base_dir}/02_index_construction/TE_div/"
# 		find . -maxdepth 1 -type f ! -name 'TEEND' -delete
# 		find . -maxdepth 1 -type d ! -name '.' -exec rm -rf {{}} +
# 		touch {output.log}

# 		'''


