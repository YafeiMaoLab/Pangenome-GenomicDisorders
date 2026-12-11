import json
candi_dir=config['candi_dir'] ###之前complex region decomposition对应的结果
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
VCF="/data/3/users/jmhan/HPRC2/hprc-v2.0-mc-chm13.wave.vcf.gz.tmp"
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
allchrom.remove("chrM")


rule all:
	input:
		expand("{base_dir}02_index_construction/TE_div/01_refine_data/{line}/{line}.sim.iter.END",base_dir=base_dir,line=lines),
        f"{base_dir}02_index_construction/TE_div/04_feature/nonref.ref.reg.corID",
        # expand("{base_dir}02_index_construction/TE_div/01_refine_data/{line}/gene_pair.OK",base_dir=base_dir,line=lines)
    



rule pro_sim:
    input:
        "{base_dir}02_index_construction/TE_div/2_PATH_SPLIT/3_PAIR_PATH/output/{line}.path.OK"
    output:
        "{base_dir}02_index_construction/TE_div/01_refine_data/{line}/{line}.sim.iter.END"
    shell:
        '''
        cd "{base_dir}/02_index_construction/TE_div/01_refine_data/{wildcards.line}"
        cat {base_dir}02_index_construction/TE_div/2_PATH_SPLIT/3_PAIR_PATH/output/{wildcards.line}_chr*higncon |awk '$1!=0'>{wildcards.line}.sim.bed.tem
        cat {wildcards.line}.sim.bed.tem |grep -v "UNKNOW"  |awk 'OFS="\\t"{{print $6,$2,$3,$1,$4,$5,$7,$8}}' >tem
        quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
        NAME=$(echo $quename | sed 's/_1$/#1#/' | sed 's/_2$/#2#/'| sed 's/_0$/#0#/')
        cat tem |cut -f 1-6 |sed 's/\\.0//g' |awk -v name=$NAME 'OFS="\\t"{{print name$1,$2,$3,$4,$5,$6}}' >lef
        cat tem |cut -f 7-8 >rig
        paste lef rig >{wildcards.line}.sim.iter.END
        # touch test.OK

        '''


rule gene_ref_cor_ID:
    input:
        expand("{base_dir}02_index_construction/TE_div/01_refine_data/{line}/{line}.sim.iter.END",base_dir=base_dir,line=lines),
    output:
        "{base_dir}02_index_construction/TE_div/04_feature/nonref.ref.reg.corID"
    shell:
        '''
        mkdir -p {base_dir}02_index_construction/TE_div/04_feature/
        cd {base_dir}02_index_construction/TE_div/04_feature/
        quenamex={refname} 
        # quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep $quenamex |cut -f2)
        # NAME=$(echo $quename | sed 's/_1$/#1#/' | sed 's/_2$/#2#/'| sed 's/_0$/#0#/')
        cat {base_dir}/02_index_construction/TE_div/01_refine_data/${{quenamex}}/${{quenamex}}.sim.iter.END |cut -f 1-4  |sed 's/\\.0//g' |awk 'OFS="\\t"{{print $1,$2,$3,$4}}' >nonref.ref.reg
        bedtools intersect -a nonref.ref.reg -b ../pre_data/RM_TE_final.bed -wa -wb >nonref.ref.reg.corID

        '''



rule process_sample:
    input:
        "{base_dir}02_index_construction/TE_div/01_refine_data/{line}/{line}.sim.iter.END",
        f"{base_dir}02_index_construction/TE_div/04_feature/nonref.ref.reg.corID"
    output:
        "{base_dir}02_index_construction/TE_div/01_refine_data/{line}/gene_pair.OK"
    shell:
        '''
        quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
        NAME=$(echo $quename | sed 's/_1$/#1/' | sed 's/_2$/#2/'| sed 's/_0$/#0/')
        cd "{base_dir}/02_index_construction/TE_div/01_refine_data/{wildcards.line}"
        if [ "{wildcards.line}" = "{refname}" ]; then
        touch gene_pair.OK
        else

cat {wildcards.line}.sim.iter.END |awk '$7>0.95' >high_sim.TE.pos
bedtools intersect -a <(cat RM_TE_fixed.bed|grep -v "REF") -b high_sim.TE.pos -wa -wb >other.cor.reg
Rscript -e '
library(data.table)
library(dplyr)
data<-fread("RM_TE_fixed.bed")
othercor<-fread("other.cor.reg")
args <- commandArgs(trailingOnly = TRUE)
name <- args[1]
# name="HG01123#2#"
result <- data[startsWith(as.character(data$V1), name), ]
## ref
REF=result[result$V11=="REF"]
data2<-fread("not_refine.bed")
data2=data2[data2$V10!=-1]
data2=data2[data2$que_chr!=-1]
data2=data2[,c("que_s","que_e","V10","id","score")]
colnames(data2)<-c("V2","V3","V10","id","score")
REF=merge(REF,data2,by=c("V2","V3","V10"))
REF=REF[REF$score>=0.95]
datareg<-fread("/home/jmhan/project/APG/github/06_Pan-TE_RUN/run/HPRC1/run/02_index_construction/TE_div/04_feature/nonref.ref.reg.corID")
REFdata<-fread("~/project/APG/github/06_Pan-TE_RUN/run/HPRC1/run/02_index_construction/TE_div/pre_data/RM_TE_final.bed")
process=REFdata[!(REFdata$V10 %in% REF$V10)]
candi_anchor=othercor[othercor$V16 %in% datareg$V4]$V16
dataregx=datareg[datareg$V4 %in% candi_anchor]
datareg=datareg[datareg$V14 %in% dataregx$V14]
datareg=datareg[!(datareg$V14 %in% REF$V10)]
results_list <- list()
unique_ids <- unique(datareg$V14)
# for(ID in unique_ids){{
#     print(ID)
#     A <- distinct(datareg[datareg$V14 == ID, 5:14])
#     coranchor <- datareg$V4[datareg$V14 == ID]
#     B <- distinct(othercor[othercor$V16 %in% coranchor, 1:10])
#     check_id_count <- length(unique(A$V14)) == length(unique(B$V10))
#     val_A <- unique(A$V11)
#     val_B <- unique(B$V7)
#     check_val_match <- (length(val_A) == length(val_B)) && all(sort(val_A) == sort(val_B))
#     if(check_id_count && check_val_match){{
#         check <- 1
#     }} else {{
#         check <- 0
#     }}
#     results_list[[as.character(ID)]] <- check
# }}
# 1. 预处理 B：将 othercor 按照 V16 分组，统计我们需要对比的特征
# 我们先找出 othercor 中每个 anchor 对应的特征
b_summary <- othercor %>%
  select(V1, V2, V3, V4, V5, V6, V7, V8, V9, V10, V16) %>%
  distinct() %>%
  group_by(V16) %>%
  summarise(
    b_v10_vals = list(unique(V10)),
    b_v7_vals  = list(unique(V7)),
    .groups = "drop"
  )

# 2. 预处理 A 并合并 B：
# 按照 V14 分组，一次性把每个 ID 对应的所有 anchor 拿去和 B 比对
final_results <- datareg %>%
  select(V4, V11, V14) %>%
  distinct() %>%
  left_join(b_summary, by = c("V4" = "V16")) %>%
  group_by(V14) %>%
  summarise(
    # A 的特征
    a_v14_count = n_distinct(V14),
    val_A = list(unique(V11)),
    
    # B 的特征汇总（跨越该 ID 下的所有 anchor）
    all_b_v10 = list(unique(unlist(b_v10_vals))),
    all_b_v7  = list(unique(unlist(b_v7_vals))),
    
    .groups = "drop"
  ) %>%
  mutate(
    # 执行逻辑判断
    check_id_count = (a_v14_count == sapply(all_b_v10, length)),
    check_val_match = mapply(function(a, b) {{
      (length(a) == length(b)) && all(sort(a) == sort(b))
    }}, val_A, all_b_v7),
    
    check = check_id_count & check_val_match
  )

# 3. 转回你想要的 list 格式（如果需要）
results_list <- setNames(as.list(final_results$check), final_results$V14)
vals <- unique(REF$V10)
# 创建一个长度相同、全是 1 的向量，并命名
results_list2 <- setNames(rep(TRUE, length(vals)), vals)
vals <- unique(REF$V10)

otherID <- setdiff(REFdata$V10, c(unique(datareg$V14), unique(REF$V10)))
results_list3 <- setNames(rep(FALSE, length(otherID)), otherID)

# 1. 将所有结果合并成一个大的命名向量
# 注意：unlist 确保所有 list 都变成统一的向量格式
combined_vec <- c(
    unlist(results_list), 
    results_list2, 
    results_list3
)

# 2. 转换为数据框
final_df <- data.frame(
    ID = names(combined_vec),
    Check = as.logical(combined_vec), # 统一转为逻辑值
    stringsAsFactors = FALSE
)
fwrite(final_df,"anno.out",sep="\\t")' $NAME"#"
touch gene_pair.OK
fi
      '''



# rule gene_path_iter:
#     input:
#         rules.gene_cor_path.output
#     output:
#         "{base_dir}02_index_construction/TE_div/01_refine_data/{line}/{line}.path"
#     shell:
#         '''
#         mkdir -p cd "{base_dir}/02_index_construction/TE_div/01_refine_data/{wildcards.line}"
#         cd "{base_dir}/02_index_construction/TE_div/01_refine_data/{wildcards.line}"
#         if [ "{wildcards.line}" = "{refname}" ]; then
#         touch {wildcards.line}.path
#         else
#         [ -f {wildcards.line}.path ] && rm {wildcards.line}.path
#         BASE_DIR="/data/3/users/jmhan/HPRC2/graph_anchor"
#         quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
#         awk '{{print $4}}' {wildcards.line}.iter_sd.in| sort | uniq | while read -r ID; do
#             BED_FILE="${{BASE_DIR}}/${{quename}}_${{ID}}.bed"
#             if [[ -f "$BED_FILE" ]]; then
#                 echo "Processing ID: $ID"
#                 grep "$ID" {wildcards.line}.iter_sd.in  >in
#                 sam=$(head -n 1 in |cut -f1)
#                 cat $BED_FILE | cut -f 5-  |awk -v sam=$sam 'OFS="\\t"{{print sam,$0}}' >compare
#                 bedtools intersect -a in -b compare -wa -wb >> {wildcards.line}.path
#                 echo "Saved ${{ID}}_intersect"
#             else
#                 echo "Warning: File $BED_FILE not found."
#             fi

#         done
#         fi
#         '''



# rule genge_cor: ##yes
#     input:
#         expand("{base_dir}02_index_construction/TE_div/01_refine_data/{line}/{line}.path", line=lines,base_dir=base_dir)
#     output:
#         "{base_dir}02_index_construction/TE_div/01_refine_data/cor.pos.END"
#     shell:
#         '''
#         cd {base_dir}02_index_construction/TE_div/01_refine_data/
#         cat {candi_dir}/01_preproc/conti_path/*REFcor.list >cor.pos
#         cat cor.pos |tr "@" "\\t" |cut -f3 >lef.tem
#         cat cor.pos |cut -f2 >rig.tem
#         paste lef.tem rig.tem >cor.pos.END
#         '''

# rule path_to_json:
#     input:
#         path_file = rules.gene_path_iter.output,
#         cor_file=rules.genge_cor.output
#     output:
#         json_file = "{base_dir}02_index_construction/TE_div/01_refine_data/{line}/{line}.json"
#     threads: 1
#     run:
#         path_file_path = str(input.path_file)
#         if not os.path.exists(path_file_path) or os.path.getsize(path_file_path) == 0:
#             print(f"✅ 文件为空，跳过处理：{path_file_path}")
#             empty_dict = {}
#             with open(output.json_file, 'w', encoding='utf-8') as f:
#                 json.dump(empty_dict, f, indent=4, ensure_ascii=False)
#             return  # 直接结束，不执行后面代码
#         df = pd.read_csv(str(input.path_file), sep='\t', header=None)
#         cor_ID = pd.read_csv(str(input.cor_file), sep='\t', header=None)
#         cor_dict = dict(zip(cor_ID[1], cor_ID[0]))
#         if df.empty:
#             result_dict = {}
#         else:
#             df['chrom'] = df[3].map(cor_dict).fillna(df[3])
#             df['ID'] =df['chrom'].astype(str) + '@' + df[0].astype(str) + '@' + df[1].astype(str) + '@' + df[2].astype(str)
#             result_dict = df.groupby('ID')[8].apply(list).to_dict()
#         with open(output.json_file, 'w', encoding='utf-8') as f:
#             json.dump(result_dict, f, indent=4, ensure_ascii=False)



# rule merge_pair: ##yes
#     input:
#         expand("{base_dir}02_index_construction/TE_div/01_refine_data/{line}/{line}.json", line=lines,base_dir=base_dir)
#     output:
#         f"{base_dir}02_index_construction/TE_div/2_PATH_SPLIT/PATH.SPLI.OK"
#     shell:
#         '''
#         mkdir -p {base_dir}02_index_construction/TE_div/2_PATH_SPLIT/
#         cd {base_dir}02_index_construction/TE_div/2_PATH_SPLIT/
#         cat {candi_dir}/01_preproc/conti_path/*REFcor.list >cor.pos
#         cat cor.pos |tr "@" "\t" |cut -f3 >lef.tem
#         cat cor.pos |cut -f2 >rig.tem
#         paste lef.tem rig.tem >cor.pos.END
#         #python /home/jmhan/project/APG/github/06_Pan-TE_RUN/run/HPRC1/scripts/dup_simi_json.py --input_pattern {base_dir}/02_index_construction/TE_div/01_refine_data/ --num_workers 25 ##之后这个记得取消注释 20260508
#         cd {base_dir}02_index_construction/TE_div/2_PATH_SPLIT/
        
#         for subchr in {allchrom}; do
#         [ -f ${{subchr}}.filtered.path ] && rm ${{subchr}}.filtered.path
#         cat {base_dir}/02_index_construction/TE_div/01_refine_data/*/*.${{subchr}}.filtered.path |grep -v "fromchr" >${{subchr}}.filtered.path
#         done
#         touch PATH.SPLI.OK
#         '''


# rule gene_cor_id: ##每个其他样本的区域找到所有样本的对应关系
#     input:
#         rules.merge_pair.output
#     output:
#         "{base_dir}02_index_construction/TE_div/2_PATH_SPLIT/CHR_spli.OK"
#     shell:
#         """
#         cd {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/
#         mkdir -p tem
#         cat {candi_dir}/01_preproc/conti_path/*_REFcor.pos  |grep -v "REFSAM" >al.POS
#         python /home/jmhan/project/APG/github/05_Pan-SD_RUN/Pan_SD//nonref_SD/scripts/check_corID.py --path_a_dir {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/ --file_b al.POS
#         touch CHR_spli.OK
#         """




# # rule process_line_iter_n:  ##yes
# #     input:
# #        "{base_dir}02_index_construction/TE_div/2_PATH_SPLIT/CHR_spli.OK" #rules.gene_cor_id.output 之后改一下20260410
# #     output:
# #         "{base_dir}02_index_construction/TE_div/3_PAIR_PATH/output/{line}.path.OK" ##{line}_{chr}can_sd.cor.higncon
# #     shell:
# #         """
# #         mkdir -p {base_dir}02_index_construction/TE_div/3_PAIR_PATH
# #         cd {base_dir}02_index_construction/TE_div/3_PAIR_PATH
# #         quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
# #         for subchr in {allchrom}; do
# #         python /home/jmhan/project/APG/github/06_Pan-TE_RUN/run/HPRC1/scripts/iter_path.py --S ${{quename}} --c ${{subchr}} --l {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/final_results/ --p /data/3/users/jmhan/HPRC2/graph_anchor/  --i {base_dir}02_index_construction/TE_div/2_PATH_SPLIT/${{subchr}}.filtered.path  --o {base_dir}02_index_construction/TE_div/3_PAIR_PATH/output/{wildcards.line}_${{subchr}}can_sd.cor.higncon
# #         done
# #         mkdir -p {base_dir}02_index_construction/TE_div/3_PAIR_PATH/output/
# #         cd {base_dir}/02_index_construction/TE_div/3_PAIR_PATH/output/
# #         touch {wildcards.line}.path.OK
# #         """

# rule para_Index_dup:  ##yes
#     input:
#         "{base_dir}02_index_construction/TE_div/2_PATH_SPLIT/CHR_spli.OK", #rules.gene_cor_id.output 之后改一下20260410
#     output:
#         "{base_dir}02_index_construction/TE_div/2_PATH_SPLIT/index.OK" ##{line}_{chr}can_sd.cor.higncon
#     shell:
#         """
#         cd {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/
#         python /home/jmhan/project/APG/github/05_Pan-SD_RUN/Pan_SD/nonref_SD/scripts/construct_index.py --num_workers 25
#         touch index.OK
#         """



# rule process_line_iter_n:  ##yes
#     input:
#         rules.para_Index_dup.output
#     output:
#         "{base_dir}02_index_construction/TE_div/2_PATH_SPLIT/output/{line}.filtercsv.OK" ##{line}_{chr}can_sd.cor.higncon
#     shell:
#         """
#         mkdir -p {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/
#         cd {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/
#         quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
#         for subchr in {allchrom}; do
#         python /home/jmhan/project/APG/github/05_Pan-SD_RUN/Pan_SD/nonref_SD/scripts/check_inter.py --S ${{quename}} --c ${{subchr}} --l  {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/final_results/  --p /data/3/users/jmhan/HPRC2/graph_anchor/ --i {base_dir}02_index_construction/TE_div/2_PATH_SPLIT/${{subchr}}.filtered.path
#         done
#         mkdir -p {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/output
#         cd {base_dir}02_index_construction/TE_div/2_PATH_SPLIT/output
#         touch {wildcards.line}.filtercsv.OK
#         """



# rule gene_path_TE:  ##yes
#     input:
#         "{base_dir}02_index_construction/TE_div/2_PATH_SPLIT/output/{line}.filtercsv.OK"
#     output:
#         "{base_dir}02_index_construction/TE_div/2_PATH_SPLIT/3_PAIR_PATH/output/{line}.path.OK" ##{line}_{chr}can_sd.cor.higncon
#     shell:
#         """
#         mkdir -p {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/3_PAIR_PATH
#         cd {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/3_PAIR_PATH
#         quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
#         for subchr in {allchrom}; do
#         if [ -f {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/output/{wildcards.line}_${{subchr}}can_sd.cor.higncon ]; then
#             echo "File exists, skipping..."
#         else
#         python /home/jmhan/project/APG/github/05_Pan-SD_RUN/Pan_SD/nonref_SD/scripts/iter_path_index.py --S ${{quename}} --c ${{subchr}} --l {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/final_results/ --p /data/3/users/jmhan/HPRC2/graph_anchor/ --i {base_dir}02_index_construction/TE_div/2_PATH_SPLIT/${{subchr}}.filtered.path --o {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/3_PAIR_PATH/output/{wildcards.line}_${{subchr}}can_sd.cor.higncon  
#         fi
#         done
#         mkdir -p {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/3_PAIR_PATH/output
#         cd {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/3_PAIR_PATH/output
#         touch {wildcards.line}.path.OK
#         """
