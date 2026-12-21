import json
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
allchrom.remove("chrM")


rule all:
    input:
        expand("{base_dir}02_index_construction/TE_div/01_refine_data/{line}/gene_pair.OK",base_dir=base_dir,line=lines)







rule process_sample:
    input:
        "{base_dir}02_index_construction/TE_div/01_refine_data/{line}/{line}.sim.iter.END",
        f"{base_dir}02_index_construction/TE_div/04_feature/nonref.ref.reg.corID"
    output:
        "{base_dir}02_index_construction/TE_div/01_refine_data/{line}/gene_pair.OK"
    threads: 1
    shell:
        '''
        quename=$(cat {candi_dir}01_preproc/cor_name.bed |grep {wildcards.line} |cut -f2)
        NAME=$(echo $quename | sed 's/_1$/#1/' | sed 's/_2$/#2/'| sed 's/_0$/#0/')
        cd "{base_dir}/02_index_construction/TE_div/01_refine_data/{wildcards.line}"
        cat {candi_dir}/01_preproc/conti_path/${{quename}}_REFcor.pos |cut -f 9,10,11 |tr "@" "\\t" |awk 'OFS="\\t"{{print $3"#"$4"#"$5,$1,$2}}' |grep -v "REF"  >{wildcards.line}.ref.high.corres
        bedtools coverage -b {wildcards.line}.ref.high.corres -a  "{base_dir}/02_index_construction/TE_div/pre_data/RM_TE_final.bed" |awk '$14==0' |cut -f 10 >no_cov.ID
        if [ "{wildcards.line}" = "{refname}" ]; then
        touch gene_pair.OK
        else
R_DATATABLE_NUM_THREADS={threads} Rscript /home/jmhan/project/APG/github/06_Pan-TE_RUN/SMK/feature_1.r $NAME"#" {wildcards.line}  "{base_dir}/02_index_construction/TE_div/pre_data/RM_TE_final.bed"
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
#             print(f"Skipping empty file: {path_file_path}")
#             empty_dict = {}
#             with open(output.json_file, 'w', encoding='utf-8') as f:
#                 json.dump(empty_dict, f, indent=4, ensure_ascii=False)
#             return  # Exit immediately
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
#         #python /home/jmhan/project/APG/github/06_Pan-TE_RUN/run/HPRC1/scripts/dup_simi_json.py --input_pattern {base_dir}/02_index_construction/TE_div/01_refine_data/ --num_workers 25 ##Uncomment later (20260508)
#         cd {base_dir}02_index_construction/TE_div/2_PATH_SPLIT/
        
#         for subchr in {allchrom}; do
#         [ -f ${{subchr}}.filtered.path ] && rm ${{subchr}}.filtered.path
#         cat {base_dir}/02_index_construction/TE_div/01_refine_data/*/*.${{subchr}}.filtered.path |grep -v "fromchr" >${{subchr}}.filtered.path
#         done
#         touch PATH.SPLI.OK
#         '''


# rule gene_cor_id: ##Map each other sample region across all samples
#     input:
#         rules.merge_pair.output
#     output:
#         "{base_dir}02_index_construction/TE_div/2_PATH_SPLIT/CHR_spli.OK"
#     shell:
#         """
#         cd {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/
#         mkdir -p tem
#         cat {candi_dir}/01_preproc/conti_path/*_REFcor.pos  |grep -v "REFSAM" >al.POS
#         python {script_dir}/check_corID.py --path_a_dir {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/ --file_b al.POS
#         touch CHR_spli.OK
#         """




# # rule process_line_iter_n:  ##yes
# #     input:
# #        "{base_dir}02_index_construction/TE_div/2_PATH_SPLIT/CHR_spli.OK" #rules.gene_cor_id.output needs updating (20260410)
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
#         "{base_dir}02_index_construction/TE_div/2_PATH_SPLIT/CHR_spli.OK", #rules.gene_cor_id.output needs updating (20260410)
#     output:
#         "{base_dir}02_index_construction/TE_div/2_PATH_SPLIT/index.OK" ##{line}_{chr}can_sd.cor.higncon
#     shell:
#         """
#         cd {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/
#         python {script_dir}/construct_index.py --num_workers 25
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
#         python {script_dir}/check_inter.py --S ${{quename}} --c ${{subchr}} --l  {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/final_results/  --p /data/3/users/jmhan/HPRC2/graph_anchor/ --i {base_dir}02_index_construction/TE_div/2_PATH_SPLIT/${{subchr}}.filtered.path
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
#         python {script_dir}/iter_path_index.py --S ${{quename}} --c ${{subchr}} --l {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/final_results/ --p /data/3/users/jmhan/HPRC2/graph_anchor/ --i {base_dir}02_index_construction/TE_div/2_PATH_SPLIT/${{subchr}}.filtered.path --o {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/3_PAIR_PATH/output/{wildcards.line}_${{subchr}}can_sd.cor.higncon  
#         fi
#         done
#         mkdir -p {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/3_PAIR_PATH/output
#         cd {base_dir}/02_index_construction/TE_div/2_PATH_SPLIT/3_PAIR_PATH/output
#         touch {wildcards.line}.path.OK
#         """
