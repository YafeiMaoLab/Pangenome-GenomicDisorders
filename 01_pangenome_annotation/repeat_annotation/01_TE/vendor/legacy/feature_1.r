library(data.table)
library(dplyr)
options(scipen = 999)
args <- commandArgs(trailingOnly = TRUE)
name <- args[1] #name="HG00597#2#"
SAM <- args[2] #HG00597_mat
REF <- args[3] #"~/project/APG/github/06_Pan-TE_RUN/run/HPRC1/run/02_index_construction/TE_div/pre_data/RM_TE_final.bed"


REFdata_init<-fread(REF)
sim_init  <- fread(paste(SAM,".alsim.TE.END",sep=""), fill = TRUE)  ##"HG00097_hap1.alsim.TE.END"
sim <- na.omit(sim_init)

colnames(sim)<-c("id","que_s","que_e","ref_s","ref_e","que_chr","sim","anno","sam")
sim <- sim[id != ""]

REFdata=REFdata_init
REFdata[, id := paste0(V1, ":", V2, "-", V3)]

END=merge(REFdata, sim, by = "id", all.x = TRUE) ##不考虑被split掉的TE(在全基因组能比上区域的边界)
unique_ids <- unique(END$V10)

# 找到所有存在重复 id 的 V10 分组
END[is.na(sim), sim := 0]
END$ref_dif=END$V3-END$V2+1
END$que_s <- as.numeric(END$que_s)
END$que_e <- as.numeric(END$que_e)

END$que_dif <- ifelse(is.na(END$que_e - END$que_s + 1), 0, END$que_e - END$que_s + 1)
END[, max_dif := pmax(ref_dif, que_dif)]
END$sim_base=END$sim*END$max_dif
END_clean <- na.omit(END)



######按照ID分组计算ref的长度和query的长度
library(GenomicRanges)
# 转成 GRanges 对象 -> reduce合并 -> 再转回 data.table
gr <- GRanges(seqnames = END$V10, ranges = IRanges(start = END$V2, end = END$V3))
merged_data <- as.data.table(reduce(gr))[, .(que_chr = seqnames, V2 = start, V3 = end)]
merged_data[, que_chr := as.integer(as.character(que_chr))]
# 2. 重新跑求和，你会发现几乎是瞬间完成
result <- merged_data[, .(
  total_length = sum(V3 - V2)
), by = .(que_chr)]
# 转成 GRanges 对象 -> reduce合并 -> 再转回 data.table
gr <- GRanges(seqnames = END_clean$V10, ranges = IRanges(start = END_clean$V2, end = END_clean$V3))
merged_data <- as.data.table(reduce(gr))[, .(que_chr = seqnames, V2 = start, V3 = end)]

gr <- GRanges(
  seqnames = paste(END_clean$V10, END_clean$que_chr, sep = "@"),
  ranges = IRanges(start = END_clean$que_s, end = END_clean$que_e)
)
merged_data2 <- as.data.table(reduce(gr))[, .(que_chr = seqnames, V2 = start, V3 = end)]
result2 <- merged_data2[, .(
  total_length = sum(V3 - V2)
), by = .(
  V10_id = as.integer(tstrsplit(que_chr, "@", fixed = TRUE)[[1]])
)]

colnames(result)<-c("V10","ref_len")
colnames(result2)<-c("V10","que_lem")
ALLEN=merge(result,result2,by="V10",all=TRUE)


# 2. 核心修正：聚合计算
result <- END[, .(
  # A: 同一个 V10 分组下，相同的 id 只计算一次其真实的参考长度
  A = sum(ref_dif[!duplicated(id)], na.rm = TRUE),
  # B: 如果 query 也有完全重复的区间，也需要去重（这里以 que_chr + 范围去重作为近似）
  B = sum(que_dif[!duplicated(paste(que_chr, que_s, que_e))], na.rm = TRUE),
  # C: 相似度累加保持不变，因为每一条具体的 alignment 都有相应的贡献
  C = sum(sim_base, na.rm = TRUE)
), by = V10]

# 3. 计算最终得分
result[, score := C / pmax(A, B)]
result[is.na(score), score := 0]




out=merge(result,ALLEN,by="V10",all=TRUE)
out[, len_ratio := pmin(ref_len, que_lem) / pmax(ref_len, que_lem)]

out[is.na(out)] <- 0

poly=out[!(out$score>=0.8 & out$len_ratio>=0.8)]
fix=out[(out$score>=0.8 & out$len_ratio>=0.8)]



####
sim <- na.omit(sim_init)
REFdata<-REFdata_init
REFdata$name=paste(REFdata$V1,":",REFdata$V2,"-",REFdata$V3,sep="")
my_dict <- setNames(REFdata$V10,REFdata$name)
sim$id <- my_dict[sim$V1]
# name="HG00597#2#"
sim$que_chr=paste(name,sim$V6,sep="")
A=sim[sim$id %in% poly$V10,c("que_chr","V2","V3","id","V7","V8","V1")]
A$V2=as.numeric(A$V2)

fwrite(A,"ref_cor.reg",sep="\t",col.names=FALSE)

SAMdata<-fread("RM_TE_fixed.bed")
SAMdata<- SAMdata[startsWith(as.character(SAMdata$V1), name), ]
fwrite(SAMdata,"RM_TE_fixed_deldup.bed",sep="\t",col.names=FALSE)



system("bash -c 'bedtools intersect -a RM_TE_fixed_deldup.bed -b <(awk -v OFS=\"\\t\" \"{\\$2=int(\\$2)}1\" ref_cor.reg) -wa -wb > inter.TE'")



library(data.table)
interTE<-fread("inter.TE")
filtered_dt <- interTE[
  pmin(V3, V15) - pmax(V2, V14) + 1 >= 5
]
interTE=filtered_dt
fwrite(interTE,"inter.TE",sep="\t",col.names=FALSE)

# 1. 运行第一段命令（直接把中间的输出给 bedtools，省去生成文件 x）
cmd1 <- "cat inter.TE | awk 'OFS=\"\\t\"{print $19,$16}' | tr ':' '\\t' | tr '-' '\\t' | bedtools sort | bedtools merge -i - -d -5 -c 4 -o distinct | grep ',' > repro.ID"
system(cmd1)

# # 2. 运行第二段命令（追加模式 >> 直接写进 repro.ID，省去生成文件 repro.I） 如果是ref对应的比较近的  这里认为可以collaspse到一起 如果比较远 不认为可以collapse一起
# cmd2 <- "cat inter.TE | awk 'OFS=\"\\t\"{print $1,$2,$3,$16}' | bedtools sort | uniq | bedtools merge -i - -d -5 -c 4 -o distinct | grep ',' >> repro.ID"
# system(cmd2)





REFdata=REFdata_init
SAMdata<-fread("RM_TE_fixed_deldup.bed")
SAMdata=SAMdata[SAMdata$V12 %in% interTE$V12]
overlap_ids <- character()
if (file.size("repro.ID") > 0) {
    overlapID <- fread("repro.ID", colClasses = list(character = 4), header = FALSE)
    overlap_ids <- unique(unlist(strsplit(overlapID$V4, ",")))
}
all_ids=unique(interTE$V16)
non_overlap_ids <- unique(setdiff(all_ids, overlap_ids))



results_list_n1 <- list()
for(ID in unique(non_overlap_ids)){
    A <- REFdata[REFdata$V10 == ID, ]
    coranchor <- interTE[interTE$V16==ID]$V12
    B <- SAMdata[SAMdata$V12 %in% coranchor, ]
    check_val_nrow<-(nrow(A)==nrow(B))
    check_id_count <- length(unique(A$V10)) == length(unique(B$V12))
    val_A <- unique(A$V4)
    val_B <- unique(B$V4)
    check_val_match <- (length(val_A) == length(val_B)) && all(sort(val_A) == sort(val_B))
    if(check_id_count && check_val_match && check_val_nrow){
        check <- 1
    } else {
        check <- 0
    }
    if(check==1){
    print("YES")
    print(ID)
    }else{
   print(ID);#print(A);print(B) 
    }
 results_list_n1[[as.character(ID)]] <- check
}



###non_ref
library(data.table)
library(igraph)
results_list_n2 <- list()
if (length(overlap_ids) > 0L) {
    edges <- overlapID[, .(ID = unlist(strsplit(V4, ","))), by = .(Row_Label = .I)]
    g <- graph_from_data_frame(edges, directed = FALSE)
    comp <- components(g)$membership
    true_classes <- data.table(
      ID = overlap_ids,
      True_Group_Label = comp[as.character(overlap_ids)]
    )
    final_split_classes <- true_classes[, .(Group_IDs = list(ID)), by = True_Group_Label]
    fwrite(final_split_classes,"repro.ID.END",sep="\t")



    final_split_classes <- fread("repro.ID.END")




    for (i in 1:nrow(final_split_classes)) {
      id_string     <- final_split_classes$Group_IDs[i]  
      individual_ids <- as.numeric(unlist(strsplit(id_string, "\\|")))
      true_ids=intersect(overlap_ids,individual_ids)
        A <- REFdata[REFdata$V10 %in% true_ids, ]
      coranchor <- interTE[interTE$V16 %in% true_ids]$V12
      B <- SAMdata[SAMdata$V12 %in% coranchor, ]
      check_id_count <- length(unique(A$V10)) == length(unique(B$V12))
        val_A <- unique(A$V4)
        val_B <- unique(B$V4)
        check_val_match <- (length(val_A) == length(val_B)) && all(sort(val_A) == sort(val_B))
        check_val_nrow<-(nrow(A)==nrow(B))
        if(check_id_count && check_val_match && check_val_nrow){
            check <- 1
        } else {
            check <- 0
        }
        if(check==1){
        print("YES")

        }else{
       print(true_ids);#print(A);print(B) 
        }

        for(id in true_ids){
        results_list_n2[[as.character(id)]] <- check
        }
    }
} else {
    fwrite(data.table(True_Group_Label = integer(), Group_IDs = character()),
           "repro.ID.END", sep = "\t")
}


df_results1 <- data.table(
  ID = names(results_list_n1), 
  Value = unlist(results_list_n1)
)

df_results2<- data.table(
  ID = names(results_list_n2), 
  Value = unlist(results_list_n2)
)

N=rbind(df_results1,df_results2)
fix$ID=fix$V10
fix$Value=1
fix=fix[,c("ID","Value")]
N=rbind(N,fix)

outlier=REFdata[!(REFdata$V10 %in% N$ID)]
outlier$Value=-1
outlier$ID=outlier$V10
N=rbind(N,outlier[,c("ID","Value")])
N=distinct(N)
print(nrow(N[N$Value==-2]))
print(nrow(N[N$Value==-1]))
print(nrow(N[N$Value==0]))
print(nrow(N[N$Value==1]))
print("##############################")

notcov<-fread("no_cov.ID",header=FALSE)
N[N$ID %in% notcov$V1,]$Value=-2 
print(nrow(N[N$Value==-2]))
print(nrow(N[N$Value==-1]))
print(nrow(N[N$Value==0]))
print(nrow(N[N$Value==1]))

fwrite(N,"anno.out",sep="\t")


## fix为1 poly为0 unknown为-2 deletion为-1