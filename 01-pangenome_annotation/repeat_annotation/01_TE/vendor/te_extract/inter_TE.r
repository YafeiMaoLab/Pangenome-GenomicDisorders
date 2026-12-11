###
bedtools_coverage_visible <- function(A, B) {
  library(data.table)
  
  # 固定文件名（看得见！）
  file_A <- "query.bed"   # 你的目标区间 END
  file_B <- "target.bed"  # 你的 low_conf 区间
  
  # 写入看得见的文件
  fwrite(A, file_A, sep = "\t", col.names = FALSE, row.names = FALSE)
  fwrite(B, file_B, sep = "\t", col.names = FALSE, row.names = FALSE)
  
  # 运行 bedtools（只使用 -counts，无冲突）
  cmd <- paste("bedtools coverage -a", file_A, "-b", file_B, "-counts")
  cat("运行命令：", cmd, "\n")  # 你能看到完整命令
  
  # 读取结果
  res <- fread(cmd = cmd, header = FALSE)
  colnames(res) <- c("chrom", "start", "end", "overlap_count")
  
  return(res)
}



###
bedtools_intersect_visible <- function(A, B) {
  library(data.table)
  # 固定文件名（看得见！）
  file_A <- "query.bed"   # 你的目标区间 END
  file_B <- "target.bed"  # 你的 low_conf 区间
  # 写入看得见的文件
  fwrite(A, file_A, sep = "\t", col.names = FALSE, row.names = FALSE)
  fwrite(B, file_B, sep = "\t", col.names = FALSE, row.names = FALSE)
  # 运行 bedtools（只使用 -counts，无冲突）
  cmd <- paste("bedtools intersect  -a", file_A, "-b", file_B, "-wa -wb")
  cat("运行命令：", cmd, "\n")  # 你能看到完整命令
  
  # 读取结果
  res <- fread(cmd = cmd, header = FALSE)
  colnames(res) <- c("a", "b", "c", "d","e","f","id")
  
  return(res)
}




library(data.table)
library(dplyr)
library(stringr)
options(scipen=999)
args <- commandArgs(trailingOnly = TRUE)
name <- args[1]  # 第一个参数就是你要的名字
sim_file <- args[2]  # 第一个参数就是你要的名字
dup_file <- args[3]  # 第一个参数就是你要的名字
fai_file <- args[4]  # 第一个参数就是你要的名字


data <- fread("ref.TE.bed")
sim  <- fread(sim_file, fill = TRUE)  ##"HG00097_hap1.alsim.TE.END"
dup_reg <- fread(dup_file)  ##"HG00097_hap1.dup"
FAI <- fread(fai_file, select = 1:2)



# data<-fread("ref.TE.bed")
# sim<-fread("HG00097_hap1.alsim.TE.END",fill=TRUE)
# dup_reg<-fread("HG00097_hap1.dup")
# FAI<-fread("~/project/HPRC_v2/assm_v2/HG00097_hap1_hprc_r2_v1.0.1.fa.fai",select = 1:2)
# name="HG00097#1#"


colnames(sim)<-c("id","que_s","que_e","ref_s","ref_e","que_chr","sim","anno","sam")
sim <- sim[id != ""]
data[, id := paste0(V1, ":", V2, "-", V3)]
data <- data %>%
  mutate(last_part = str_split_i(.[[1]], "#", -1))

END=merge(data, sim, by = "id", all.x = TRUE) ##不考虑被split掉的TE(在全基因组能比上区域的边界)
unique_ids <- unique(END$V10)

# 找到所有存在重复 id 的 V10 分组
END[is.na(sim), sim := 0]
END$ref_dif=END$V3-END$V2+1
END$que_s <- as.numeric(END$que_s)
END$que_e <- as.numeric(END$que_e)

END$que_dif <- ifelse(is.na(END$que_e - END$que_s + 1), 0, END$que_e - END$que_s + 1)
END[, max_dif := pmax(ref_dif, que_dif)]
END$sim_base=END$sim*END$max_dif
dup_v10_list <- END[, .(is_dup = anyDuplicated(id) > 0), by = V10][is_dup == TRUE, V10]
END$DUP_anno="Syn"
END[V10 %in% dup_v10_list,]$DUP_anno="DUP"

END_clean <- END[!V10 %in% dup_v10_list]
result <- END_clean[, .(
  A = sum(ref_dif, na.rm = TRUE),
  B = sum(que_dif, na.rm = TRUE),
  C = sum(sim_base, na.rm = TRUE)
), by = V10][, score := C / pmax(A, B)]
result[is.na(score), score := 0]

END <- merge(END, result[, c("V10", "score")], by = "V10", all.x = TRUE)



# END 数据集：第一列按 # 分割，取最后一个元素，生成新列 named last_part
END <- END %>%
  mutate(last_part = str_split_i(.[[3]], "#", -1))

high_con<-fread("high_confi.bed")
high_con$svID <- 1:nrow(high_con)
high_con[high_con$A_end==-1,]$A_end=high_con[high_con$A_end==-1,]$B_start
low_con<-fread("low_confi.bed")


cor <- data.table(chrom = END$last_part, start = END$V2, end = END$V3)
low_conf_bed <- low_con[, .(chr, pos_min, pos_max)]
cor1 <- data.table(chrom = END$que_chr, start = END$que_s, end = END$que_e)
cor1 <- cor1[complete.cases(cor1), ]
low_conf_bed1 <- low_con[, .(chrom, sam_min, sam_max)]

colnames(low_conf_bed) <- c("chrom", "start", "end")
colnames(low_conf_bed1) <- c("chrom", "start", "end")

# 直接算覆盖度！
END_with_cov <- bedtools_coverage_visible(A = cor, B = low_conf_bed)
END$ANNO_REF <- ifelse(END_with_cov$overlap_count > 0, "LOW", NA)
END_with_cov <- bedtools_coverage_visible(A = cor1, B = low_conf_bed1)
hit_regions <- END_with_cov[overlap_count > 0, .(chrom, start, end)]
END[hit_regions, ANNO_SAM := "LOW", on = .(que_chr == chrom, que_s == start, que_e == end)]

if (nrow(dup_reg) > 0L) {
  END_with_cov <- bedtools_coverage_visible(A = cor1, B = dup_reg[,c("V2","V3","V4")])
  hit_regions <- END_with_cov[overlap_count > 0, .(chrom, start, end)]
  END[hit_regions, ANNO_DUP := "DUP", on = .(que_chr == chrom, que_s == start, que_e == end)]
}



ref_cor=bedtools_intersect_visible(cor,high_con[,c("chr","A_end","B_start","svID")])
sam_cor=bedtools_intersect_visible(cor1,high_con[,c("chrom","A_sam_e","B_sam_s","svID")])


ref_cor_group<- ref_cor %>%
  group_by(a, b, c) %>%            # 按前三列分组
  summarise(id_collapse = paste(id, collapse = ","),  # 逗号拼接id
            .groups = "drop")


sam_cor_group<- sam_cor %>%
  group_by(a, b, c) %>%            # 按前三列分组
  summarise(id_collapse = paste(id, collapse = ","),  # 逗号拼接id
            .groups = "drop")


setDT(ref_cor_group)
setDT(sam_cor_group)

# 区间重叠匹配：
# ref 的 [V2,V3] 和 sam 的 [que_s,que_e] 重叠就合并
setnames(ref_cor_group, c("last_part","V2", "V3","ref_group_id"))
setnames(sam_cor_group, c("que_chr", "que_s","que_e","sam_group_id"))


END1=merge(END,ref_cor_group,by=c("last_part","V2", "V3"),all.x=TRUE)
END2=merge(END1,sam_cor_group,by=c("que_chr", "que_s","que_e"),all.x=TRUE)
##high_con一起参考
moresv=high_con[!high_con$svID %in% c(ref_cor$id,sam_cor$id), ]
colnames(moresv)<-c("last_part","ref_s","ref_e",'que_chr','que_s','que_e','anno_DEL_INS','ID_name', 'svID')
RM<-fread(args[5]) #"sv.RM_TE.bed"
RM_have=RM[,c("V1","V11")]
colnames(RM_have)<-c("ID_name","last_part")
RM_have$HAVERM="HAVE"
moresv_anno=merge(moresv,distinct(RM_have),all.x=TRUE)

A=moresv_anno[moresv_anno$anno_DEL_INS!="DEL" & moresv_anno$HAVERM=="HAVE",]
ENDdf=rbind(END2,A,fill=TRUE)
high_con$last_part=high_con$chr
high_condf<-merge(high_con,distinct(RM_have),all.x=TRUE)


# ###一些annotation （ENDdf）
# HAVERM： HAVE 代表新插入的序列并且有TE的
# DUP_anno: 对应的ref有多个query可以比对上（可能是断开的，也可能是真的是dup）
# ANNO_DUP: 样本的dup的大块的region 这部分重新注释了

# ANNO_REF：参考对应的区域位于低置信的区域，也就是说变异call出来的位置可能不准
# ANNO_SAM：样本对应的区域位于低置信的区域，也就是说变异call出来的位置可能不准
# ref_group_id：参考对应的区域存在的高置信的变异集合-与high_condf一起看
# sam_group_id：样本对应的区域存在的高置信的变异集合

# ##high_condf可能因为序列太小导致HAVERM并不是HAVE 但是可能多个变异一起导致这个地方的位点发生了变化 这个要注意一下
# ##另外低置信的区域和dup的区域并没有在上面这个表格里面,注意一下之后要进行补充

ENDdf[is.na(ENDdf)] <- -1
df_val <- ENDdf[ENDdf$V10!=-1]
df_val <- df_val[order(df_val[[10]]), ]
anchor_ref=df_val[df_val$que_chr!=-1]


df_na <- ENDdf[ENDdf$V10==-1]
out=rbind(anchor_ref[,c("que_chr","que_s","que_e","V10")],df_na[,c("que_chr","que_s","que_e","V10")])
out <- out[order(out[[2]]), ]

# df_na  <- ENDdf %>% filter(is.na(.[[10]])) %>% arrange(que_s)
fwrite(out,"x.bed",sep="\t")
# fwrite(df_na," na.bed",sep="\t")
# 直接通过管道流向 bedtools 即可。



##################################################把有sv相邻对应groupID放在一起#################################
cmd <- "cat x.bed | tail -n +2 | bedtools sort"

# 使用 read.table 或 read.delim 直接从管道读取结果
# 假设你的 BED 文件是以制表符分隔的
result <- read.table(pipe(cmd), header = FALSE, sep = "\t")

# 查看前几行
head(result)
result[result$V4==-1,]
# 1. 确保第 4 列是数值型
result$V4 <- as.numeric(result$V4)

num=0
bad_blocks <- data.frame()
group_lis <- list()
for (v1_id in unique(result$V1)) {
  # 1. 取出当前 V1 分组的所有行
  subdf <- result[result$V1 == v1_id, ]

# 2. 识别连续的 -1 块
# rle 会返回连续重复值的长度和数值
rle_res <- rle(subdf$V4 == -1)

# 3. 计算每一行在块中的位置
# 我们需要找到每一块 -1 的“前一行”和“后一行”
# 这里使用逻辑索引定位：
is_minus_one <- (subdf$V4 == -1)

# 找到 -1 区域的起始和结束索引
# 我们可以利用 diff 函数：从 FALSE 到 TRUE 是起点，从 TRUE 到 FALSE 是终点
start_idx <- which(diff(c(FALSE, is_minus_one)) == 1)
end_idx   <- which(diff(c(is_minus_one, FALSE)) == -1)

# 4. 获取前后非 -1 的值
# 注意：要处理边界情况（即 -1 块如果在数据框的最开始或最后）

# 5. Mark ID (假设 ID 在第一列，标记为 "low_confi_bound")
# 将对应的行 ID 存入一个向量或直接在 result 中新建一列
# 1. 初始化一个空列表


for (i in seq_along(start_idx)) {
  num=num+1
  # 标记 -1 块  
  # 2. 正确初始化子向量
  sub <- c()
  
  # 3. 在 R 中使用 c() 来添加元素
  if (start_idx[i] > 1) {
    sub <- c(sub, subdf$V4[start_idx[i] - 1])
  }
  if (end_idx[i] < nrow(subdf)) {
    sub <- c(sub, subdf$V4[end_idx[i] + 1])
  }
  # print(sub)
  if (length(sub) != 2) {
      # print("yes")
      block_rows_in_subdf <- start_idx[i]:end_idx[i]
      bad_lines <- subdf[block_rows_in_subdf, ]
      
      # 加到记录表
      bad_blocks <- rbind(bad_blocks, bad_lines)
    }
  
  # 4. 将当前生成的 sub 保存到 group_lis 中
  # 使用 [[i]] 动态赋值
  if (length(sub) ==2) {
    group_lis[[num]] <- sub
  }

}

}


# Each edge joins TE IDs on both sides of a low-confidence block.
edges <- do.call(rbind, lapply(group_lis, as.character))
if (is.null(edges)) {
  lookup_table <- data.frame(ID = numeric(), Group = factor())
} else {
  g <- igraph::graph_from_edgelist(edges, directed = FALSE)
  groups <- split(igraph::V(g)$name, igraph::components(g)$membership)
  lookup_table <- stack(setNames(lapply(groups, as.numeric), seq_along(groups)))
  colnames(lookup_table) <- c("ID", "Group")
}
ENDdf <- merge(ENDdf, lookup_table, by.x = "V10", by.y = "ID", all.x = TRUE) ##这里对应的结果把group放进去了 group对应的结果为根据non_ref的那些左右扩一下，扩到对应的左右的TE的group上



x=ENDdf[ENDdf$score<0.95]
y=ENDdf[ENDdf$DUP_anno=="DUP",]
z<- ENDdf[ENDdf$ANNO_REF == "LOW" | ENDdf$ANNO_SAM == "LOW", ]

m=rbind(x,y,z) #所有潜在的可能的要refine的
x=m[m$ANNO_DUP=="DUP"]$V10 ##其中被注释过的SD
y=m[m$ANNO_DUP!="DUP"]$V10
delid=setdiff(x,intersect(x,y)) ##被注释过的TE与没有注释过的TE的TE的group完全没有交集 真正不需要重新注释的TEgroup

A=ENDdf[!is.na(ENDdf$Group), ]
B=ENDdf[ENDdf$V10 %in% setdiff(m$V10,delid) ,]
AL=distinct(rbind(A,B))
AL=AL[AL$V10!=-1]
library(data.table)
AL=AL[,c("que_chr","que_s","que_e","Group","V10")]
AL_clean <- AL[, .SD[!all(que_chr == -1)], by = V10] ##不是所有 que_chr 都 == -1 的 V10 组
# 1. 确保数据是 data.table 类型
setDT(AL)
AL_clean[, has_minus1 := any(que_chr == -1), by = V10]
# 2. 筛选出 Group 不为 NA 的行

# x <- AL_clean[, .(
#   que_chr = first(que_chr),
#   que_s = min(que_s),
#   que_e = max(que_e)
# ), by = V10]


AL_clean=AL_clean[AL_clean$que_s!=-1]
AL_clean[AL_clean$has_minus1=="TRUE"]$que_s=AL_clean[AL_clean$has_minus1=="TRUE"]$que_s-1000
AL_clean[AL_clean$has_minus1=="TRUE"]$que_e=AL_clean[AL_clean$has_minus1=="TRUE"]$que_e+1000
bad_blocks$V2=bad_blocks$V2-1000
bad_blocks$V3=bad_blocks$V3+1000


AL_grouped <- AL_clean[!is.na(Group)]
id1=AL_grouped$V10
# 3. 定义合并逻辑：对于每个 Group，合并重叠的区间
# 注意：如果同一组内的区间是连续或重叠的，我们可以通过对起始和终止位置取 min/max 来合并
result <- AL_grouped[, .(
  que_s = min(que_s),
  que_e = max(que_e)
), by =.(que_chr, Group)]


AL_grouped <- AL_clean[is.na(Group)]
# 3. 定义合并逻辑：对于每个 Group，合并重叠的区间
# 注意：如果同一组内的区间是连续或重叠的，我们可以通过对起始和终止位置取 min/max 来合并
result2 <- AL_grouped[, .(
  que_s = min(que_s),
  que_e = max(que_e)
), by = .(que_chr, V10)]




fwrite(AL_clean,"refine.bed",sep="\t")
have_group_id=c(id1,result2$V10) #result2$V10
HAVE=ENDdf[!(ENDdf$V10 %in% have_group_id),]

refine=rbind(result[,c(1,3,4)],result2[,c(1,3,4)],use.names=FALSE)
if (nrow(bad_blocks) > 0L) {
  refine=rbind(refine,bad_blocks[,c(1,2,3)],use.names=FALSE)
}
refine[refine$que_s<0,]$que_s=1
refine$que_chr=paste(name,refine$que_chr,sep="")
colnames(FAI)<-c("que_chr","end")
out=merge(refine,FAI,by="que_chr",all.x=TRUE)

out[out$que_e>out$end,]$que_e=out[out$que_e>out$end,]$end

fwrite(out[,c(1:3)],"refine.bed",sep="\t")
fwrite(HAVE,"not_refine.bed",sep="\t")

