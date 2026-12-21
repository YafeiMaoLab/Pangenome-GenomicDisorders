bedtools_coverage_visible <- function(A, B) {
  library(data.table)
  
  file_A <- "query.bed"
  file_B <- "target.bed"
  
  fwrite(A, file_A, sep = "\t", col.names = FALSE, row.names = FALSE)
  fwrite(B, file_B, sep = "\t", col.names = FALSE, row.names = FALSE)
  
  cmd <- paste("bedtools coverage -a", file_A, "-b", file_B, "-counts")
  cat("Running command:", cmd, "\n")
  
  res <- fread(cmd = cmd, header = FALSE)
  colnames(res) <- c("chrom", "start", "end", "overlap_count")
  
  return(res)
}
bedtools_intersect_visible <- function(A, B) {
  library(data.table)
  file_A <- "query.bed"
  file_B <- "target.bed"
  fwrite(A, file_A, sep = "\t", col.names = FALSE, row.names = FALSE)
  fwrite(B, file_B, sep = "\t", col.names = FALSE, row.names = FALSE)
  cmd <- paste("bedtools intersect  -a", file_A, "-b", file_B, "-wa -wb")
  cat("Running command:", cmd, "\n")
  
  res <- fread(cmd = cmd, header = FALSE)
  colnames(res) <- c("a", "b", "c", "d","e","f","id")
  
  return(res)
}
library(data.table)
library(dplyr)
library(stringr)
options(scipen=999)
args <- commandArgs(trailingOnly = TRUE)
name <- args[1]
sim_file <- args[2]
dup_file <- args[3]
fai_file <- args[4]
data <- fread("ref.TE.bed")
sim  <- fread(sim_file, fill = TRUE)
dup_reg <- fread(dup_file)
FAI <- fread(fai_file, select = 1:2)
colnames(sim)<-c("id","que_s","que_e","ref_s","ref_e","que_chr","sim","anno","sam")
sim <- sim[id != ""]
data[, id := paste0(V1, ":", V2, "-", V3)]
data <- data %>%
  mutate(last_part = str_split_i(.[[1]], "#", -1))
END=merge(data, sim, by = "id", all.x = TRUE)
unique_ids <- unique(END$V10)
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
  group_by(a, b, c) %>%
  summarise(id_collapse = paste(id, collapse = ","),
            .groups = "drop")
sam_cor_group<- sam_cor %>%
  group_by(a, b, c) %>%
  summarise(id_collapse = paste(id, collapse = ","),
            .groups = "drop")
setDT(ref_cor_group)
setDT(sam_cor_group)
setnames(ref_cor_group, c("last_part","V2", "V3","ref_group_id"))
setnames(sam_cor_group, c("que_chr", "que_s","que_e","sam_group_id"))
END1=merge(END,ref_cor_group,by=c("last_part","V2", "V3"),all.x=TRUE)
END2=merge(END1,sam_cor_group,by=c("que_chr", "que_s","que_e"),all.x=TRUE)
moresv=high_con[!high_con$svID %in% c(ref_cor$id,sam_cor$id), ]
colnames(moresv)<-c("last_part","ref_s","ref_e",'que_chr','que_s','que_e','anno_DEL_INS','ID_name', 'svID')
RM<-fread(args[5])
RM_have=RM[,c("V1","V11")]
colnames(RM_have)<-c("ID_name","last_part")
RM_have$HAVERM="HAVE"
moresv_anno=merge(moresv,distinct(RM_have),all.x=TRUE)
A=moresv_anno[moresv_anno$anno_DEL_INS!="DEL" & moresv_anno$HAVERM=="HAVE",]
ENDdf=rbind(END2,A,fill=TRUE)
high_con$last_part=high_con$chr
high_condf<-merge(high_con,distinct(RM_have),all.x=TRUE)
ENDdf[is.na(ENDdf)] <- -1
df_val <- ENDdf[ENDdf$V10!=-1]
df_val <- df_val[order(df_val[[10]]), ]
anchor_ref=df_val[df_val$que_chr!=-1]
df_na <- ENDdf[ENDdf$V10==-1]
out=rbind(anchor_ref[,c("que_chr","que_s","que_e","V10")],df_na[,c("que_chr","que_s","que_e","V10")])
out <- out[order(out[[2]]), ]
fwrite(out,"x.bed",sep="\t")
cmd <- "cat x.bed | tail -n +2 | bedtools sort"
result <- read.table(pipe(cmd), header = FALSE, sep = "\t")
head(result)
result[result$V4==-1,]
result$V4 <- as.numeric(result$V4)
num=0
bad_blocks <- data.frame()
group_lis <- list()
for (v1_id in unique(result$V1)) {
  subdf <- result[result$V1 == v1_id, ]
rle_res <- rle(subdf$V4 == -1)
is_minus_one <- (subdf$V4 == -1)
start_idx <- which(diff(c(FALSE, is_minus_one)) == 1)
end_idx   <- which(diff(c(is_minus_one, FALSE)) == -1)
for (i in seq_along(start_idx)) {
  num=num+1
  sub <- c()
  
  if (start_idx[i] > 1) {
    sub <- c(sub, subdf$V4[start_idx[i] - 1])
  }
  if (end_idx[i] < nrow(subdf)) {
    sub <- c(sub, subdf$V4[end_idx[i] + 1])
  }
  if (length(sub) != 2) {
      block_rows_in_subdf <- start_idx[i]:end_idx[i]
      bad_lines <- subdf[block_rows_in_subdf, ]
      
      bad_blocks <- rbind(bad_blocks, bad_lines)
    }
  
  if (length(sub) ==2) {
    group_lis[[num]] <- sub
  }
}
}
edges <- do.call(rbind, lapply(group_lis, as.character))
if (is.null(edges)) {
  lookup_table <- data.frame(ID = numeric(), Group = factor())
} else {
  g <- igraph::graph_from_edgelist(edges, directed = FALSE)
  groups <- split(igraph::V(g)$name, igraph::components(g)$membership)
  lookup_table <- stack(setNames(lapply(groups, as.numeric), seq_along(groups)))
  colnames(lookup_table) <- c("ID", "Group")
}
ENDdf <- merge(ENDdf, lookup_table, by.x = "V10", by.y = "ID", all.x = TRUE)
x=ENDdf[ENDdf$score<0.95]
y=ENDdf[ENDdf$DUP_anno=="DUP",]
z<- ENDdf[ENDdf$ANNO_REF == "LOW" | ENDdf$ANNO_SAM == "LOW", ]
m=rbind(x,y,z)
x=m[m$ANNO_DUP=="DUP"]$V10
y=m[m$ANNO_DUP!="DUP"]$V10
delid=setdiff(x,intersect(x,y))
A=ENDdf[!is.na(ENDdf$Group), ]
B=ENDdf[ENDdf$V10 %in% setdiff(m$V10,delid) ,]
AL=distinct(rbind(A,B))
AL=AL[AL$V10!=-1]
library(data.table)
AL=AL[,c("que_chr","que_s","que_e","Group","V10")]
AL_clean <- AL[, .SD[!all(que_chr == -1)], by = V10]
setDT(AL)
AL_clean[, has_minus1 := any(que_chr == -1), by = V10]
AL_clean=AL_clean[AL_clean$que_s!=-1]
AL_clean[AL_clean$has_minus1=="TRUE"]$que_s=AL_clean[AL_clean$has_minus1=="TRUE"]$que_s-1000
AL_clean[AL_clean$has_minus1=="TRUE"]$que_e=AL_clean[AL_clean$has_minus1=="TRUE"]$que_e+1000
bad_blocks$V2=bad_blocks$V2-1000
bad_blocks$V3=bad_blocks$V3+1000
AL_grouped <- AL_clean[!is.na(Group)]
id1=AL_grouped$V10
result <- AL_grouped[, .(
  que_s = min(que_s),
  que_e = max(que_e)
), by =.(que_chr, Group)]
AL_grouped <- AL_clean[is.na(Group)]
result2 <- AL_grouped[, .(
  que_s = min(que_s),
  que_e = max(que_e)
), by = .(que_chr, V10)]
fwrite(AL_clean,"refine.bed",sep="\t")
have_group_id=c(id1,result2$V10)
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
