library(data.table)
library(dplyr)
args <- commandArgs(trailingOnly = TRUE)
#edge<-fread("/home/jmhan/pangenome/WGSfea/allW/APG3allW/scripts/edge.bed",header=FALSE) ##"/home/jmhan/pangenome/WGSfea/HG00438T2TSDALL/edge.bed"
edge<-fread(args[1],sep="\t",header=FALSE) ##"/home/jmhan/pangenome/WGSfea/HG00438T2TSDALL/edge.bed"

if (nrow(edge) == 0L) {
    edge_unique <- data.frame(A=character(), B=character())
} else {
    edge <- distinct(edge)
    colnames(edge) <- c("A", "B")
    edge_sorted <- t(apply(edge, 1, sort))
    edge_unique <- as.data.frame(edge_sorted[!duplicated(edge_sorted), , drop=FALSE])
    colnames(edge_unique) <- c("A", "B")
}
t2t2sam <- fread(args[2], sep="\t", header=FALSE)
if (nrow(t2t2sam) == 0L) {
    t2t2sam <- data.table(V1=character(), V2=integer(), V3=integer(),
                        V4=character(), V5=integer(), V6=integer(),
                        V7=double(), V8=character())
}
processed <- sub("^(.*)_(.*)$", "\\1#\\2", t2t2sam$V8)
t2t2sam$sam=processed

t2t2sam$SDregion <- if (nrow(t2t2sam)) paste0(t2t2sam$V1, ":", t2t2sam$V2, "-", t2t2sam$V3) else character()
t2t2sam$pc <- if (nrow(t2t2sam)) paste0(t2t2sam$sam, "#", t2t2sam$V4) else character()
t2t2sam$q_s <- t2t2sam$V5
t2t2sam$q_e <- t2t2sam$V6


t2t2sam$sim=t2t2sam$V7
t2t2sam<-t2t2sam[t2t2sam$sim>0.05,]

t2t2sam<-t2t2sam[,c("SDregion","pc","sim","q_s","q_e")]
t2tsam2<-t2t2sam
colnames(t2t2sam)<-c("A","sam1","sim1",'sam1_s','sam1_e')
colnames(t2tsam2)<-c("B","sam2","sim2",'sam2_s','sam2_e')
edge_unique<-merge(edge_unique,t2t2sam,by="A",all.x=TRUE)
edge_unique<-merge(edge_unique,t2tsam2,by="B",all.x=TRUE)

edge_unique$sim1[is.na(edge_unique$sim1)] <- 0
edge_unique$sim2[is.na(edge_unique$sim2)] <- 0
edge_unique$sam1[is.na(edge_unique$sam1)] <- "nosam"
edge_unique$sam2[is.na(edge_unique$sam2)] <- "nosam"

# process=edge_unique[edge_unique$sim1<0.97 | edge_unique$sim2<0.97,]
# end=edge_unique[edge_unique$sim1>=0.97 & edge_unique$sim2>=0.97,]
# ###其中
# dup=end[duplicated(end[, c("A", "B")]), ] ##这些为发生dup或者有多个contig都比对到同一个位置
# end_t=end[!duplicated(end[, c("A", "B")]), ] ##这些为发生dup或者有多个contig都比对到同一个位置

# process_t <- process %>% ##只要process的组合在end中出现过就删掉
#   anti_join(end, by = c("A", "B"))
edge_unique[is.na(edge_unique)] <- -1
fwrite(edge_unique,"AL_sim.txt",sep="\t")


# fwrite(process,"process.txt",sep="\t")
# fwrite(end,"end.txt",sep="\t")



# df_na_rows <- process[is.na(process[, 1]), ]
