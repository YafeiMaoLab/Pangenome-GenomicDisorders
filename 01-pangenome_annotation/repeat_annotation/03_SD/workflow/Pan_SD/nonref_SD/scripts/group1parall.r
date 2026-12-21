

































    















































library(data.table)
library(dplyr)
library(dbscan)


args <- commandArgs(trailingOnly = TRUE)
folder_path=args[4]

nameall=args[3]
data2<-fread(paste(folder_path,args[1],sep=""),header=FALSE,sep="\t")
if(nrow(data2)==0){
  next
}
data1<-fread(paste(folder_path,args[2],sep=""),header=FALSE,sep="\t")
resultall_list=list()
nochooseall<-data.frame()
nochoosedataall<-data.frame()
for(j in 1:nrow(data1)){
    print(j)
    x=data1[j,]
    if(grepl(",", x$V4)){
      cho=as.integer(strsplit(x$V4, ",")[[1]])
    }else{
      cho=as.integer(x$V4)
    }
    new=data2[cho,]
    new$B_num <- as.numeric(factor(new$V4)) * 1e6
    dbscan_result <- dbscan(new[,c(2,3,5,6,7)], eps = 300000, minPts =1)
    new$cluster=dbscan_result$cluster
    result <- new %>%
    group_by(cluster, V4) %>%
    summarize(
      ref_chr = first(V1),
      ref_min = min(V2),
      ref_max = max(V3),
      que_chr = first(V4),
      que_min = min(V5),
      que_max = max(V6),
      .groups = 'drop'
    )
    result=as.data.frame(result)
    resultall_list[[paste(j, sep = "_")]] <- result
}

 final_result <- do.call(rbind,resultall_list)
 final_result=as.data.frame(final_result)
 final_result<- final_result[,c("ref_chr","ref_min","ref_max","que_chr","que_min","que_max")]
if(nrow(final_result)!=0){fwrite(final_result,paste(folder_path,"/",nameall,"/",nameall,"_cluster.bed",sep=""), sep = "\t",col.names=FALSE)}













