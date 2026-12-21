library(data.table)
library(dplyr)
args <- commandArgs(trailingOnly = TRUE)
folder_path=args[1]
data<-fread( paste(args[2],"beforegroup.txt",sep=""))
split_data <- split(data, list(data$V1, data$V4))
for(i in 1:length(split_data)){
  print(i)
  x=split_data[[i]]
  if(nrow(x)==0){
    next
  }
  dir.create(paste(folder_path,"/",names(split_data)[i],sep=""), showWarnings = TRUE, recursive = TRUE)
  system(paste(
    "if [ -d ", folder_path, "/", names(split_data)[i], " ]; then rm -f ", folder_path, "/", names(split_data)[i], "/*; fi", sep=""
  )) 
  fwrite(x,paste(folder_path,"/",names(split_data)[i],"/",names(split_data)[i],".txt",sep=""),sep="\t",col.names=FALSE)
  proname=paste(folder_path,"/",names(split_data)[i],"/",names(split_data)[i],".txt",sep="")
  comma0<-paste("bedtools subtract -a ",proname," -b ", args[3]," -A >",folder_path,"/",names(split_data)[i],"/a",sep="")
  comma1<-paste("bedtools subtract -a <(cat ",folder_path,"/",names(split_data)[i],"/a","|awk 'OFS=\"\t\"{print $4,$5,$6,$1,$2,$3}') -b ", args[3]," -A >",folder_path,"/",names(split_data)[i],"/end.txt",sep="")
  comma2<-paste("cat " ,folder_path,"/",names(split_data)[i],"/end.txt"," |awk 'OFS=\"\t\"{print $4,$5,$6,$1,$2,$3}' >",folder_path,"/",names(split_data)[i],"/",names(split_data)[i],"end.txt",sep="")
pronamen<-paste(folder_path,"/",names(split_data)[i],"/",names(split_data)[i],".txt",sep="")
  command <- paste(
    "nl ",pronamen,"|",
    "awk 'OFS=\"\\t\"{print $2,$3,$4,$5,$6,$7,$1}' |bedtools sort |",
    "bedtools merge -i - -d 10000 -c 7 -o collapse |",
    "less -S >",folder_path,"/",names(split_data)[i],"/",
    names(split_data)[i],".clu1"
  ,sep="")
  system(command)
}
    
  
  
  
    
    
