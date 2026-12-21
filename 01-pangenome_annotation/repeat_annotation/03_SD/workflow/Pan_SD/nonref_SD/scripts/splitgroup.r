library(data.table)
library(dplyr)
library(dbscan)


args <- commandArgs(trailingOnly = TRUE)

folder_path=args[1]
data<-fread( paste(args[2],"beforegroup.txt",sep=""))







library(parallel)
library(data.table)

process_value <- function(i) {
  print(i)
  x <- data[data$V1 == i,]
  if (nrow(x) == 0) return(NULL)
  dir.create(paste(folder_path, "/", i, sep = ""), showWarnings = TRUE, recursive = TRUE)
  system(paste("if [ -d ", folder_path, "/", i, " ]; then rm -f ", folder_path, "/", i, "/*; fi", sep = ""))
  fwrite(x, paste(folder_path, "/", i, "/", i, ".txt", sep = ""), sep = "\t", col.names = FALSE)
  proname <- paste(folder_path, "/", i, "/", i, ".txt", sep = "")
  pronamen <- paste(folder_path, "/", i, "/", i, ".txt", sep = "")
  command <- paste(
    "nl ", pronamen, " | ",
    "awk 'OFS=\"\\t\"{print $2,$3,$4,$5,$6,$7,$1}' | bedtools sort | ",
    "bedtools merge -i - -d 100000 -c 7 -o collapse | ",
    "less -S > ", folder_path, "/", i, "/", i, ".clu1", sep = ""
  )
  system(command)
}

mclapply(unique(data$V1), process_value, mc.cores = 30)


























    




















































  
  












































  
























































    










    

























