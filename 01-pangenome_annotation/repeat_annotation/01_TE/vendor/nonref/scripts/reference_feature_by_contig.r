#!/usr/bin/env Rscript
# Drop-in CLI for the clean-stage feature_n rule. Never modify the source BED.
suppressPackageStartupMessages(library(data.table))
options(scipen=999)
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=3L) stop('Usage: reference_feature_by_contig.r PREFIX SAMPLE REF_BED')
self <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
engine <- file.path(dirname(normalizePath(self)),'nonref_feature_all.r')
prefix <- args[1]; sample <- args[2]
# Use a fresh child directory on rerun; leave previous evidence available.
root <- file.path(getwd(),'contig_feature')
if(dir.exists(root)) {
  backup <- paste0(root,'.previous.',format(Sys.time(),'%Y%m%d_%H%M%S'),'.',Sys.getpid())
  if(!file.rename(root,backup)) stop('Cannot preserve previous contig evidence')
}
dir.create(root)
ref <- fread(args[3],header=FALSE,colClasses='character')
if(ncol(ref)!=10L) stop('Expected 10-column reference BED')
ref[,V11:='REFERENCE']
ref[,V12:=paste('REF',V1,V10,sep='::')]
fwrite(ref,file.path(root,'source.bed'),sep='\t',col.names=FALSE,quote=FALSE)
check <- ref[,.(chr=V1,start=V2,end=V3,in_raw_path='YES')]
fwrite(check,file.path(root,'source.check.tsv'),sep='\t')
simfile <- paste0(sample,'.alsim.TE.END')
if(file.info(simfile)$size>0) {
  sim <- fread(simfile,header=FALSE,colClasses='character',fill=TRUE)
  if(ncol(sim)!=9L) stop('Expected 9-column alsim')
  sim <- na.omit(sim)[V1!='']
  it <- sim[,.(chr=paste0(prefix,V6),start=V2,end=V3,key=V1,
                mapped_start=V4,mapped_end=V5,sim=V7,anno=V8)]
} else it <- data.table()
fwrite(it,file.path(root,'target.iter.END'),sep='\t',col.names=FALSE,quote=FALSE)
target <- fread('RM_TE_fixed.bed',header=FALSE,colClasses='character')
if(ncol(target)!=12L) stop('Expected 12-column clean BED')
target <- target[startsWith(V1,prefix)]
fwrite(target,'RM_TE_fixed_deldup.bed',sep='\t',col.names=FALSE,quote=FALSE)
cmd <- c(shQuote(engine),shQuote(file.path(root,'source.bed')),
         shQuote(file.path(root,'source.check.tsv')),shQuote(file.path(root,'target.iter.END')),
         shQuote(normalizePath('RM_TE_fixed_deldup.bed')),shQuote(file.path(root,'result')))
status <- system2(file.path(R.home('bin'),'Rscript'),cmd)
if(status!=0L) stop('Contig feature engine failed: ',status)
result <- fread(file.path(root,'result','anno.out'),colClasses=list(character='ID'))
identity <- unique(ref[,.(ID=V12,original_ID=V10)])
result <- merge(result,identity,by='ID',all.x=TRUE,sort=FALSE)
result[,ID:=original_ID]
if(file.info('no_cov.ID')$size>0) {
  nocov <- fread('no_cov.ID',header=FALSE,colClasses='character')
  result[ID %in% nocov$V1,Value:=-2L]
}
fwrite(result[,.(ID,Value)],'anno.out',sep='\t')
