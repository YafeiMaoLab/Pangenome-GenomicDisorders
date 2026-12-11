#!/usr/bin/env Rscript
# Adapt feature_1.r to a source nonref BED and an 8-column backfilled iter.
# Evaluate each source TE independently on each target contig (2026-11-05).
suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(igraph)
})
options(scipen=999)
threads <- as.integer(Sys.getenv('NONREF_THREADS','2'))
if(is.na(threads) || threads<1L) stop('Invalid NONREF_THREADS')
setDTthreads(threads)
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=5L) stop(paste(
  'Usage: Rscript nonref_feature_pair.r SOURCE_NONREF.bed CHECK.csv_or_tsv',
  'BACKFILLED.iter.END TARGET_RM_TE_clean.bed NEW_OUTPUT_DIR'))
logmsg <- function(...) cat(format(Sys.time(), '%Y-%m-%d %H:%M:%S'),
                            paste(..., collapse=' '), '\n', file=stderr())
started <- Sys.time()
source_file <- normalizePath(args[1], mustWork=TRUE)
check_file <- normalizePath(args[2], mustWork=TRUE)
iter_file <- normalizePath(args[3], mustWork=TRUE)
target_file <- normalizePath(args[4], mustWork=TRUE)
outdir <- args[5]
if(dir.exists(outdir) || file.exists(outdir)) stop('Use a new output directory: ',outdir)
if(!nzchar(Sys.which('bedtools'))) stop('bedtools is required')
dir.create(outdir, recursive=TRUE)
outdir <- normalizePath(outdir)
work <- file.path(outdir,'work')
dir.create(work)
run_bt <- function(command) {
  logmsg(command)
  code <- system(command)
  if(code!=0) stop('Command failed: ',command)
}
read_bed <- function(path) {
  d <- fread(path, header=FALSE, colClasses='character')
  if(ncol(d)!=12L) stop('Expected 12 BED columns: ',path,
                       '; actual=',ncol(d),'. Confirm ID column before adapting.')
  for(k in c('V2','V3')) {
    x <- suppressWarnings(as.numeric(d[[k]]))
    if(anyNA(x) || any(x<0 | x!=floor(x))) stop('Invalid coordinates: ',path)
    set(d,j=k,value=x)
  }
  if(any(d$V3<d$V2)) stop('Reversed BED coordinates: ',path)
  d
}
regkey <- function(chr,s,e) paste0(chr,':',s,'-',e)

logmsg('Read source candidates and raw-path selection')
src <- read_bed(source_file)
source_identity <- unique(src[,.(V1,V12)])
source_parts <- strsplit(source_identity$V12,'::',fixed=TRUE)
if(any(lengths(source_parts)!=3L)) stop('Rebuild catalogue: source ID must be sample::contig::ID')
if(any(vapply(source_parts,function(x)x[2],character(1))!=source_identity$V1))
  stop('Source namespaced contig does not match BED column 1')
rm(source_parts,source_identity)
src[, region_key:=regkey(V1,V2,V3)]
check <- fread(check_file, colClasses='character')
required <- c('chr','start','end','in_raw_path')
if(!all(required %in% names(check))) stop('Check table lacks required columns')
keep <- check[in_raw_path=='YES',
              regkey(chr,as.numeric(start),as.numeric(end))]
fwrite(src[!region_key %in% keep],file.path(outdir,'excluded_not_raw.bed'),
       sep='\t',col.names=FALSE)
src <- src[region_key %in% keep]
if(!nrow(src)) stop('No source fragments with in_raw_path=YES')
# The source combined ID is column 12. Do not renumber or split it by fragment.
fwrite(src[,1:12],file.path(outdir,'source.raw_only.bed'),sep='\t',col.names=FALSE)
REFdata <- copy(src[,1:10])
REFdata[,V10:=src$V12]
REFdata[,id:=src$region_key]
source_ids <- unique(REFdata$V10)
logmsg('Source fragments=',nrow(src),' source TE IDs=',length(source_ids))

logmsg('Read backfilled iter; match column 4 to source fragment coordinate key')
if(file.info(iter_file)$size==0) {
  it <- as.data.table(setNames(replicate(8,character(),simplify=FALSE),paste0('V',1:8)))
} else {
  it <- fread(iter_file,header=FALSE,colClasses='character')
  if(ncol(it)!=8L) stop('Expected 8 columns in iter')
}
it <- it[V4 %in% REFdata$id]
sim <- it[,.(id=V4,que_s=as.numeric(V2),que_e=as.numeric(V3),
             ref_s=as.numeric(V5),ref_e=as.numeric(V6),que_chr=V1,
             sim=as.numeric(V7),anno=V8)]
sim <- na.omit(sim)
if(any(sim$que_s<0 | sim$que_e<sim$que_s)) stop('Invalid target anchor coordinates')
logmsg('Skip zero-length target anchors=',sum(sim$que_e==sim$que_s))
sim <- sim[que_e>que_s]
# Preserve iter multiplicity and representative scores exactly as supplied.
# Expand complete source TEs over their candidate target contigs. Unmapped source
# blocks remain in EACH candidate's denominator; fragments on different contigs
# cannot combine into one complete TE. Internal IDs are only evaluation keys.
original_REFdata <- copy(REFdata)
pairs <- unique(merge(REFdata[,.(id,V10)],sim[,.(id,que_chr)],by='id',
                      allow.cartesian=TRUE)[,.(original_ID=V10,target_contig=que_chr)])
unmapped <- setdiff(source_ids,pairs$original_ID)
pairs <- rbind(pairs,data.table(original_ID=unmapped,target_contig=NA_character_))
setorder(pairs,original_ID,target_contig)
pairs[,evaluation_ID:=paste0('P',.I)]
REFdata <- merge(original_REFdata,pairs,by.x='V10',by.y='original_ID',
                 allow.cartesian=TRUE,sort=FALSE)
REFdata[,V10:=evaluation_ID]
REFdata[,evaluation_ID:=NULL]
sim <- merge(sim,unique(REFdata[,.(id,V10,que_chr=target_contig)]),
             by=c('id','que_chr'),allow.cartesian=TRUE,sort=FALSE)
END <- merge(REFdata,sim,by=c('id','V10'),all.x=TRUE,allow.cartesian=TRUE)
source_ids <- pairs$evaluation_ID
rm(original_REFdata,sim)
logmsg('Independent source-TE/target-contig evaluations=',nrow(pairs))
# Source-overlap fallback groups must also stay within one target contig.

END[is.na(sim),sim:=0]
END[,ref_dif:=V3-V2+1]
END[,que_dif:=fifelse(is.na(que_e-que_s+1),0,que_e-que_s+1)]
END[,max_dif:=pmax(ref_dif,que_dif)]
END[,sim_base:=sim*max_dif]
END_clean <- na.omit(END)

# Same GRanges reduce and end-start length convention as feature_1.r.
union_lengths <- function(d, group_cols, s, e) {
  if(!nrow(d)) return(data.table(ID=character(),total_length=numeric()))
  keys <- unique(d[,..group_cols])
  keys[,group_index:=.I]
  x <- merge(d,keys,by=group_cols,sort=FALSE,allow.cartesian=TRUE)
  gr <- GRanges(seqnames=as.character(x$group_index),
                ranges=IRanges(start=x[[s]],end=x[[e]]))
  m <- as.data.table(reduce(gr))
  m[,group_index:=as.integer(as.character(seqnames))]
  lens <- m[,.(total_length=sum(end-start)),by=group_index]
  lens <- merge(lens,keys,by='group_index')
  lens[,.(total_length=sum(total_length)),by=.(ID=V10)]
}
logmsg('Calculate source-ID score and length ratio (original thresholds 0.8)')
rl <- union_lengths(END,c('V10'),'V2','V3')
ql <- union_lengths(END_clean,c('V10','que_chr'),'que_s','que_e')
setnames(rl,c('ID','total_length'),c('V10','ref_len'))
setnames(ql,c('ID','total_length'),c('V10','que_len'))
metrics <- END[,.(
  A=sum(ref_dif[!duplicated(id)],na.rm=TRUE),
  B=sum(que_dif[!duplicated(paste(que_chr,que_s,que_e))],na.rm=TRUE),
  C=sum(sim_base,na.rm=TRUE)),by=V10]
metrics[,score:=C/pmax(A,B)]
metrics <- merge(merge(metrics,rl,by='V10',all=TRUE),ql,by='V10',all=TRUE)
metrics[,len_ratio:=pmin(ref_len,que_len)/pmax(ref_len,que_len)]
for(k in c('score','ref_len','que_len','len_ratio'))
  set(metrics,which(is.na(metrics[[k]])),k,0)
fix_ids <- metrics[score>=0.8 & len_ratio>=0.8,V10]
poly_ids <- setdiff(source_ids,fix_ids)

logmsg('Read target clean annotations; retain complete target TE IDs')
sam <- read_bed(target_file)
# Preserve the raw 12-column BED for evidence, but use contig::ID internally.
# BED column 12 may legitimately repeat on different contigs.
target_raw <- copy(sam)
if(any(grepl('::',sam$V1,fixed=TRUE)) || any(grepl('::',sam$V12,fixed=TRUE)))
  stop('Target contig/ID must not contain reserved delimiter ::')
sam[,V12:=paste(V1,V12,sep='::')]
target_identity <- unique(data.table(target_key=sam$V12,
    target_contig=target_raw$V1,target_original_ID=target_raw$V12))
fwrite(target_identity,file.path(outdir,'target_ID_identity.tsv'),sep='\t')
target_bed <- file.path(work,'target.bed')
logmsg('Write target BED with explicit integer coordinate strings')
sam_write <- copy(sam)
for(k in c('V2','V3')) set(sam_write,j=k,value=sprintf('%.0f',sam_write[[k]]))
fwrite(sam_write,target_bed,sep='\t',col.names=FALSE,quote=FALSE)
rm(sam_write)
anchors <- END_clean[,
    .(que_chr,que_s,que_e,V10,sim,anno,id)]
anchors_file <- file.path(work,'ref_cor.reg')
logmsg('Write seven-column anchor BED; rows=',nrow(anchors))
anchor_write <- copy(anchors)
for(k in c('que_s','que_e')) set(anchor_write,j=k,value=sprintf('%.0f',anchor_write[[k]]))
fwrite(anchor_write,anchors_file,sep='\t',col.names=FALSE,quote=FALSE)
rm(anchor_write)
inter_file <- file.path(work,'inter.TE')
interTE <- data.table()
if(nrow(anchors) && nrow(sam)) {
  run_bt(paste('bedtools intersect -a',shQuote(target_bed),'-b',shQuote(anchors_file),
               '-wa -wb >',shQuote(inter_file)))
  if(file.info(inter_file)$size>0) {
    interTE <- fread(inter_file,header=FALSE,colClasses='character')
    for(k in c('V2','V3','V14','V15')) set(interTE,j=k,value=as.numeric(interTE[[k]]))
    # Retain the original +1 overlap calculation and >=5 threshold.
    interTE <- interTE[pmin(V3,V15)-pmax(V2,V14)+1>=5]
    fwrite(interTE,inter_file,sep='\t',col.names=FALSE)
  }
}

# Save ALL actual annotation links, including fast-pass source TE IDs.
all_interTE <- copy(interTE)
if(nrow(interTE)) interTE <- interTE[V16 %in% poly_ids]
# Build source-overlap connected groups only for the original fallback branch.
groups <- list()
if(nrow(interTE)) {
  hit_keys <- unique(interTE[,.(id=V19,V10=V16)])
  supported <- merge(REFdata,hit_keys,by=c('id','V10'))
  # Integer chromosome keys avoid delimiter collisions in source/target names.
  supported[,overlap_chr:=.GRP,by=.(V1,target_contig)]
  source_intervals <- unique(supported[,.(V1=as.character(overlap_chr),V2,V3,V10)])
  repro_in <- file.path(work,'source_supported.bed')
  repro_out <- file.path(work,'source_overlap_groups.tsv')
  fwrite(source_intervals,repro_in,sep='\t',col.names=FALSE)
  run_bt(paste('bedtools sort -i',shQuote(repro_in),
               '| bedtools merge -i - -d -5 -c 4 -o distinct >',shQuote(repro_out)))
  merged <- fread(repro_out,header=FALSE,colClasses='character')
  overlap <- merged[grepl(',',V4,fixed=TRUE)]
  if(nrow(overlap)) {
    overlap[,from:=paste0('BLOCK:',seq_len(.N))]
    edges <- overlap[,.(to=paste0('TE:',strsplit(V4,',',fixed=TRUE)[[1]])),by=from]
    membership <- components(graph_from_data_frame(edges,directed=FALSE))$membership
    ids <- names(membership)[startsWith(names(membership),'TE:')]
    groups <- split(sub('^TE:','',ids),membership[ids])
  }
  grouped_ids <- unlist(groups,use.names=FALSE)
  singles <- setdiff(unique(interTE$V16),grouped_ids)
  groups <- c(groups,lapply(singles,function(x)x))
}

results <- data.table(ID=source_ids,Value=-1L,reason='NO_ITER',
                       comparison_group=NA_character_)
setindex(results,ID)
mapped_ids <- unique(END_clean$V10)
results[ID %in% mapped_ids,reason:='ITER_NO_TE_INTERSECTION']
results[ID %in% fix_ids,`:=`(Value=1L,reason='SCORE_AND_LENGTH_PASS')]
comparisons <- list()
links <- data.table()
if(nrow(all_interTE)) {
  links <- unique(all_interTE[,.(source_ID=V16,source_region=V19,target_ID=V12,
                             target_fragment_chr=V1,target_fragment_start=V2,
                             target_fragment_end=V3,anchor_chr=V13,
                             anchor_start=V14,anchor_end=V15)])
}
if(nrow(interTE)) {
  setindex(REFdata,V10)
  setindex(sam,V12)
  setindex(interTE,V16)
}
logmsg('Compare annotation groups=',length(groups))
comparison_started <- Sys.time()
for(i in seq_along(groups)) {
  ids <- groups[[i]]
  a <- REFdata[.(ids),on='V10',nomatch=0]
  target_ids <- unique(interTE[.(ids),on='V16',nomatch=0]$V12)
  b <- sam[.(target_ids),on='V12',nomatch=0]
  same_rows <- nrow(a)==nrow(b)
  same_ids <- uniqueN(a$V10)==uniqueN(b$V12)
  same_names <- identical(sort(unique(a$V4)),sort(unique(b$V4)))
  value <- as.integer(same_rows && same_ids && same_names)
  group_id <- paste0('G',i)
  results[.(ids),on='ID',`:=`(Value=value,
         reason=if(value==1)'ANNOTATION_MATCH' else 'ANNOTATION_DIFFERENT',
         comparison_group=group_id)]
  comparisons[[i]] <- data.table(group=group_id,source_IDs=paste(ids,collapse='|'),
      target_IDs=paste(target_ids,collapse='|'),source_rows=nrow(a),target_rows=nrow(b),
      same_rows=same_rows,same_ID_count=same_ids,same_names=same_names,Value=value)
  if(i%%1000L==0L) {
    elapsed <- as.numeric(difftime(Sys.time(),started,units='secs'))
    phase_elapsed <- as.numeric(difftime(Sys.time(),comparison_started,units='secs'))
    eta <- phase_elapsed/i*(length(groups)-i)
    logmsg('Compared',i,'/',length(groups),'groups; job elapsed sec=',round(elapsed),
           ' comparison phase ETA sec=',round(eta))
  }
}
metrics[,ID:=V10]
details <- merge(results,metrics[,!('V10'),with=FALSE],by='ID',all.x=TRUE,sort=FALSE)
details <- merge(details,pairs,by.x='ID',by.y='evaluation_ID',sort=FALSE)
details[,evaluation_ID:=ID]
details[,ID:=original_ID]
details[,original_ID:=NULL]
# Prefer a passing contig, then an annotation-different contig, then unresolved.
# Within a state prefer the fast branch and stronger length ratio/score; lexical
# contig breaks ties reproducibly. Metrics always come from the selected contig.
details[,priority:=fifelse(Value==1L,2L,fifelse(Value==0L,1L,0L))]
details[,fast_priority:=as.integer(reason=='SCORE_AND_LENGTH_PASS')]
setorderv(details,c('ID','priority','fast_priority','len_ratio','score','target_contig'),
          c(1L,-1L,-1L,-1L,-1L,1L))
details[,selected:=seq_len(.N)==1L,by=ID]
details[,c('priority','fast_priority'):=NULL]
fwrite(details,file.path(outdir,'TE_status.per_contig.tsv'),sep='\t')
details <- details[selected==TRUE]
details[,selected:=NULL]
results <- details[,.(ID,Value,reason,comparison_group)]
# Restore public source IDs in every evidence table.
id_lookup <- setNames(pairs$original_ID,pairs$evaluation_ID)
if(nrow(links)) links[,source_ID:=unname(id_lookup[source_ID])]
if(length(comparisons)) {
  comparisons <- lapply(comparisons,function(d) {
    ids <- strsplit(d$source_IDs,'|',fixed=TRUE)[[1]]
    d[,target_contig:=pairs$target_contig[match(ids[1],pairs$evaluation_ID)]]
    d[,source_IDs:=paste(unname(id_lookup[ids]),collapse='|')]
    d
  })
}

frags <- src[,.(source_fragment_rows=.N,
                source_regions=paste(region_key,collapse='|')),by=.(ID=V12)]
details <- merge(details,frags,by='ID',all.x=TRUE,sort=FALSE)
fwrite(results[,.(ID,Value)],file.path(outdir,'anno.out'),sep='\t')
fwrite(details,file.path(outdir,'TE_status.tsv'),sep='\t')
if(nrow(links)) {
  fwrite(links,file.path(outdir,'annotation_links.tsv'),sep='\t')
  matched_ids <- unique(links$target_ID)
  fwrite(target_raw[sam$V12 %in% matched_ids],file.path(outdir,'matched_target_TE.bed'),sep='\t',col.names=FALSE)
} else fwrite(data.table(source_ID=character(),target_ID=character()),
              file.path(outdir,'annotation_links.tsv'),sep='\t')
# Include direct/representative anchor relations for all IDs, including fast-pass IDs.
anchor_links <- unique(END_clean[,.(source_ID=V10,source_region=id,
    target_chr=que_chr,target_start=que_s,target_end=que_e,
    mapped_source_start=ref_s,mapped_source_end=ref_e,sim,anno)])
anchor_links[,source_ID:=unname(id_lookup[source_ID])]
fwrite(anchor_links,file.path(outdir,'anchor_links.tsv'),sep='\t')
if(length(comparisons)) fwrite(rbindlist(comparisons),file.path(outdir,'comparison_groups.tsv'),sep='\t')
fwrite(results[,.(TE_ID_count=.N),by=.(Value,reason)],file.path(outdir,'summary.tsv'),sep='\t')
logmsg('DONE. Values: 1=original feature pass; 0=annotation different;',
       '-1=unresolved (not classified as deletion/nonexist).')
logmsg('Output:',outdir,' elapsed sec=',round(as.numeric(difftime(Sys.time(),started,units='secs'))))
