  rmtrfin=$1
  line=$2
  RMsoft=$3
  script=$4
  FA=$5
  if [ ! -f "$rmtrfin" ]; then
    printf 'Missing RM/TRF input: %s\n' "$rmtrfin" >&2
    exit 1
  fi
  if [ ! -s "$rmtrfin" ]; then
    : > rm.out
    : > trf.out
    : > rm_trf.s.bed
    exit 0
  fi
  cat "$rmtrfin" |bedtools sort |bedtools merge >rm_in.mer
  awk 'OFS="\t"{if ($2 == 0) $2 = 1}1' rm_in.mer > temp && mv temp rm_in.mer
  [ -f rm_in.new.fa ] && rm rm_in.new.fa
  [ -f newid ] && rm newid
  id=0
  while IFS=$'\t' read -r col1 col2 col3
  do
  id=$((id + 1))
  samtools faidx  $FA "$col1":"$col2"-"$col3" |sed "1s/.*/>$id/">>rm_in.new.fa
  echo -e $col1":"$col2"-"$col3"\t"$id >> newid
  done < rm_in.mer
  samtools faidx rm_in.new.fa
  RepeatMasker -s -xsmall -e ncbi -species human -dir otherRM rm_in.new.fa -pa "${OMP_NUM_THREADS:-5}"
  RM2Bed.py -d otherRM otherRM/rm_in.new.fa.out
  trf rm_in.new.fa  2 7 7 80 10 50 500 -h -l 20 -ngs >rm_in.new.dat
  python ${script}trf2bed.py --i rm_in.new.dat --o rm_in.new.trf.bed
  
 cat newid|tr ":" "\t" |less -S >allcor.id


  Rscript -e 'library(data.table)
  rmdf<-fread("./otherRM/rm_in.new.fa_rm.bed",header=FALSE)
  trf<-fread("rm_in.new.trf.bed",header=TRUE)
id=fread("allcor.id",header=FALSE)
  colnames(id)=c("sam","s_e","chaname")
 
if (nrow(rmdf) != 0) {
    rmdf<-rmdf[,c(1,2,3,4,7,8)]
    colnames(rmdf)=c("chaname","s","e","r1","r2","r3")
    end<-merge(rmdf,id,by="chaname",all.x = TRUE)
  end$sinit <- sapply(strsplit(as.character(end$s_e), "-"), `[`, 1)
  end$sinit <- sapply(strsplit(as.character(end$s_e), "-"), function(x) as.integer(x[1]))
  end$ns=end$s+end$sinit
  end$ne=end$e+end$sinit
  end<-end[,c("sam","ns","ne","r1","r2","r3")]
  fwrite(end, "rm.out", sep = "\t", col.names = FALSE)
}else{file.create("rm.out")}

if (nrow(trf) != 0) {
    print("trf is empty")
    trf<-trf[,c(1,2,3)]
    colnames(trf)=c("chaname","s","e")
    end<-merge(trf,id,by="chaname",all.x = TRUE)
  end$sinit <- sapply(strsplit(as.character(end$s_e), "-"), `[`, 1)
  end$sinit <- sapply(strsplit(as.character(end$s_e), "-"), function(x) as.integer(x[1]))
  end$ns=end$s+end$sinit
  end$ne=end$e+end$sinit
  end<-end[,c("sam","ns","ne")]
  fwrite(end, "trf.out", sep = "\t", col.names = FALSE)
}else{file.create("trf.out")}
'
  cat trf.out <(cat rm.out|cut -f 1-3) >rm_trf.s.bed


  



  # bash /home/jmhan/pangenome/WGSfea/allW/APG3allW/scripts/endfilt.sh rm.out rm_trf.s.bed filin.bed filin.bedend