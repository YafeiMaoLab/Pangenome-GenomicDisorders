library(data.table)
args <- commandArgs(trailingOnly = TRUE)
seqlen_df <- args[1]
read_input <- function(path, columns) {
    if (!file.exists(path)) stop(paste("Missing input:", path))
    if (file.info(path)$size == 0) {
        result <- as.data.table(replicate(columns, logical(0), simplify=FALSE))
        setnames(result, paste0("V", seq_len(columns)))
        return(result)
    }
    result <- fread(path, header=FALSE)
    if (ncol(result) != columns) stop(sprintf("%s: expected %d columns, got %d", path, columns, ncol(result)))
    result
}
data <- read_input("test.seq.in", 14)
DEL <- read_input("test.del.in", 16)
seqlen <- fread(seqlen_df, header=FALSE)
if (ncol(seqlen) < 6) stop("Sequence index must have at least 6 columns")
seqlen <- seqlen[, c("V1", "V2", "V6"), with=FALSE]
colnames(seqlen) <- c("ID_name", "ID_name_len", "chr")
split_ids <- function(values, positions) {
    if (length(values) == 0) return(as.data.table(matrix(character(), nrow=0, ncol=length(positions))))
    parts <- strsplit(as.character(values), "@| |>")
    if (any(lengths(parts) < max(positions))) stop("Malformed sample/path ID in TE input")
    as.data.table(do.call(rbind, lapply(parts, function(x) x[positions])))
}
data <- cbind(data, split_ids(data$V1, 2:7))
colnames(data) <- c("ID","gap_start","gap_end","A_key","B_key","A_start","A_end","A_sam_s","A_sam_e","B_start","B_end","B_sam_s","B_sam_e","chr","ID_name","sam","hap","chrom","chrom_s","chrom_e")
if (nrow(DEL) > 0) {
    deldata <- cbind(DEL, split_ids(DEL$V2, 1:5))
    colnames(deldata) <- c("x","P_name","gap_start","gap_end","B_key","A_key","B_start","B_end","B_sam_s","B_sam_e","A_start","A_end","A_sam_s","A_sam_e","anno","chr","sam","hap","chrom","chrom_s","chrom_e")
    data <- rbind(data, deldata, fill=TRUE)
} else {
    message("No deletion events in test.del.in; processing sequence events only")
    data[, anno := NA_character_]
}
data=merge(data, seqlen, by=c("chr","ID_name"), all.x=TRUE)
data$ID_name_len[is.na(data$ID_name_len)] <- 0
data$chrom_s <- as.numeric(data$chrom_s)
data$chrom_e <- as.numeric(data$chrom_e)
safe_add <- function(x, add_val) {
  ifelse(x %in% c(-1, -2), x, x + add_val)
}
data$A_sam_s <- safe_add(data$A_sam_s, data$chrom_s)
data$A_sam_e <- safe_add(data$A_sam_e, data$chrom_s)
data$B_sam_s <- safe_add(data$B_sam_s, data$chrom_s)
data$B_sam_e <- safe_add(data$B_sam_e, data$chrom_s)
data[data$A_key==-1,]$A_sam_e=data[data$A_key==-1,]$chrom_s
data[data$B_key==-2]$B_sam_s=data[data$B_key==-2,]$chrom_e
data$samlen=data$B_sam_s-data$A_sam_e
cond1 <- data$ID_name_len != data$samlen
cond2 <- data$A_start >= data$B_start
cond3 <- data$A_sam_s >= data$B_sam_s
low_conf <- data[cond1 | cond2 | cond3, ]
high_conf <- data[!cond1 & !cond2 & !cond3, ]
library(dplyr)
low_conf_result <- low_conf %>%
  rowwise() %>%
  mutate(
    pos_min = min(
      c(A_start, A_end, B_start, B_end)[c(A_start, A_end, B_start, B_end) >= 0],
      na.rm = TRUE
    ),
    pos_max = max(
      c(A_start, A_end, B_start, B_end)[c(A_start, A_end, B_start, B_end) >= 0],
      na.rm = TRUE
    ),
    sam_min = min(
      c(A_sam_s, A_sam_e, B_sam_s, B_sam_e)[c(A_sam_s, A_sam_e, B_sam_s, B_sam_e) >= 0],
      na.rm = TRUE
    ),
    sam_max = max(
      c(A_sam_s, A_sam_e, B_sam_s, B_sam_e)[c(A_sam_s, A_sam_e, B_sam_s, B_sam_e) >= 0],
      na.rm = TRUE
    )
  ) %>%
  ungroup() %>%
  select(chr, pos_min, pos_max, chrom, sam_min, sam_max)
num_cols <- c("pos_min", "pos_max", "sam_min", "sam_max")
clean_df <- low_conf_result[apply(low_conf_result[, num_cols], 1, function(x) all(is.finite(x))), ]
fwrite(clean_df,"low_confi.bed",sep="\t")
fwrite(high_conf[,c("chr","A_end","B_start","chrom","A_sam_e","B_sam_s","anno","ID_name")],"high_confi.bed",sep="\t")
