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

# 定义一个安全加法函数：只有数值不是 -1/-2 时才加，否则保持不变
safe_add <- function(x, add_val) {
  ifelse(x %in% c(-1, -2), x, x + add_val)
}

# 开始计算（直接覆盖原列，也可以改成新列名）
data$A_sam_s <- safe_add(data$A_sam_s, data$chrom_s)
data$A_sam_e <- safe_add(data$A_sam_e, data$chrom_s)
data$B_sam_s <- safe_add(data$B_sam_s, data$chrom_s)
data$B_sam_e <- safe_add(data$B_sam_e, data$chrom_s)


data[data$A_key==-1,]$A_sam_e=data[data$A_key==-1,]$chrom_s
data[data$B_key==-2]$B_sam_s=data[data$B_key==-2,]$chrom_e
data$samlen=data$B_sam_s-data$A_sam_e

##data[data$V6>data$V10,]
##data[data$V8>data$V12,] 这俩要看看为什么

# 条件1：ID_name_len 不等于 samlen
cond1 <- data$ID_name_len != data$samlen
# 条件2：A_start >= B_start
cond2 <- data$A_start >= data$B_start
# 条件3：A_sam_s >= B_sam_s
cond3 <- data$A_sam_s >= data$B_sam_s
# ----------------------
# 低置信：三个条件 全部满足
# ----------------------
low_conf <- data[cond1 | cond2 | cond3, ]
# ----------------------
# 高置信：三个条件 全部不满足
# ----------------------
high_conf <- data[!cond1 & !cond2 & !cond3, ]





# 加载包（如果没装过，先运行：install.packages("dplyr")）
library(dplyr)
# 生成你需要的结果表
# 生成结果：计算 min/max 时 忽略 -1 和 -2
low_conf_result <- low_conf %>%
  rowwise() %>%  # 按行计算（必须加）
  mutate(
    # 位置四列：排除 -1、-2 后取最小/最大
    pos_min = min(
      c(A_start, A_end, B_start, B_end)[c(A_start, A_end, B_start, B_end) >= 0],
      na.rm = TRUE
    ),
    pos_max = max(
      c(A_start, A_end, B_start, B_end)[c(A_start, A_end, B_start, B_end) >= 0],
      na.rm = TRUE
    ),
    # sam四列：排除 -1、-2 后取最小/最大
    sam_min = min(
      c(A_sam_s, A_sam_e, B_sam_s, B_sam_e)[c(A_sam_s, A_sam_e, B_sam_s, B_sam_e) >= 0],
      na.rm = TRUE
    ),
    sam_max = max(
      c(A_sam_s, A_sam_e, B_sam_s, B_sam_e)[c(A_sam_s, A_sam_e, B_sam_s, B_sam_e) >= 0],
      na.rm = TRUE
    )
  ) %>%
  ungroup() %>%  # 取消按行
  # 保留你需要的列
  select(chr, pos_min, pos_max, chrom, sam_min, sam_max)

num_cols <- c("pos_min", "pos_max", "sam_min", "sam_max")
# 筛选：仅当所有数字列都是有限数时才保留该行
clean_df <- low_conf_result[apply(low_conf_result[, num_cols], 1, function(x) all(is.finite(x))), ]
fwrite(clean_df,"low_confi.bed",sep="\t")
fwrite(high_conf[,c("chr","A_end","B_start","chrom","A_sam_e","B_sam_s","anno","ID_name")],"high_confi.bed",sep="\t")

