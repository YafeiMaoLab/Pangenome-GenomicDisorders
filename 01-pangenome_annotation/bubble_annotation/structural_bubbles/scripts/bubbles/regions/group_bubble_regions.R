library(dplyr)
dat <- read.delim("WGS_bubble_APG_filt.txt", fill = TRUE, header = FALSE)
colnames(dat) <- c("chr","s","e","c4","v5","v6","c7","g8","g9","c10")
res <- dat %>%
  group_by(g8, g9) %>%
  summarise(
    chr= first(chr),
    min_s = min(s),
    max_e = max(e),
    v5 = first(v6),
    v6 = first(c7),
    .groups = "drop"
  )
out <- res[, c("chr", "min_s", "max_e", "v5", "v6")]
write.table(out, file = "WGS_bubble_APG_filt.END", sep = "\t", quote = FALSE, row.names = FALSE,col.names = FALSE)
