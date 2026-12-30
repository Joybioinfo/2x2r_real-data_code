# IVW MR for all QC-passed pairs (21,911): trait1 -> trait2 and trait2 -> trait1, each in both cross-sex designs
# (exposure male / outcome female, exposure female / outcome male). Same instruments, transformation and mr_ivw as s3_mr.R.
W <- "/path/to/work"
.libPaths(c(file.path(W, "Rlib"), .libPaths())); suppressMessages({ library(data.table); library(TwoSampleMR) })
pairs <- fread(file.path(W, "mr_all/all_pairs.tsv"), colClasses = "character")
tr <- unique(c(pairs$trait1, pairs$trait2))
ext <- new.env(); iv <- new.env()
for (t in tr) for (s in c("male", "female")) {
  k <- paste(t, s); ext[[k]] <- readRDS(file.path(W, "mr_all/ext", sprintf("%s_%s.rds", t, s)))
  iv[[k]] <- readRDS(file.path(W, "mr/iv", sprintf("%s_%s.rds", t, s)))$SNP
}
run <- function(e, o, es, os) {
  x <- ext[[paste(e, es)]]; y <- ext[[paste(o, os)]]; i <- match(iv[[paste(e, es)]], x$SNP)
  ok <- !is.na(i) & !is.na(y$b[i]) & !is.na(y$se[i]); i <- i[ok]
  if (length(i) < 3) return(list(nsnp = length(i), b_ivw = NA_real_, se_ivw = NA_real_, p_ivw = NA_real_))
  r <- mr_ivw(x$b[i], y$b[i], x$se[i], y$se[i]); list(nsnp = length(i), b_ivw = r$b, se_ivw = r$se, p_ivw = r$pval)
}
out <- vector("list", nrow(pairs) * 4); k <- 0
for (j in seq_len(nrow(pairs))) {
  a <- pairs$trait1[j]; b <- pairs$trait2[j]
  for (d in list(c(a, b, "trait1_to_trait2"), c(b, a, "trait2_to_trait1")))
    for (ss in list(c("male", "female"), c("female", "male"))) {
      k <- k + 1
      out[[k]] <- c(list(trait1 = a, trait2 = b, direction = d[3], exposure = d[1], outcome = d[2], exp_sex = ss[1], out_sex = ss[2]),
                    tryCatch(run(d[1], d[2], ss[1], ss[2]), error = function(e) list(nsnp = NA_integer_, b_ivw = NA_real_, se_ivw = NA_real_, p_ivw = NA_real_)))
    }
}
d <- rbindlist(out); d[, q_ivw := p.adjust(p_ivw, "BH")]
fwrite(d, file.path(W, "results/mr_ivw_cross_sex.csv"))
print(d[, .(rows = .N, tested = sum(!is.na(p_ivw)), q05 = sum(q_ivw < 0.05, na.rm = TRUE), p05 = sum(p_ivw < 0.05, na.rm = TRUE))])
