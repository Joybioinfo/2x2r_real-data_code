# Union of instrument SNPs over all 420 trait x sex, and the job list for s6_extract
W <- "/path/to/work"
.libPaths(c(file.path(W, "Rlib"), .libPaths())); suppressMessages(library(data.table))
pairs <- fread(file.path(W, "mr_all/all_pairs.tsv"), colClasses = "character")
jobs <- CJ(trait = unique(c(pairs$trait1, pairs$trait2)), sex = c("male", "female"))
f <- file.path(W, "mr/iv", sprintf("%s_%s.rds", jobs$trait, jobs$sex)); stopifnot(all(file.exists(f)))
u <- unique(unlist(lapply(f, function(x) readRDS(x)$SNP)))
saveRDS(u, file.path(W, "mr_all/iv_union.rds"))
fwrite(jobs, file.path(W, "mr_all/extract_jobs.txt"), sep = " ", col.names = FALSE)
cat(nrow(jobs), "trait x sex;", length(u), "instrument SNPs in union\n")
