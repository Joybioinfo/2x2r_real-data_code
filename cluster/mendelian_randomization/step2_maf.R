W <- "/path/to/work"
.libPaths(c(file.path(W, "Rlib"), .libPaths())); library(data.table)
f <- rbindlist(lapply(1:22, function(c) fread(file.path(W, sprintf("mr/ref/ref10k_chr%d.frq", c)))))
f <- f[!duplicated(SNP) & !SNP %in% SNP[duplicated(SNP)]]
saveRDS(f[, .(SNP, CHR, A1ref = A1, A2ref = A2, MAF)], file.path(W, "mr/ref/maf.rds"))
cat(nrow(f), "SNPs with MAF\n")
