# Simple LDSC (IRWLS, 2 passes) to estimate the intercept of each external HDL input, plus a UKB control.
# Used to undo GC over-correction (GIANT SE.2gc) before HDL: Z / sqrt(intercept).
.libPaths(c("/path/to/work/Rlib", .libPaths()))
suppressMessages(library(data.table))
LDd <- "/path/to/eur_w_ld_chr"
E <- "/path/to/work/ext"
ld <- rbindlist(lapply(1:22, function(c) fread(cmd = sprintf("zcat %s/%d.l2.ldscore.gz", LDd, c), select = c("SNP","L2"))))
M <- sum(sapply(1:22, function(c) scan(sprintf("%s/%d.l2.M_5_50", LDd, c), quiet = TRUE)))
cat("LD score SNPs:", nrow(ld), " M_5_50:", M, "\n")
ldsc <- function(d) {
  x <- merge(as.data.table(d), ld, by = "SNP")
  x <- x[is.finite(Z) & Z^2 < 80 & L2 > 0]
  x[, chi2 := Z^2]; Nbar <- mean(x$N)
  w <- 1 / pmax(x$L2, 1)
  for (it in 1:3) {
    f <- lm(chi2 ~ I(N * L2 / M), data = x, weights = w)
    h2 <- coef(f)[2]; int <- coef(f)[1]
    pred <- pmax(int + x$N * h2 * x$L2 / M, 1e-3)
    w <- 1 / (pmax(x$L2, 1) * 2 * pred^2)
  }
  c(n_snp = nrow(x), mean_chi2 = mean(x$chi2), intercept = unname(int), h2 = unname(h2), Nbar = Nbar)
}
fs <- list.files(file.path(E, "hdl"), "\\.hdl\\.rds$", full.names = TRUE)
fs <- c(fs, "/path/to/sumstats/21001_male.hdl.rds",
        "/path/to/sumstats/50_female.hdl.rds")
res <- t(sapply(fs, function(f) ldsc(readRDS(f))))
rownames(res) <- sub("\\.hdl\\.rds$", "", basename(fs))
print(round(res, 4))
write.csv(data.frame(file = rownames(res), res), file.path(E, "ldsc_intercepts.csv"), row.names = FALSE)
