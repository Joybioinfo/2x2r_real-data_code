# Instruments for one trait x sex: HDL rds (Z, N) -> standardised b/se, P < 5e-8, clump r2 < 0.001 / 10 Mb
W <- "/path/to/work"
H <- "/path/to/sumstats"
.libPaths(c(file.path(W, "Rlib"), .libPaths()))
suppressMessages(library(data.table))
plink <- "plink"
args <- commandArgs(TRUE)
jobs <- fread(file.path(W, "mr_all/iv_jobs_add.txt"), header = FALSE)
id <- as.integer(Sys.getenv("SGE_TASK_ID", args[1]))
trait <- jobs$V1[id]; sex <- jobs$V2[id]

maf <- readRDS(file.path(W, "mr/ref/maf.rds"))   # SNP, CHR, A1ref, A2ref, MAF
g <- as.data.table(readRDS(file.path(H, sprintf("%s_%s.hdl.rds", trait, sex))))
g <- merge(g, maf, by = "SNP")
g <- g[!is.na(Z) & MAF > 0 & ((A1 == A1ref & A2 == A2ref) | (A1 == A2ref & A2 == A1ref))]
v <- 2 * g$MAF * (1 - g$MAF) * (g$N + g$Z^2)
g[, `:=`(b = Z / sqrt(v), se = 1 / sqrt(v), p = 2 * pnorm(-abs(Z)))]
g[, eaf := ifelse(A1 == A1ref, MAF, 1 - MAF)]
sig <- g[p < 5e-8]

out <- file.path(W, "mr/iv", sprintf("%s_%s.rds", trait, sex))
dir.create(dirname(out), showWarnings = FALSE)
if (nrow(sig) == 0) { saveRDS(sig[, .(SNP, CHR, A1, A2, eaf, b, se, p, N, Z)], out); quit(save = "no") }

tmp <- file.path(tempdir(), sprintf("%s_%s", trait, sex))
keep <- character(0)
for (c in unique(sig$CHR)) {
  fwrite(sig[CHR == c, .(SNP, P = pmax(p, 1e-300))], paste0(tmp, ".p"), sep = "\t")
  system2(plink, c("--bfile", file.path(W, sprintf("mr/ref/ref10k_chr%s", c)), "--clump", paste0(tmp, ".p"),
                   "--clump-p1 5e-8 --clump-p2 1 --clump-r2 0.001 --clump-kb 10000 --memory 3000 --out", tmp),
          stdout = FALSE, stderr = FALSE)
  cl <- paste0(tmp, ".clumped")
  if (file.exists(cl)) { keep <- c(keep, fread(cl)$SNP); file.remove(cl) }
}
saveRDS(sig[SNP %in% keep, .(SNP, CHR, A1, A2, eaf, b, se, p, N, Z)], out)
cat(trait, sex, "sig", nrow(sig), "clumped", length(keep), "\n")
