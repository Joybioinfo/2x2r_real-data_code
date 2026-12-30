# For one trait x sex: standardised b/se/Z/N at the union of all instrument SNPs (same transformation as s3_mr.R)
W <- "/path/to/work"
H <- "/path/to/sumstats"
.libPaths(c(file.path(W, "Rlib"), .libPaths())); suppressMessages(library(data.table))
jobs <- fread(file.path(W, "mr_all/extract_jobs.txt"), header = FALSE)
id <- as.integer(Sys.getenv("SGE_TASK_ID")); trait <- jobs$V1[id]; sex <- jobs$V2[id]
u <- readRDS(file.path(W, "mr_all/iv_union.rds"))
snp <- readRDS(file.path(H, "50_male.hdl.rds"))$SNP
maf <- readRDS(file.path(W, "mr/ref/maf.rds")); p_ref <- maf$MAF[match(snp, maf$SNP)]
g <- readRDS(file.path(H, sprintf("%s_%s.hdl.rds", trait, sex))); stopifnot(identical(g$SNP, snp))
i <- match(u, snp); v <- 2 * p_ref[i] * (1 - p_ref[i]) * (g$N[i] + g$Z[i]^2)
dir.create(file.path(W, "mr_all/ext"), showWarnings = FALSE)
saveRDS(data.table(SNP = u, b = g$Z[i] / sqrt(v), se = 1 / sqrt(v), Z = g$Z[i], N = g$N[i]),
        file.path(W, "mr_all/ext", sprintf("%s_%s.rds", trait, sex)))
