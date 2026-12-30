# Null simulation, step1: per subpiece and cohort, Z-scale cross-products of genotypes with every Y column.
# Stored value for column c: sqrt(n_h) * cov(x, y_c) / sd(x)  (integer, x Z_SCALE).
# For y = Y a:  Z_y = (stored %*% a) / sd(y),  sd(y)^2 = a' C_h a   (done in step2).
# Files per subpiece and cohort: _snp (SNP ids, sd) and _g1.._g4 (genetic + error columns of one
# replicate group). Resumable: subpieces whose output files all exist are skipped.
source("/path/to/scripts/null_simulation/common.R")

task <- as.integer(Sys.getenv("SGE_TASK_ID", "1"))
df <- load_subpiece_meta()
subs <- subs_of_task(task, SUBS_PER_TASK, nrow(df))
meta <- readRDS(file.path(work_dir, "meta.rds"))
for (h in 1:2) dir.create(file.path(z_dir, paste0("h", h)), recursive = TRUE, showWarnings = FALSE)

parts <- c("snp", paste0("g", seq_len(n_groups)))
done <- function(i) all(file.exists(unlist(lapply(1:2, function(h) z_file(h, i, parts)))))
subs <- subs[!vapply(subs, done, logical(1))]
if (!length(subs)) { cat("all done\n"); quit(save = "no") }

Ys <- lapply(1:2, function(h) readRDS(file.path(work_dir, paste0("Y_h", h, ".rds"))))
gc_list <- lapply(seq_len(n_groups), group_cols)

for (i in subs) {
    t0 <- Sys.time()
    X <- load_genotype(df, i)
    if (nrow(X) != sum(meta$n)) stop("genotype rows ", nrow(X), " != ", sum(meta$n))
    snp <- colnames(X)
    for (h in 1:2) {
        Xh <- X[meta$idx[[h]], , drop = FALSE]
        nh <- nrow(Xh)
        mx <- colMeans(Xh)
        sx <- sqrt(colMeans(Xh * Xh) - mx^2)
        Z <- sqrt(nh) * (crossprod(Xh, Ys[[h]]) / nh) / sx
        rm(Xh)
        Zi <- round(Z * Z_SCALE); storage.mode(Zi) <- "integer"; rm(Z)
        for (g in seq_len(n_groups)) save_atomic(Zi[, gc_list[[g]], drop = FALSE], z_file(h, i, paste0("g", g)))
        save_atomic(list(snp = snp, sx = sx), z_file(h, i, "snp"))  # written last: marks the subpiece done
        rm(Zi); gc()
    }
    rm(X); gc()
    cat(sprintf("subpiece %d (chr%s.%s.%s, %d SNPs) done in %.1f min\n", i, df$chr[i], df$piece[i],
                df$subpiece[i], df$nsnps[i], as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
