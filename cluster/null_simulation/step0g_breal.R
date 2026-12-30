# Null simulation, step0g: draw per-replicate effect vectors for this task's subpieces and accumulate the
# partial genetic values sum_i X_i B_i (n x 4R). One output file per task (resumable, atomic).
# Env override for testing: SUBS (e.g. "1,2") runs only those subpieces and writes to g_part/test_*.rds.
source("/path/to/scripts/null_simulation/common.R")
dir.create(gpart_dir, recursive = TRUE, showWarnings = FALSE)

task <- as.integer(Sys.getenv("SGE_TASK_ID", "1"))
df <- load_subpiece_meta()
M <- sum(df$nsnps)
test_subs <- Sys.getenv("SUBS")
if (nzchar(test_subs)) {
    subs <- as.integer(strsplit(test_subs, ",")[[1]])
    out <- file.path(gpart_dir, sprintf("test_%s.rds", paste(subs, collapse = "_")))
} else {
    subs <- subs_of_task(task, SUBS_PER_TASK_G, nrow(df))
    out <- gpart_file(task)
}
if (file.exists(out)) { cat("exists:", out, "\n"); quit(save = "no") }
cat("task", task, "| subpieces", min(subs), "-", max(subs), "| M =", M, "| columns =", 4 * R_REPS, "\n")

G <- NULL
for (i in subs) {
    t0 <- Sys.time()
    X <- load_genotype(df, i)
    B <- draw_b_subpiece(i, ncol(X), M)
    Gi <- X %*% B
    rm(X, B)
    if (is.null(G)) G <- Gi else G <- G + Gi
    rm(Gi); gc()
    cat(sprintf("subpiece %d (chr%s.%s.%s, %d SNPs) done in %.1f min\n", i, df$chr[i], df$piece[i],
                df$subpiece[i], df$nsnps[i], as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
if (anyNA(G)) stop("NA in genetic values")
cat("n =", nrow(G), "| mean var of base X columns:",
    signif(mean(apply(G[, grep("^gXb_", colnames(G))[1:5], drop = FALSE], 2, var)), 4), "\n")
save_atomic(list(task = task, subs = subs, G = G), out, compress = FALSE)
cat("saved", out, "\n")
