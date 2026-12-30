# Null simulation, step0a: sum the step0g partial genetic values, split individuals into the two V01 cohorts,
# draw error columns, save centered per-cohort Y matrices [genetic | error] and their covariances,
# plus the realized full-sample genetic covariance of each replicate. Deletes g_part afterwards
# unless KEEP_GPART=1.
source("/path/to/scripts/null_simulation/common.R")

df <- load_subpiece_meta()
n_task_g <- ceiling(nrow(df) / SUBS_PER_TASK_G)
fs <- vapply(seq_len(n_task_g), gpart_file, character(1))
if (!all(file.exists(fs))) stop("missing step0g outputs: ", paste(which(!file.exists(fs)), collapse = ","))

G <- NULL; seen <- integer(0)
for (f in fs) {
    p <- readRDS(f)
    if (!identical(colnames(p$G), gcols_all)) stop("column mismatch in ", f)
    seen <- c(seen, p$subs)
    if (is.null(G)) G <- p$G else G <- G + p$G
    rm(p); gc()
}
if (!identical(sort(seen), seq_len(nrow(df)))) stop("subpieces covered by step0g != 1..", nrow(df))
n <- nrow(G)
cat("individuals:", n, "| genetic columns:", ncol(G), "\n")

# realized full-sample covariance of the 4 genetic columns, per replicate
CG_r <- lapply(seq_len(R_REPS), function(r) {
    m <- cov(G[, gcols_rep(r)]); dimnames(m) <- list(GTYPES, GTYPES); m })
rg_base <- sapply(CG_r, function(m) cov2cor(m)[1, 2])
cat("realized rg (base X, base Y): mean", round(mean(rg_base), 4), "sd", round(sd(rg_base), 4),
    "| mean var gXb:", signif(mean(sapply(CG_r, function(m) m[1, 1])), 4), "\n")

set.seed(SEED_SPLIT)
idx1 <- sort(sample.int(n, round(n * N_FRAC)))  # N_FRAC = 0.5 gives the V01 split
idx2 <- setdiff(seq_len(n), idx1)
idx <- list(idx1, idx2)
v01_meta <- "/path/to/work/cohort_split/work/meta.rds"
if (N_FRAC == 0.5 && file.exists(v01_meta) && !identical(readRDS(v01_meta)$idx, idx)) stop("cohort split differs from V01")
cat("N_FRAC =", N_FRAC, "| cohort sizes:", length(idx1), length(idx2), "\n")

# within-cohort environmental correlation 0.5, as in V01 (does not enter cross-cohort rG12/rG21)
L <- chol(matrix(c(1, 0.5, 0.5, 1), 2))
C <- list()
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
for (h in 1:2) {
    nh <- length(idx[[h]])
    set.seed(SEED_ERROR + h)
    E <- matrix(rnorm(nh * 2 * R_REPS), nh, 2 * R_REPS)
    for (r in seq_len(R_REPS)) E[, c(2 * r - 1, 2 * r)] <- E[, c(2 * r - 1, 2 * r)] %*% L
    colnames(E) <- ecols_all
    Y <- cbind(G[idx[[h]], ], E)
    rm(E)
    Y <- sweep(Y, 2, colMeans(Y))
    C[[h]] <- crossprod(Y) / nh  # population covariance, matches step1 scaling
    save_atomic(Y, file.path(work_dir, paste0("Y_h", h, ".rds")), compress = FALSE)
    cat("cohort", h, ": n =", nh, " columns =", ncol(Y), "\n")
    rm(Y); gc()
}

meta <- list(idx = idx, n = sapply(idx, length), CG_r = CG_r, C = C, R_REPS = R_REPS,
             seed_b = SEED_B, seed_split = SEED_SPLIT, seed_error = SEED_ERROR + 1:2, created = Sys.time())
save_atomic(meta, file.path(work_dir, "meta.rds"))
if (Sys.getenv("KEEP_GPART") != "1") { unlink(fs); cat("deleted step0g partial files\n") }
cat("done\n")
