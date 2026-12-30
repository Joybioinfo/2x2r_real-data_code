# calibration of the Delta = rG12 - rG21 test under a true null, with breal redrawn
# in every replicate (random-effects calibration).
# Shared paths and constants for step0g / step0a / step1 / step2 / step3.
#
# Differences from V01 (261013_v01):
# - Each replicate r has its own effect vectors: b_base,r ~ N(0, SIG_BASE / M), b_rand,r ~ N(0, SIG_RAND / M)
#   (two effect vectors); hp vectors are w * b_base + (1 - w) * b_rand.
# - Genetic values X b need a pass over the genotypes (step0g) before X'Y (step1).
# - 4 genetic columns + 2 error columns per replicate; Z files grouped by replicate group.

v01b_root <- Sys.getenv("V01B_ROOT", "/path/to/work/null_simulation")
if (nzchar(Sys.getenv("N_FRAC"))) N_FRAC_ENV <- as.numeric(Sys.getenv("N_FRAC"))
sim_root  <- "/path/to/simulation_metadata"
geno_root <- "/path/to/ukb_genotypes"
LD.path   <- "/path/to/hdl_reference/UKB_imputed_SVD_eigen99_extraction/"
work_dir  <- file.path(v01b_root, "work")
gpart_dir <- file.path(work_dir, "g_part")
z_dir     <- file.path(work_dir, "z")
res_dir   <- file.path(v01b_root, "results")

R_REPS     <- 200L   # replicates per setting (all settings share the replicate's b and error draws)
GROUP_SIZE <- 50L    # replicates per stored column group (step1 output files)
CHUNK_SIZE <- 10L    # replicates per step2 array task
Z_SCALE    <- 1e4    # Z stored as integer round(Z * Z_SCALE)
SUBS_PER_TASK_G <- 8L   # subpieces per step0g task (544 -> 68 tasks; ~22 min)
SUBS_PER_TASK   <- 4L   # subpieces per step1 task  (544 -> 136 tasks; ~33 min per subpiece expected)

SEED_B     <- 20261017L        # step0g: set.seed(SEED_B + subpiece id)
SEED_SPLIT <- 20261013L        # same cohort split as V01
N_FRAC     <- if (exists("N_FRAC_ENV")) N_FRAC_ENV else 0.5  # share of individuals in cohort 1 (V01c N-asymmetry uses the UKB male share)
SEED_ERROR <- 20261017L + 100L # step0a: + cohort index

# effect-size covariance (x 1/M)
SIG_BASE <- matrix(c(0.5, 0.25, 0.25, 0.5), 2)  # rg 0.5
SIG_RAND <- matrix(c(0.5, 0.20, 0.20, 0.5), 2)  # rg 0.4
w_of_hp  <- function(hp) 10 * (hp - 0.4)        # hp0.50 -> 1, hp0.47 -> 0.7, hp0.45 -> 0.5

# per-replicate genetic columns: base X, base Y, rand X, rand Y
GTYPES <- c("gXb", "gYb", "gXr", "gYr")
gcols_rep <- function(r) paste0(rep(GTYPES, length(r)), "_r", rep(r, each = 4))
ecols_rep <- function(r) paste0(rep(c("eX", "eY"), length(r)), "_r", rep(r, each = 2))
gcols_all <- gcols_rep(seq_len(R_REPS))
ecols_all <- ecols_rep(seq_len(R_REPS))
group_of_rep <- function(r) (r - 1L) %/% GROUP_SIZE + 1L
n_groups <- ceiling(R_REPS / GROUP_SIZE)
reps_of_group <- function(g) ((g - 1L) * GROUP_SIZE + 1L):min(g * GROUP_SIZE, R_REPS)
group_cols <- function(g) c(gcols_rep(reps_of_group(g)), ecols_rep(reps_of_group(g)))

load_subpiece_meta <- function() {
    e <- new.env()
    load(file.path(sim_root, "meta/nsnps_subpiece_df.rda"), envir = e)
    e$nsnps_subpiece_df
}
subs_of_task <- function(task, per, n) ((task - 1L) * per + 1L):min(task * per, n)
gpart_file <- function(task) file.path(gpart_dir, sprintf("task%02d.rds", task))
z_file <- function(h, i, part) file.path(z_dir, paste0("h", h), sprintf("sub%03d_%s.rds", i, part))

# effect vectors for subpiece i, all replicates: nsnps x (4 * R_REPS), columns gcols_all.
# Deterministic given (SEED_B, i, R_REPS, M), so it can be regenerated for checks.
draw_b_subpiece <- function(i, nsnps, M) {
    set.seed(SEED_B + i)
    E <- matrix(rnorm(nsnps * 4 * R_REPS), nsnps, 4 * R_REPS)
    Lb <- chol(SIG_BASE / M); Lr <- chol(SIG_RAND / M)
    for (r in seq_len(R_REPS)) {
        j <- 4 * (r - 1) + 1:4
        E[, j[1:2]] <- E[, j[1:2]] %*% Lb
        E[, j[3:4]] <- E[, j[3:4]] %*% Lr
    }
    colnames(E) <- gcols_all
    E
}

# parameter-level covariance of the 4 per-replicate effect types (x 1/M, same for every r)
SIG_PAR <- matrix(0, 4, 4, dimnames = list(GTYPES, GTYPES))
SIG_PAR[1:2, 1:2] <- SIG_BASE
SIG_PAR[3:4, 3:4] <- SIG_RAND

load_genotype <- function(df, i) {
    f <- file.path(geno_root, paste0("chr", df$chr[i]),
                   paste0("ukb_chr", df$chr[i], ".", df$piece[i], ".", df$subpiece[i], "_n336000.sim.RData"))
    e <- new.env(); load(f, envir = e)
    X <- e$X0
    if (ncol(X) < df$nsnps[i]) stop("X0 cols < nsnps in ", f)
    if (ncol(X) != df$nsnps[i]) X <- X[, seq_len(df$nsnps[i]), drop = FALSE]
    X
}

save_atomic <- function(obj, file, ...) {
    tmp <- paste0(file, ".tmp")
    saveRDS(obj, tmp, ...)
    invisible(file.rename(tmp, file))
}
