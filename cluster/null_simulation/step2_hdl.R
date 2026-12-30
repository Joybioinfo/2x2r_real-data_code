# Null simulation, step2: for one (setting, replicate chunk), build the 4 GWAS (X1, Y1, X2, Y2) from step1
# output, run HDL.rg(N0 = 0, jackknife.df = TRUE) for rG12 = X1 x Y2 and rG21 = X2 x Y1,
# and compute the covariance-corrected Delta test. One output file per replicate (resumable).
# Each replicate uses its own effect vectors (4 genetic columns) and error columns.
# Env overrides: SETTING (1-5) and REPS (e.g. "1,2") for pilots; otherwise from SGE_TASK_ID.
library(HDL)
source("/path/to/scripts/null_simulation/common.R")
source("/path/to/scripts/null_simulation/xrg_cov_from_jackknife.R")
cat("R", R.version.string, "| HDL", as.character(packageVersion("HDL")), "\n")

meta <- readRDS(file.path(work_dir, "meta.rds"))

# ---- settings: coefficient vectors over the 4 per-replicate genetic types (gXb, gYb, gXr, gYr)
hpX <- function(hp) { w <- w_of_hp(hp); setNames(c(w, 0, 1 - w, 0), GTYPES) }
hpY <- function(hp) { w <- w_of_hp(hp); setNames(c(0, w, 0, 1 - w), GTYPES) }
cor_sig <- function(a, b, S) drop(a %*% S %*% b) / sqrt(drop(a %*% S %*% a) * drop(b %*% S %*% b))
# S4: Y = gX + t gY with parameter-level rg(X, Y) = 0.9 (t fixed from SIG_BASE, about 0.776)
t_hi <- uniroot(function(t) cor_sig(hpX(0.5), hpX(0.5) + t * hpY(0.5), SIG_PAR) - 0.9, c(0, 10))$root
settings <- list(
    S1 = list(desc = "omega=1, rg=0.5, h2=0.2",
              X1 = hpX(0.50), Y1 = hpY(0.50), X2 = hpX(0.50), Y2 = hpY(0.50), h2 = 0.2),
    S2 = list(desc = "omega~0.92 (hp0.47), h2=0.2",
              X1 = hpX(0.50), Y1 = hpY(0.50), X2 = hpX(0.47), Y2 = hpY(0.47), h2 = 0.2),
    S3 = list(desc = "omega~0.71 (hp0.45), h2=0.2",
              X1 = hpX(0.50), Y1 = hpY(0.50), X2 = hpX(0.45), Y2 = hpY(0.45), h2 = 0.2),
    S4 = list(desc = sprintf("omega=1, rg=0.9 (Y = gX + %.3f gY), h2=0.2", t_hi),
              X1 = hpX(0.50), Y1 = hpX(0.50) + t_hi * hpY(0.50),
              X2 = hpX(0.50), Y2 = hpX(0.50) + t_hi * hpY(0.50), h2 = 0.2),
    S5 = list(desc = "omega=1, rg=0.5, h2=0.05",
              X1 = hpX(0.50), Y1 = hpY(0.50), X2 = hpX(0.50), Y2 = hpY(0.50), h2 = 0.05)
)
n_chunks <- ceiling(R_REPS / CHUNK_SIZE)

truth_of <- function(st, S, prefix) {
    x <- c(rG12 = cor_sig(st$X1, st$Y2, S), rG21 = cor_sig(st$X2, st$Y1, S),
           rG11 = cor_sig(st$X1, st$Y1, S), rG22 = cor_sig(st$X2, st$Y2, S),
           omegaX = cor_sig(st$X1, st$X2, S), omegaY = cor_sig(st$Y1, st$Y2, S))
    x["delta"] <- x["rG12"] - x["rG21"]
    setNames(x, paste0(prefix, names(x)))
}

task <- as.integer(Sys.getenv("SGE_TASK_ID", "1"))
s <- if (nzchar(Sys.getenv("SETTING"))) as.integer(Sys.getenv("SETTING")) else (task - 1L) %/% n_chunks + 1L
reps <- if (nzchar(Sys.getenv("REPS"))) as.integer(strsplit(Sys.getenv("REPS"), ",")[[1]]) else {
    ch <- (task - 1L) %% n_chunks + 1L
    ((ch - 1L) * CHUNK_SIZE + 1L):min(ch * CHUNK_SIZE, R_REPS)
}
st <- settings[[s]]
out_dir <- file.path(res_dir, names(settings)[s])
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_file <- function(r) file.path(out_dir, sprintf("rep%03d.rds", r))
reps <- reps[!file.exists(out_file(reps))]
cat("setting", names(settings)[s], "(", st$desc, ") reps:", reps, "\n")
if (!length(reps)) quit(save = "no")
grp <- unique(group_of_rep(reps))
if (length(grp) != 1) stop("a chunk must lie within one replicate group")
truth_par <- truth_of(st, SIG_PAR, "true_")
print(round(truth_par, 5))

# ---- load Z columns of this replicate group for both cohorts
df <- load_subpiece_meta()
Zh <- list(); snp <- NULL
for (h in 1:2) {
    blocks <- vector("list", nrow(df))
    for (i in seq_len(nrow(df))) {
        blocks[[i]] <- readRDS(z_file(h, i, paste0("g", grp)))
        if (h == 1) snp <- c(snp, readRDS(z_file(h, i, "snp"))$snp)
    }
    Zh[[h]] <- do.call(rbind, blocks)
    rm(blocks)
}
cat("SNPs:", length(snp), "\n")

# alleles: X0 colnames are "<rsID>_<counted allele>"; A2 from the LD reference .bim files
snp_id <- sub("_[^_]*$", "", snp)
A1 <- sub("^.*_", "", snp)
bim <- do.call(rbind, lapply(list.files(LD.path, pattern = "\\.bim$", full.names = TRUE),
                             function(f) read.table(f, stringsAsFactors = FALSE)[, c(2, 5, 6)]))
m <- match(snp_id, bim[, 1])
# 72 simulated SNPs are absent from the LD reference; drop them (HDL uses the overlap anyway)
keep <- !is.na(m)
if (!all(keep)) {
    cat("dropping", sum(!keep), "SNPs not in LD reference .bim\n")
    snp_id <- snp_id[keep]; A1 <- A1[keep]; m <- m[keep]
    Zh <- lapply(Zh, function(z) z[keep, , drop = FALSE])
}
A2 <- ifelse(A1 == bim[m, 2], bim[m, 3], bim[m, 2])
if (any(A1 != bim[m, 2] & A1 != bim[m, 3])) stop("allele mismatch with .bim")

# coefficient vector over this replicate's 4 genetic columns
make_gwas <- function(h, coef, r, ecol, h2) {
    Ch <- meta$C[[h]]
    g <- gcols_rep(r)
    vg <- drop(coef %*% Ch[g, g] %*% coef)
    se <- sqrt(vg * (1 - h2) / (h2 * Ch[ecol, ecol]))
    cols <- c(g, ecol)
    a <- c(coef, se)
    sd_y <- sqrt(drop(a %*% Ch[cols, cols] %*% a))
    Z <- drop(Zh[[h]][, cols] %*% a) / Z_SCALE / sd_y
    data.frame(SNP = snp_id, A1 = A1, A2 = A2, N = meta$n[h], Z = Z, stringsAsFactors = FALSE)
}

for (r in reps) {
    t0 <- Sys.time()
    e <- ecols_rep(r)
    truth_real <- truth_of(st, meta$CG_r[[r]], "real_")
    gX1 <- make_gwas(1, st$X1, r, e[1], st$h2); gY1 <- make_gwas(1, st$Y1, r, e[2], st$h2)
    gX2 <- make_gwas(2, st$X2, r, e[1], st$h2); gY2 <- make_gwas(2, st$Y2, r, e[2], st$h2)
    res12 <- HDL.rg(gX1, gY2, LD.path, N0 = 0, jackknife.df = TRUE)
    res21 <- HDL.rg(gX2, gY1, LD.path, N0 = 0, jackknife.df = TRUE)
    h2_of <- function(res, k) tryCatch(res$estimates.df[k, 1], error = function(e) NA_real_)
    out <- cbind(setting = names(settings)[s], rep = r, t(truth_par), t(truth_real),
                 xrg_cov_from_jackknife(res12, res21),
                 h2_X1 = h2_of(res12, 1), h2_Y2 = h2_of(res12, 2), h2_X2 = h2_of(res21, 1), h2_Y1 = h2_of(res21, 2))
    print(out)
    save_atomic(list(summary = out, pseudo12 = rg_pseudo(res12), pseudo21 = rg_pseudo(res21), desc = st$desc),
                out_file(r))
    cat(sprintf("rep %d done in %.1f min\n", r, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
