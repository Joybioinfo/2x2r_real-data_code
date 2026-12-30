# Wald tests of the two one-sided templates with the joint jackknife covariance of all four correlations.
# Inputs (from /path/to/work/results/):
#   raw_jk/<t1>.male.<t2>.female.rds, raw_jk/<t1>.female.<t2>.male.rds         (cross-sex, N0 = 0)
#   raw_jk_within/<t1>.male.<t2>.male.rds, raw_jk_within/<t1>.female.<t2>.female.rds   (within-sex, default N0)
# Template A (trait1 stable): r12 = r22 and r21 = r11;  template B (trait2 stable): r12 = r11 and r21 = r22.
# chi2 (2 df) = d' S^-1 d with d the two differences and S their jackknife covariance (61 LD blocks).
suppressPackageStartupMessages(library(data.table))
V <- "/path/to/work"
A <- "/path/to/work/results"
x <- readRDS(file.path(V, "results/v03_realdata_pairs.rds"))
rg_pseudo <- function(res) { jk <- res$jackknife.df; suppressWarnings(jk["Genetic_Covariance", ] / sqrt(jk["Heritability_1", ] * jk["Heritability_2", ])) }
jkcov <- function(P) { n <- nrow(P); cov(P) * (n - 1)^2 / n }      # jackknife covariance from pseudo-values (rows = blocks)
one <- function(t1, t2) {
    f <- c(r11 = file.path(A, "raw_jk_within", paste(t1, "male", t2, "male", "rds", sep = ".")),
           r22 = file.path(A, "raw_jk_within", paste(t1, "female", t2, "female", "rds", sep = ".")),
           r12 = file.path(A, "raw_jk", paste(t1, "male", t2, "female", "rds", sep = ".")),
           r21 = file.path(A, "raw_jk", paste(t1, "female", t2, "male", "rds", sep = ".")))
    if (!all(file.exists(f))) return(NULL)
    R <- lapply(f, readRDS)
    est <- sapply(R, function(r) unname(r$rg))
    P <- sapply(R, rg_pseudo)
    if (!is.matrix(P) || nrow(P) < 10) return(NULL)
    ok <- apply(is.finite(P), 1, all); P <- P[ok, , drop = FALSE]
    S <- jkcov(P)
    chi <- function(dvec, L) { d <- drop(L %*% est); Sd <- L %*% S %*% t(L); as.numeric(t(d) %*% solve(Sd, d)) }
    LA <- rbind(c(0, -1, 1, 0), c(-1, 0, 0, 1))   # (r12 - r22, r21 - r11), order r11 r22 r12 r21
    LB <- rbind(c(-1, 0, 1, 0), c(0, -1, 0, 1))   # (r12 - r11, r21 - r22)
    data.table(trait1 = t1, trait2 = t2, n_block = nrow(P), chiA = chi(NULL, LA), chiB = chi(NULL, LB),
               cor_12_22 = cov2cor(S)[3, 2], cor_21_11 = cov2cor(S)[4, 1], cor_12_21 = cov2cor(S)[3, 4],
               cor_11_22 = cov2cor(S)[1, 2], cor_12_11 = cov2cor(S)[3, 1], cor_21_22 = cov2cor(S)[4, 2])
}
s <- x[q < 0.2, .(trait1, trait2)]
res <- rbindlist(Map(one, s$trait1, s$trait2))
cat("pairs with all four pseudo-value sets:", nrow(res), "of", nrow(s), "\n")
res[, `:=`(pA = pchisq(chiA, 2, lower.tail = FALSE), pB = pchisq(chiB, 2, lower.tail = FALSE))]
res[, cls_joint := fifelse(pA > .05 & pB <= .05, "one-sided: trait1 stable", fifelse(pB > .05 & pA <= .05, "one-sided: trait2 stable",
                    fifelse(pA > .05 & pB > .05, "undetermined", "two-sided")))]
if (!"cls_indep" %in% names(x)) x[, cls_indep := cls]   # after apply_joint4.R, cls holds the joint class
m <- merge(x[, .(trait1, trait2, q, cls_indep)], res, by = c("trait1", "trait2"))
cat("\nerror correlations between estimates sharing a GWAS (median): r12-r22", round(median(m$cor_12_22, na.rm = TRUE), 3),
    "| r21-r11", round(median(m$cor_21_11, na.rm = TRUE), 3), "| r12-r21", round(median(m$cor_12_21, na.rm = TRUE), 3), "\n")
sig <- m[q < .05]
cat("\n== significant pairs: joint classification\n"); print(sig[, .N, by = cls_joint][, pct := round(100 * N / sum(N), 1)][order(-N)])
cat("\n== cross-tab: independence approximation (rows) vs joint covariance (cols)\n"); print(table(sig$cls_indep, sig$cls_joint))
saveRDS(m, file.path(V, "results/v03_joint4_pairs.rds"))
