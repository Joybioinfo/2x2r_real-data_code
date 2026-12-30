# Covariance-corrected test of Delta = rG12 - rG21 using block-jackknife pseudo-values.
#
# Input: two HDL.rg(..., jackknife.df = TRUE) results (HDL >= 1.4.2), computed with the
# same LD.path, e.g. res12 = trait1.male x trait2.female, res21 = trait1.female x trait2.male.
#
# Why not use jackknife.df["Genetic_Correlation", ] directly:
# HDL.rg drops Inf rg pseudo-values in place before rbind(), so in pairs with any Inf that
# row is shorter and gets recycled -> misaligned with block index. The h11/h22/h12 rows are
# full length (one column per LD block in lam.v), so rg pseudo-values are rebuilt from them.

rg_pseudo <- function(res) {
    jk <- res$jackknife.df
    if (is.null(jk)) stop("no jackknife.df; rerun HDL.rg with jackknife.df = TRUE")
    h11 <- jk["Heritability_1", ]
    h22 <- jk["Heritability_2", ]
    h12 <- jk["Genetic_Covariance", ]
    suppressWarnings(h12 / sqrt(h11 * h22))
}

jk_cov <- function(a, b) {
    n <- length(a)
    sum((a - mean(a)) * (b - mean(b))) * (n - 1) / n
}

xrg_cov_from_jackknife <- function(res12, res21) {
    p12 <- rg_pseudo(res12)
    p21 <- rg_pseudo(res21)
    if (length(p12) != length(p21))
        stop("pseudo-value vectors differ in length (", length(p12), " vs ", length(p21),
             "); blocks not aligned - check LD.path")
    keep <- is.finite(p12) & is.finite(p21)
    a <- p12[keep]
    b <- p21[keep]

    rg12 <- unname(res12$rg)
    rg21 <- unname(res21$rg)
    # SEs recomputed on the jointly kept blocks so var/cov are self-consistent
    var12 <- jk_cov(a, a)
    var21 <- jk_cov(b, b)
    cov <- jk_cov(a, b)
    delta <- rg12 - rg21
    se_delta_indep <- sqrt(res12$rg.se^2 + res21$rg.se^2)
    se_delta <- sqrt(var12 + var21 - 2 * cov)
    z <- delta / se_delta

    data.frame(
        rg12 = rg12, rg21 = rg21,
        rg12_se_hdl = res12$rg.se, rg21_se_hdl = res21$rg.se,
        rg12_se_jk = sqrt(var12), rg21_se_jk = sqrt(var21),
        cov = cov, rho = cov / sqrt(var12 * var21),
        delta = delta,
        delta_se_indep = se_delta_indep,
        P_indep = 2 * pnorm(-abs(delta / se_delta_indep)),
        delta_se = se_delta, z = z, P = 2 * pnorm(-abs(z)),
        n_block = length(p12), n_drop = sum(!keep),
        eigen_use12 = res12$eigen.use, eigen_use21 = res21$eigen.use
    )
}
