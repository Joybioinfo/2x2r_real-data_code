# Null simulation, step3: calibration summary per setting.
# Usage: Rscript step3_summarize.R <results_dir> [<v01_all_reps.rds>]
# Main table: error = Delta_hat - parameter truth (0 in all settings) -> random-effects calibration.
# Second table: error = Delta_hat - realized truth (full-sample genetic covariance of replicate r).
# If the V01 (fixed breal) per-replicate table is given, the variance decomposition is printed:
#   Var_V01b(Delta_hat) - Var_V01(Delta_hat | b) ~ Var(E[Delta_hat | b]).
args <- commandArgs(TRUE)
rd <- if (length(args) >= 1) args[1] else "/path/to/work/null_simulation/results"
v01_file <- if (length(args) >= 2) args[2] else ""
fs <- list.files(rd, pattern = "^rep[0-9]+\\.rds$", recursive = TRUE, full.names = TRUE)
x <- do.call(rbind, lapply(fs, function(f) readRDS(f)$summary))
x$rho_hat <- x$rho

calib <- function(d, truth) {
    v12 <- d$rg12_se_jk^2; v21 <- d$rg21_se_jk^2
    se_with <- function(r) sqrt(v12 + v21 - 2 * r * sqrt(v12 * v21))
    nv <- 1 / (d$n_block[1] - 1); sv <- max(var(d$rho_hat) - nv, 0); k <- sv / (sv + nv)
    rho_eb <- mean(d$rho_hat) + k * (d$rho_hat - mean(d$rho_hat))
    se <- list(indep = d$delta_se_indep, raw_rho = d$delta_se,
               mean_rho = se_with(rep(mean(d$rho_hat), nrow(d))), eb_rho = se_with(rho_eb))
    err <- d$delta - truth
    stats <- sapply(se, function(s) { z <- err / s
        c(sd_z = sd(z), rej05 = mean(abs(z) > qnorm(.975)), rej01 = mean(abs(z) > qnorm(.995)),
          cover95 = mean(abs(z) <= qnorm(.975)), mean_se = mean(s), sd_err_over_se = sd(err) / mean(s)) })
    list(eb_k = k, bias = mean(err), sd_err = sd(err), stats = round(stats, 4))
}

one <- function(d) {
    ok <- is.finite(d$delta) & is.finite(d$delta_se) & is.finite(d$delta_se_indep) & is.finite(d$rho_hat)
    n_nonfinite <- sum(!ok)
    d <- d[ok, ]
    par <- calib(d, d$true_delta)
    real <- calib(d, d$real_delta)
    rej_ci <- binom.test(round(0.05 * nrow(d)), nrow(d))$conf.int
    list(n = nrow(d), n_nonfinite = n_nonfinite, param_delta = d$true_delta[1], sd_real_delta = sd(d$real_delta),
         emp_sd_delta = sd(d$delta), emp_cor_r12_r21 = cor(d$rg12, d$rg21),
         mean_jk_rho = mean(d$rho_hat), sd_jk_rho = sd(d$rho_hat),
         mean_rg12 = mean(d$rg12), param_rg12 = d$true_rG12[1], mean_real_rg12 = mean(d$real_rG12),
         mean_h2 = mean(c(d$h2_X1, d$h2_Y1, d$h2_X2, d$h2_Y2), na.rm = TRUE),
         rej05_binom95 = round(rej_ci, 3),
         vs_param = par, vs_realized = real)
}

res <- list()
for (s in sort(unique(x$setting))) {
    cat("\n==", s, "==\n")
    res[[s]] <- one(x[x$setting == s, ])
    str(res[[s]][setdiff(names(res[[s]]), c("vs_param", "vs_realized"))], give.head = FALSE)
    for (v in c("vs_param", "vs_realized")) {
        cat("--", v, ": bias", signif(res[[s]][[v]]$bias, 3), "| sd_err", signif(res[[s]][[v]]$sd_err, 3),
            "| eb_k", signif(res[[s]][[v]]$eb_k, 3), "\n")
        print(res[[s]][[v]]$stats)
    }
}

if (nzchar(v01_file) && file.exists(v01_file)) {
    y <- readRDS(v01_file)
    cat("\n== variance decomposition: V01b (b redrawn) vs V01 (b fixed) ==\n")
    dec <- t(sapply(intersect(sort(unique(x$setting)), unique(y$setting)), function(s) {
        a <- x[x$setting == s, ]; b <- y[y$setting == s, ]
        v_tot <- var(a$delta, na.rm = TRUE); v_cond <- var(b$delta, na.rm = TRUE)
        c(var_total = v_tot, var_given_b = v_cond, var_between_b = v_tot - v_cond,
          share_between = (v_tot - v_cond) / v_tot,
          mean_jk_var_V01b = mean(a$delta_se^2, na.rm = TRUE), mean_jk_var_V01 = mean(b$delta_se^2, na.rm = TRUE))
    }))
    print(signif(dec, 4))
    res$decomposition <- dec
}
saveRDS(x, file.path(rd, "v01b_all_reps.rds"))
saveRDS(res, file.path(rd, "v01b_summary.rds"))
