# Primary analysis: correlation-based screen, test of Delta with the shrunk paired-jackknife error correlation,
# and the order of the two traits in each pair.
source("R/helpers.R")
d <- read_tab("data/hdl_estimates_22155_pairs.csv.gz")
est <- c("rG_11", "rG_22", "rG_12", "rG_21", "rGX", "rGY")
sig <- Reduce(`&`, lapply(est, function(v) abs(d[[v]] / d[[paste0(v, "_se")]]) > 1.96))
d <- d[which(sig & complete.cases(d[est]) & sign(d$rG_11) == sign(d$rG_22)), ]
low <- d$rG_11 < d$rG_22
L <- pmin(d$rG_11, d$rG_22); U <- pmax(d$rG_11, d$rG_22)
sL <- ifelse(low, d$rG_11_se, d$rG_22_se); sU <- ifelse(low, d$rG_22_se, d$rG_11_se)
inside <- function(r, s) r >= L - 1.96 * (sL + s) & r <= U + 1.96 * (sU + s)
d <- d[inside(d$rG_12, d$rG_12_se) & inside(d$rG_21, d$rG_21_se), ]
# The shrunk error correlation comes from the broader scan (01_broader_scan.R). ILD_DIFF_DG has the same summary statistics as
# COPD_EXCL and is not in that scan; its pairs keep the standard error without the covariance term (error correlation 0).
b <- read_tab("results/broader_scan_pairs.csv.gz") |> transmute(trait1, trait2, rho_shrunk, se, se_raw = sqrt(rg12_se_jk^2 + rg21_se_jk^2 - 2 * cov))
d <- d |> left_join(b, by = c("trait1", "trait2")) |> mutate(
  paired = !is.na(rho_shrunk), error_correlation = coalesce(rho_shrunk, 0), se = coalesce(se, sqrt(rG_12_se^2 + rG_21_se^2)),
  delta = rG_12 - rG_21, D = rG_22 - rG_11, p = 2 * pnorm(-abs(delta / se)), q = p.adjust(p, "BH"),
  trait1_first = sign(delta) == sign(D))        # first trait: the one with the smaller absolute mixed-component contribution
stopifnot(all(d$trait1[!d$paired] == "ILD_DIFF_DG" | d$trait2[!d$paired] == "ILD_DIFF_DG"))
# Reorder every pair so that X is the first trait. Exchanging the traits exchanges r12 and r21.
f <- d$trait1_first; pick <- function(a, b) ifelse(f, d[[a]], d[[b]])
o <- data.frame(first = pick("trait1", "trait2"), second = pick("trait2", "trait1"),
  r11 = d$rG_11, r11_se = d$rG_11_se, r21 = pick("rG_21", "rG_12"), r21_se = pick("rG_21_se", "rG_12_se"),
  r12 = pick("rG_12", "rG_21"), r12_se = pick("rG_12_se", "rG_21_se"), r22 = d$rG_22, r22_se = d$rG_22_se,
  omega_first = pick("rGX", "rGY"), omega_second = pick("rGY", "rGX"), error_correlation = d$error_correlation, se_jackknife_unshrunk = d$se_raw, se = d$se, p = d$p, q = d$q)
o <- o |> mutate(delta = r12 - r21, z = delta / se, .before = se)
stopifnot(all(o$delta * (o$r22 - o$r11) >= 0))   # 0 only for the pair of the two identical entries
nd <- o$first == "ILD_DIFF_DG" | o$second == "ILD_DIFF_DG"
cat(sprintf("pairs retained: %d\nmean error correlation: %.3f\npairs with q < 0.05: %d (%.1f%%)\nwithout the repeated summary statistics: %d\n",
  nrow(o), mean(o$error_correlation[!nd]), sum(o$q < .05), 100 * mean(o$q < .05), sum(o$q < .05 & !nd)))
save_tab(o, "results/primary_pairs.csv")
# Supplementary Data 1
tr <- read_tab("data/traits.csv", "trait"); m <- function(v, x) tr[[v]][match(x, tr$trait)]
s1 <- o |> filter(q < .05) |> arrange(q) |> transmute(first_trait = first, second_trait = second, first_category = m("domain", first), second_category = m("domain", second),
  delta, se, se_independent = sqrt(r12_se^2 + r21_se^2), se_jackknife_unshrunk, error_correlation, z, q)
stopifnot(!anyNA(select(s1, -se_jackknife_unshrunk)))
save_tab(s1 |> mutate(across(where(is.numeric), ~signif(.x, 6))), "results/Supplementary_Data_1.csv")
