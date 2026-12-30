# Broader scan: technical quality control of all pairs of the 210 distinct traits, shrinkage of the error correlation,
# and the test of Delta = r12 - r21 (r12: trait1 in males with trait2 in females; r21: trait1 in females with trait2 in males).
source("R/helpers.R")
x <- read_tab("data/paired_jackknife_21945_pairs.csv.gz") |>
  inner_join(read_tab("data/hdl_estimates_22155_pairs.csv.gz") |> select(trait1, trait2, rG_11, rG_11_se, rG_22, rG_22_se, rGX, rGY), by = c("trait1", "trait2"))
stopifnot(nrow(x) == 21945)
fin <- function(...) Reduce(`&`, lapply(list(...), is.finite))
x <- x |> filter(fin(rg12, rg21, rG_11, rG_22, rho, rGX, rGY), pmax(abs(rg12), abs(rg21), abs(rG_11), abs(rG_22)) <= 1.25,
                 rg12_se_jk < .3, rg21_se_jk < .3, n_drop == 0)
# Empirical-Bayes shrinkage of the error correlation rho towards its mean; 1/60 is the sampling variance with 61 blocks
nv <- 1 / 60; sv <- max(var(x$rho) - nv, 0); k <- sv / (sv + nv)
x <- x |> mutate(rho_shrunk = mean(rho) + k * (rho - mean(rho)),
                 se = sqrt(rg12_se_jk^2 + rg21_se_jk^2 - 2 * rho_shrunk * rg12_se_jk * rg21_se_jk),
                 delta = rg12 - rg21, D = rG_22 - rG_11, z = delta / se, p = 2 * pnorm(-abs(z)), q = p.adjust(p, "BH"))
# One-sided templates (joint jackknife covariance of the four estimates; computed for pairs with q < 0.2)
x <- x |> left_join(read_tab("data/joint_template_tests.csv"), by = c("trait1", "trait2")) |>
  mutate(pattern = case_when(is.na(p_trait1_stable) ~ NA, p_trait1_stable > .05 & p_trait2_stable > .05 ~ "fits both templates",
    p_trait1_stable > .05 ~ "one-sided, trait1 stable", p_trait2_stable > .05 ~ "one-sided, trait2 stable", TRUE ~ "two-sided"))
s <- x |> filter(q < .05)
cat(sprintf("pairs after quality control: %d\nshrinkage factor: %.3f towards %.4f\npairs with q < 0.05: %d (%.1f%%)\n", nrow(x), k, mean(x$rho), nrow(s), 100 * nrow(s) / nrow(x)))
print(table(s$pattern))
save_tab(x, gzfile("results/broader_scan_pairs.csv.gz"))
