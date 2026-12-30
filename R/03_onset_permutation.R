# Onset groups in the primary analysis: discovery rates, nominal chi-squared tests, and trait-level permutation tests.
# Permutation: the early/late labels are shuffled across traits, with the pairs, their significance and their order fixed.
source("R/helpers.R")
B <- as.integer(Sys.getenv("B", "10000")); set.seed(20261114)
d <- read_tab("results/primary_pairs.csv", c("first", "second")) |> mutate(sig = q < .05)
tr <- read_tab("data/traits.csv", "trait")
tt <- sort(unique(c(d$first, d$second)), method = "radix"); i1 <- match(d$first, tt); i2 <- match(d$second, tt)
early <- tr$onset[match(tt, tr$trait)] == "Early"; stopifnot(!anyNA(early))
st <- function(e) { a <- e[i1]; b <- e[i2]; m <- d$sig & a != b
  c(first_early_vs_late = mean(d$sig[a]) - mean(d$sig[!a]), early_late_vs_late_early = mean(d$sig[a & !b]) - mean(d$sig[!a & b]),
    share_early_first = sum(m & a) / sum(m)) }
obs <- st(early); perm <- replicate(B, st(sample(early)))
g <- ifelse(early, "Early", "Late"); tb <- table(first = g[i1], significant = d$sig); tc <- table(order = paste(g[i1], g[i2], sep = " - "), significant = d$sig)
print(tb); print(tc)
cat(sprintf("nominal chi-squared P: first trait %.3g, four orders %.3g\n", chisq.test(tb)$p.value, chisq.test(tc)$p.value))
r <- data.frame(statistic = names(obs), observed = obs, p_permutation = (rowSums(perm >= obs) + 1) / (B + 1), row.names = NULL); print(r)
save_tab(r, "results/onset_permutation.csv")
