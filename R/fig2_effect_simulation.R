# Fig. 2c: four correlations in two simulations of SNP effect vectors (panels a and b are schematics).
# Shared effects only: direct-effect correlation 0.55 in cohort 1, omega = 0.90 for both traits (gives about 0.45 in cohort 2).
# Causal: direct-effect correlation 0.45, omega = 0.99 for both traits, effect of X on Y 0.11 in cohort 1 and 0.01 in cohort 2.
source("R/helpers.R")
set.seed(42); M <- 1000; n_rep <- as.integer(Sys.getenv("N_REP", "1000"))
z <- function(x) (x - mean(x)) / sd(x)
one <- function(rg, wx, wy, g1 = 0, g2 = 0) {
  x1 <- rnorm(M); y1 <- rg * x1 + sqrt(1 - rg^2) * rnorm(M); x1 <- z(x1); y1 <- z(y1)
  ex <- rnorm(M); ey <- rnorm(M)
  x2 <- z(wx * x1 + sqrt(1 - wx^2) * ex); y2 <- z(wy * y1 + sqrt(1 - wy^2) * ey)
  b1 <- z(g1 * x1 + y1); b2 <- z(g2 * x2 + y2)
  c(r11 = cor(x1, b1), r12 = cor(x1, b2), r21 = cor(x2, b1), r22 = cor(x2, b2))
}
run <- function(name, ...) data.frame(scenario = name, t(vapply(seq_len(n_rep), function(i) one(...), numeric(4))))
invisible(one(.55, .9, .9))                                 # keeps the random-number sequence of the original run
a <- run("Pleiotropic", .55, .9, .9)
invisible(run("unequal omega, not shown", .55, .99, .8))    # as above
b <- run("Causal", .45, .99, .99, .11, .01)
s <- rbind(a, b); s$scenario <- factor(s$scenario, c("Pleiotropic", "Causal"))
print(s |> group_by(scenario) |> summarise(across(r11:r22, mean)))
save_tab(s, "results/fig2_simulation.csv")
l <- s |> pivot_longer(r11:r22, names_to = "k", values_to = "r")
p <- ggplot(l, aes(r, colour = k)) + geom_density(linewidth = 1.2) + facet_wrap(~scenario, ncol = 1) +
  scale_colour_manual(values = rcol, breaks = c("r11", "r12", "r21", "r22"), labels = c(rlab[1], rlab[3], rlab[2], rlab[4]), name = NULL) +
  labs(x = "Estimated Genetic Correlation", y = "Density") + theme_bw() +
  theme(axis.text = element_text(colour = "black", size = 12), axis.title = element_text(size = 14), panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95", colour = "black"), strip.text = element_text(size = 11),
    legend.position = "inside", legend.position.inside = c(.99, .43), legend.justification = c(1, 1), legend.background = element_rect(fill = "white", colour = "black"), legend.text = element_text(size = 12))
save_fig(p, "Fig2c", 6, 4.5)
