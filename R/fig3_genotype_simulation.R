# Fig. 3b-e: simulations with UK Biobank genotypes (panel a is a schematic). Input: HDL estimates of the four correlations.
# b, c: every point is a pair of simulated cohorts; |r12 - r21| against |r11 - r22|.
source("R/helpers.R")
s <- read.csv("data/genotype_simulation_pairs.csv") |> filter(!is.na(rG_11)) |> mutate(within = abs(rG_11 - rG_22), reciprocal = abs(rG_12 - rG_21))
print(s |> group_by(causal) |> summarise(pairs = n(), max_within = max(within), max_reciprocal = max(reciprocal), median_reciprocal = median(reciprocal)))
tx <- theme_bw() + theme(axis.text = element_text(colour = "black"))
sc <- function(d) ggplot(d, aes(within, reciprocal)) + geom_point(size = .5) + geom_smooth(method = "loess", formula = y ~ x) + coord_cartesian(ylim = c(0, .2)) +
  labs(x = expression("|" * r[G]^11 - r[G]^22 * "|"), y = expression("|" * r[G]^12 - r[G]^21 * "|")) + tx
w <- read.csv("data/genotype_simulation_sweeps.csv") |> pivot_longer(r11:r22, names_to = "k", values_to = "r")
sw <- function(d, lab) ggplot(d, aes(fixed, r, colour = k, shape = k, size = k, linewidth = k)) + geom_line() + geom_point(aes(stroke = ifelse(k %in% c("r12", "r21"), 1.5, 1))) +
  scale_colour_manual(values = rcol, labels = rlab[c(1, 3, 2, 4)], name = NULL) + scale_shape_manual(values = c(r11 = 20, r12 = 4, r21 = 4, r22 = 20), labels = rlab[c(1, 3, 2, 4)], name = NULL) +
  scale_size_manual(values = c(r11 = 3, r12 = 4, r21 = 4, r22 = 3), guide = "none") + scale_linewidth_manual(values = c(r11 = 1, r12 = 1.5, r21 = 1.5, r22 = 1), guide = "none") +
  coord_cartesian(ylim = c(.45, .6)) + labs(x = lab, y = "Genetic Correlation Estimates") + tx +
  theme(legend.position = "inside", legend.position.inside = c(.98, .03), legend.justification = c(1, 0), legend.key.height = unit(11, "pt"), legend.margin = margin(1, 4, 2, 3), legend.background = element_rect(fill = "white", colour = "black"))
p <- (sc(filter(s, causal == 0)) | sw(filter(w, sweep == "gamma"), "Fixed Causality in Both Cohorts")) / (sc(filter(s, causal == 1)) | sw(filter(w, sweep == "direct_rg"), "Fixed Pleiotropy in Both Cohorts")) +
  plot_layout(widths = c(1, 1.3)) + plot_annotation(tag_levels = list(c("b", "d", "c", "e"))) & theme(plot.tag = element_text(face = "bold"))
save_fig(p, "Fig3b-e", 7.6, 6)
