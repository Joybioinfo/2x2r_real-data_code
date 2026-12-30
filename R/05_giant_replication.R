# Replication of the reciprocal contrast for ten anthropometric pairs in GIANT (Randall et al., 2013), LD score regression.
# Each pair is ordered so that the UK Biobank contrast is positive.
source("R/helpers.R"); library(ggrepel)
code <- c(GIANT_BMI = "21001", GIANT_HEIGHT = "50", GIANT_WEIGHT = "21002", GIANT_WC = "48", GIANT_HIP = "49")
nm <- c("21001" = "BMI", "50" = "Height", "21002" = "Weight", "48" = "Waist", "49" = "Hip")
g <- read.csv("data/giant_ldsc_10_pairs.csv") |> mutate(X = unname(code[X]), Y = unname(code[Y]))
u <- read_tab("results/broader_scan_pairs.csv.gz"); u <- bind_rows(u, u |> rename(trait1 = trait2, trait2 = trait1) |> mutate(delta = -delta)) |> select(X = trait1, Y = trait2, ukb = delta, ukb_se = se, ukb_q = q)
r <- g |> left_join(u, by = c("X", "Y")) |> mutate(flip = ukb < 0, first = ifelse(flip, Y, X), second = ifelse(flip, X, Y), s = ifelse(flip, -1, 1),
  ukb = s * ukb, giant = s * delta, giant_se = delta_se, giant_p = 2 * pnorm(-abs(giant / giant_se))) |>
  transmute(first = nm[first], second = nm[second], ukb, ukb_se, ukb_q, giant, giant_se, giant_p) |> arrange(ukb_q)
stopifnot(nrow(r) == 10, !anyNA(r)); print(r, digits = 3); save_tab(r, "results/giant_replication.csv")
s <- r |> filter(ukb_q < .05)
cat(sprintf("significant in UK Biobank: %d; same direction in GIANT: %d; also P < 0.05: %d\n", nrow(s), sum(s$giant > 0), sum(s$giant > 0 & s$giant_p < .05)))
lv <- c("Significant in UK Biobank (q < 0.05)", "Not significant in UK Biobank"); r$g <- factor(ifelse(r$ukb_q < .05, lv[1], lv[2]), lv)
p <- ggplot(r, aes(ukb, giant, colour = g)) + geom_hline(yintercept = 0, colour = "#bdbdbd", linewidth = .35) + geom_vline(xintercept = 0, colour = "#bdbdbd", linewidth = .35) +
  geom_abline(slope = 1, linetype = "dashed", colour = "#666666", linewidth = .4) +
  geom_linerange(aes(ymin = giant - 1.96 * giant_se, ymax = giant + 1.96 * giant_se), linewidth = .4, alpha = .55) +
  geom_linerange(aes(xmin = ukb - 1.96 * ukb_se, xmax = ukb + 1.96 * ukb_se), linewidth = .4, alpha = .55, orientation = "y") +
  geom_point(aes(shape = g), size = 2.3, fill = "white", stroke = .7) +
  geom_text_repel(aes(label = paste0(first, "\u2013", second)), colour = "#191919", size = 2.7, seed = 4, box.padding = .55, force = 5, max.overlaps = Inf, segment.size = .2) +
  scale_colour_manual(values = setNames(c("#2171B5", "#8a8a8a"), lv), name = NULL) + scale_shape_manual(values = setNames(c(16, 21), lv), name = NULL) +
  labs(x = "\u0394 in UK Biobank", y = "\u0394 in GIANT") + theme_classic(base_size = 9) + theme(legend.position = "top", legend.justification = "left")
save_fig(p, "FigS17_GIANT", 5.2, 4.7)
