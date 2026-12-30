# Fig. 4: primary analysis, onset groups, and comparison with two-sample Mendelian randomization.
source("R/helpers.R")
col <- c(Significant = "#71B436", `Non-significant` = "#E5E3DD")
d <- read_tab("results/primary_pairs.csv", c("first", "second")); tr <- read_tab("data/traits.csv", "trait")
s1 <- tr$onset[match(d$first, tr$trait)]; s2 <- tr$onset[match(d$second, tr$trait)]; g <- factor(ifelse(d$q < .05, "Significant", "Non-significant"), names(col))
tb <- table(s1, g); tc <- table(paste(s1, s2, sep = " - "), g)
m <- read.csv("results/mr_comparison.csv"); mt <- xtabs(Freq ~ MR + X2x2r, read.csv("results/mr_comparison_table.csv"))
te <- mt[c("TRUE", "FALSE"), c("TRUE", "FALSE")]; dimnames(te) <- list(c("Significant", "Non-significant"), names(col))
star <- function(p) ifelse(p < .001, " ***", ifelse(p < .01, " **", ifelse(p < .05, " *", "")))
mosaic <- function(t, ylab, sub, legend = FALSE, stars = TRUE) {      # rows by (significant, non-significant)
  rp <- sapply(rownames(t), function(r) suppressWarnings(chisq.test(rbind(t[r, ], colSums(t) - t[r, ]))$p.value))
  a <- as.data.frame.table(t) |> setNames(c("y", "s", "n")) |> group_by(y) |> mutate(p = n / sum(n), mid = if_else(s == "Significant", p / 2, (p[s == "Significant"] + .205) / 2)) |> ungroup() |>
    mutate(s = factor(s, rev(names(col))), y = factor(y, rev(rownames(t))))
  ggplot(a, aes(p, y, fill = s)) + geom_col(width = .9, colour = "white", linewidth = 1) + geom_text(aes(mid, label = sprintf("%.1f (%d)", 100 * p, n)), size = 4.5, family = "Helvetica") +
    scale_fill_manual(values = col, limits = names(col), labels = c("Significant (FDR < 0.05)", "Non-significant"), name = "2x2r Test") +
    scale_x_continuous(labels = scales::label_percent(1), breaks = seq(0, .2, .05)) + coord_cartesian(xlim = c(0, .2)) +
    scale_y_discrete(labels = function(l) if (stars) paste0(l, star(rp[l])) else l) +
    labs(x = if (legend) NULL else "Proportion", y = ylab, subtitle = sub) + theme_xrg() + theme(legend.position = if (legend) "top" else "none")
}
chi <- function(t) { p <- chisq.test(t)$p.value; paste0("Chi-square test: p = ", format(p, scientific = TRUE, digits = 2), star(p)) }
flow <- function(txt) { w <- .285; gap <- (1 - 3 * w) / 2; l <- (0:2) * (w + gap)
  ggplot() + annotate("rect", xmin = l, xmax = l + w, ymin = 0, ymax = 1, fill = "#F4F5FE", colour = "grey70", linewidth = .4) +
    annotate("text", x = l + w / 2, y = .5, label = txt, size = 4.4, family = "Helvetica", lineheight = 1.05) +
    annotate("segment", x = l[-3] + w + gap * .25, xend = l[-1] - gap * .25, y = .5, yend = .5, arrow = arrow(length = unit(.08, "in")), linewidth = .4) +
    scale_x_continuous(expand = c(.002, 0)) + scale_y_continuous(expand = c(.03, 0)) + theme_void() }
n <- function(x) format(x, big.mark = ",", trim = TRUE)
pa <- flow(c("211 trait entries\n22,155 candidate pairs", sprintf("%s pairs retained\nafter quality control", n(nrow(d))), sprintf("%d significant pairs\npaired test, FDR < 0.05", sum(d$q < .05))))
pd <- flow(c(sprintf("%s pairs\n%s testable by MR", n(m$pairs), n(m$testable)), sprintf("%d pairs excluded:\nMR significant both ways", m$excluded), sprintf("%s directed tests\nfrom %s pairs", n(m$tests), n(m$pairs_compared))))
pb <- mosaic(tb, "Stage of Trait X", chi(tb), TRUE); pc <- mosaic(tc, "Stage of Trait X & Trait Y", chi(tc))
pe <- mosaic(te, "Two-sample MR", sprintf("OR = %.1f (95%% CI %.1f\u2013%.1f)", m$or, m$lo, m$hi), stars = FALSE)
hd <- function(l) wrap_elements(full = ggplot() + annotate("text", x = 0, y = .5, label = l, hjust = 0, fontface = "bold", size = 5.6, family = "Helvetica") +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + coord_cartesian(clip = "off") + theme_void())
bx <- function(p) wrap_elements(full = p + theme(plot.margin = margin(0, 4, 0, 4)))
save_fig(wrap_plots(hd("a"), bx(pa), hd("b"), pb, hd("c"), pc, hd("d"), bx(pd), hd("e"), pe, ncol = 1, heights = c(.13, .62, .13, 1.25, .13, 1.9, .13, .62, .13, 1.05)), "Fig4", 8.4, 10.4)
