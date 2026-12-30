# Extended Data Fig. 1: asymmetry in the broader scan. a, quantile-quantile plot of the test against genotype-level null simulations;
# b, five illustrative pairs with 95% jackknife confidence intervals and the tests of the two one-sided templates.
source("R/helpers.R"); suppressPackageStartupMessages(library(data.table))
col_one <- "#3B8D45"; col_two <- "#E2A33A"; col_und <- "#9E9E9E"; col_stable <- "#1F6E8C"; col_real <- "#B2432F"; col_null <- "#3E6FB0"
x <- as.data.table(read_tab("results/broader_scan_pairs.csv.gz"))
b <- as.data.table(read.csv("data/null_simulation_replicates.csv"))[setting != "S4"]   # S4 has a non-zero true Delta
b[, rho_m := mean(rho), by = setting][, se := sqrt(rg12_se_jk^2 + rg21_se_jk^2 - 2 * rho_m * rg12_se_jk * rg21_se_jk)]
qq <- function(p, lab) { p <- sort(p); data.table(e = -log10(ppoints(length(p))), o = -log10(p), src = lab) }
qd <- rbind(qq(2 * pnorm(-abs((b$delta - b$true_delta) / b$se)), "null simulation"), qq(x$p, "real pairs"))
thr <- -log10(max(x[q < .05]$p)); ycap <- 32
qd[, `:=`(capped = o > ycap, oc = pmin(o, ycap))]
pa <- ggplot(qd, aes(e, oc, colour = src)) + geom_abline(linetype = 2, colour = "grey60") + geom_hline(yintercept = thr, linetype = 3, colour = "grey40") +
  geom_point(data = qd[capped == FALSE], size = .55) + geom_point(data = qd[capped == TRUE], size = 1.4, shape = 17) +
  annotate("text", x = qd[capped == TRUE]$e - .12, y = ycap, hjust = 1, size = 2.2, colour = "grey35", label = sprintf("\u2212log10 P = %.0f", qd[capped == TRUE]$o)) +
  scale_colour_manual(values = c(`real pairs` = col_real, `null simulation` = col_null), name = NULL) + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .03))) +
  labs(x = expression("Expected " * -log[10] * P), y = expression("Observed " * -log[10] * P), title = "a  Asymmetry beyond the null",
    subtitle = sprintf("dotted: BH q < 0.05, %s of %s pairs above", format(x[q < .05, .N], big.mark = ","), format(nrow(x), big.mark = ","))) +
  theme_classic(base_size = 8.5) + theme(plot.title = element_text(face = "bold", size = 9.5), plot.subtitle = element_text(size = 7.2, colour = "grey25"),
    legend.position = "inside", legend.position.inside = c(.27, .9), legend.key.size = unit(3, "mm"), legend.text = element_text(size = 7.5)) +
  guides(colour = guide_legend(override.aes = list(size = 1.8, shape = 16)))

# ---- b: five pairs; asymmetric pairs are ordered with the smaller absolute sex-difference sharing term first
ex <- data.table(t1 = c("738", "6138_1", "845", "49", "806"), t2 = c("2178", "1200", "1050", "1050", "1200"),
                 xname = c("income", "university degree", "age left education", "hip circumference", "standing job"),
                 yname = c("health rating", "insomnia", "summer outdoor time", "summer outdoor time", "insomnia"))
ex <- rbindlist(lapply(seq_len(nrow(ex)), function(i) {
    r <- x[trait1 == ex$t1[i] & trait2 == ex$t2[i]]; stopifnot(nrow(r) == 1)
    o <- data.table(i = i - 1L, xname = ex$xname[i], yname = ex$yname[i], r11 = r$rG_11, r12 = r$rg12, r21 = r$rg21, r22 = r$rG_22,
                    s11 = r$rG_11_se, s12 = r$rg12_se_jk, s21 = r$rg21_se_jk, s22 = r$rG_22_se, z = r$z, P = r$p, q = r$q,
                    pA = r$p_trait1_stable, pB = r$p_trait2_stable)
    if (!is.na(o$pA) && o$pB > o$pA) o[, `:=`(r12 = r21, r21 = r12, s12 = s21, s21 = s12, pA = pB, pB = pA)]   # orientation only
    o }))
stopifnot(ex$q[1] > 0.5, all(ex$q[-1] < 0.05))
ex[, `:=`(sX = (r11 + r12 - r21 - r22) / 4, sY = (r11 - r12 + r21 - r22) / 4)]
ex[, g := pmin(abs(sX), abs(sY)) / (abs(sX) + abs(sY))]
ex[, type := fifelse(i == 0, "symmetric", fifelse(pA > 0.05, "one-sided", "two-sided"))]
ex[, tcol := c(symmetric = col_und, `one-sided` = col_one, `two-sided` = col_two)[type]]
pfmt <- function(p) ifelse(p < 1e-3, sprintf("p = %s", formatC(p, format = "e", digits = 0)), sprintf("p = %.2f", p))

q4 <- melt(ex[, .(i, r11, r21, r12, r22)], id.vars = "i", variable.name = "k", value.name = "est")
q4 <- merge(q4, melt(ex[, .(i, r11 = s11, r21 = s21, r12 = s12, r22 = s22)], id.vars = "i", variable.name = "k", value.name = "se"),
            by = c("i", "k"))
q4[, k := as.character(k)][, pos := c(r11 = 1, r21 = 2, r12 = 3.3, r22 = 4.3)[k]]
q4[, lab := c(r11 = "r[11]", r21 = "r[21]", r12 = "r[12]", r22 = "r[22]")[k]]
fitA <- ex[, .(i, type, mY1 = (r11 / s11^2 + r21 / s21^2) / (1 / s11^2 + 1 / s21^2),
               mY2 = (r12 / s12^2 + r22 / s22^2) / (1 / s12^2 + 1 / s22^2))]
lim <- q4[, .(lo = min(est - 1.96 * se), hi = max(est + 1.96 * se)), by = i]
lim[, `:=`(mid = (lo + hi) / 2, half = pmax((hi - lo) / 2, 0.11) * 1.3)][, `:=`(ylo = mid - half, yhi = mid + half)]
hd <- merge(ex[, .(i, xname, yname, type, tcol)], lim, by = "i")
strips <- hd[order(i), sprintf("%d   X: %s\n     Y: %s", i, xname, yname)]
tests <- ex[, .(i, l0 = type, c0 = tcol,
                l1 = fifelse(i == 0, sprintf("Δ = 0 not rejected, %s", pfmt(P)),
                             sprintf("%s X-stable template, %s", fifelse(pA > 0.05, "✓", "✗"), pfmt(pA))),
                l2 = fifelse(i == 0, "", sprintf("%s Y-stable template, %s", fifelse(pB > 0.05, "✓", "✗"), pfmt(pB))),
                l3 = fifelse(i == 0, "neither sex difference shared", sprintf("g = %.2f", g)),
                c1 = fifelse(i == 0 | pA > 0.05, col_one, col_real), c2 = fifelse(pB > 0.05, col_one, col_real))]
fac <- function(d) d[, i := factor(i, levels = 0:4, labels = strips)]
for (d in list(q4, fitA, hd, tests, lim)) fac(d)
pc1 <- ggplot(q4) +
    geom_blank(data = lim, aes(x = 2.6, y = ylo)) + geom_blank(data = lim, aes(x = 2.6, y = yhi)) +
    geom_rect(data = lim, aes(xmin = 0.5, xmax = 2.5, ymin = -Inf, ymax = Inf), fill = sexfill["m"]) +
    geom_rect(data = lim, aes(xmin = 2.8, xmax = 4.8, ymin = -Inf, ymax = Inf), fill = sexfill["f"]) +
    geom_segment(data = fitA[type != "symmetric"], aes(x = 0.65, xend = 2.35, y = mY1, yend = mY1), linetype = 2, colour = "grey25", linewidth = 0.4) +
    geom_segment(data = fitA[type != "symmetric"], aes(x = 2.95, xend = 4.65, y = mY2, yend = mY2), linetype = 2, colour = "grey25", linewidth = 0.4) +
    geom_pointrange(aes(pos, est, ymin = est - 1.96 * se, ymax = est + 1.96 * se, colour = k), size = 0.25, fatten = 2.2, linewidth = 0.5) +
    geom_text(data = lim, aes(x = 1.5, y = yhi, label = "Y ♂"), vjust = 1.3, size = 2.3, colour = sexcol["m"]) +
    geom_text(data = lim, aes(x = 3.8, y = yhi, label = "Y ♀"), vjust = 1.3, size = 2.3, colour = sexcol["f"]) +
    scale_colour_manual(values = rcol, guide = "none") +
    scale_x_continuous(breaks = c(1, 2, 3.3, 4.3), labels = parse(text = c("r[11]", "r[21]", "r[12]", "r[22]")), expand = c(0, 0.05)) +
    scale_y_continuous(n.breaks = 3) +
    facet_wrap(~ i, nrow = 1, scales = "free_y") +
    labs(x = NULL, y = "Genetic correlation") +
    theme_classic(base_size = 8) +
    theme(strip.background = element_blank(), strip.clip = "off", strip.text = element_text(size = 6.4, hjust = 0, face = "bold", lineheight = 0.95),
          axis.line.x = element_blank(), axis.ticks.x = element_blank(), panel.spacing.x = unit(4, "mm"), axis.title.y = element_text(size = 7),
          axis.text.x = element_text(colour = rcol[c("r11", "r21", "r12", "r22")], size = 7))
pc2 <- ggplot(tests) +
    geom_text(aes(0, 4, label = l0, colour = I(c0)), hjust = 0, size = 2.7, fontface = "bold") +
    geom_text(aes(0, 2.95, label = l1, colour = I(c1)), hjust = 0, size = 2.05) +
    geom_text(aes(0, 2.05, label = l2, colour = I(c2)), hjust = 0, size = 2.05) +
    geom_text(aes(0, 1.1, label = l3), hjust = 0, size = 2.15, colour = "grey25") +
    facet_wrap(~ i, nrow = 1) + coord_cartesian(xlim = c(0, 1), ylim = c(0.6, 4.5), clip = "off") +
    theme_void(base_size = 8) + theme(strip.text = element_blank(), panel.spacing.x = unit(4, "mm"))
sb <- melt(ex[, .(i, g, sx = abs(sX), sy = abs(sY))], id.vars = c("i", "g"),
           variable.name = "who", value.name = "s")
fac(sb)
pc3 <- ggplot(sb, aes(s, who)) +
    geom_col(fill = col_stable, width = 0.6, alpha = 0.85) +
    facet_wrap(~ i, nrow = 1) + scale_x_continuous(limits = c(0, 0.11), breaks = c(0, 0.05, 0.1)) +
    scale_y_discrete(limits = c("sy", "sx"), labels = c(sx = expression("|" * s[X] * "|: X's sex difference"), sy = expression("|" * s[Y] * "|: Y's sex difference"))) +
    labs(x = "shared with the other trait", y = NULL) +
    theme_classic(base_size = 7.5) + theme(strip.text = element_blank(), panel.spacing.x = unit(4, "mm"),
                                           axis.text.y = element_text(size = 6.2), axis.title.x = element_text(size = 6.5))
pb <- wrap_elements(full = (pc1 / pc2 / pc3 + plot_layout(heights = c(1, .36, .36))) + plot_annotation(title = "b  Five examples, magnified",
  subtitle = "95% CI; X is the trait whose sex difference is shared less; dashed: X-stable template (estimates follow the sex of Y only)\nbars: size of s_X and s_Y, how much each trait's sex difference is shared with the other trait",
  theme = theme(plot.title = element_text(face = "bold", size = 10), plot.subtitle = element_text(size = 7.2, colour = "grey25"))))
save_fig(wrap_elements(full = (plot_spacer() | pa | plot_spacer()) + plot_layout(widths = c(.45, 1, .45))) / pb + plot_layout(heights = c(1, 1)), "ExtendedDataFig1", 183 / 25.4, 160 / 25.4)
