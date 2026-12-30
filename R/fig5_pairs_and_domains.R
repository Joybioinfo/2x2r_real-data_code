# Fig. 5: the four correlations of 24 illustrative pairs (a) and the domains of the significant pairs (b).
source("R/helpers.R"); library(ggsankey)
d <- read_tab("results/primary_pairs.csv", c("first", "second"))
p <- read_tab("data/fig5a_pairs.csv", c("first_trait", "second_trait")) |> left_join(d, by = c(first_trait = "first", second_trait = "second")) |> mutate(row = n():1)
stopifnot(nrow(p) == 24, all(p$q < .05))
fillc <- c(Activity = "#33576D", Anthropometry = "#B65C62", Diet = "#DBA15C", Education = "#D4BCC2", Health = "#B9C7D0", Mood = "#C99BA1", Relationships = "#C4A8BE", Sleeping = "#98A3A8", Tobacco = "#E8C29C", Wealth = "#78A3B2")
bg <- p |> mutate(fill = scales::alpha(fillc[domain], if_else(row_number() %% 2 == 1, .4, .2)))
lev <- c("r11", "r21", "r12", "r22"); off <- c(r11 = .27, r21 = .09, r12 = -.09, r22 = -.27)
l <- bind_rows(lapply(lev, function(k) p |> transmute(y = row + off[[k]], k = factor(k, lev), r = .data[[k]], se = .data[[paste0(k, "_se")]])))
rect <- geom_rect(data = bg, inherit.aes = FALSE, aes(xmin = -Inf, xmax = Inf, ymin = row - .5, ymax = row + .5, fill = fill))
ys <- scale_y_continuous(limits = c(.5, 24.5), expand = c(0, 0))
m <- ggplot(l) + rect + geom_vline(xintercept = 0, linetype = "dashed", colour = "gray50", linewidth = .4) +
  geom_linerange(aes(y = y, xmin = r - 1.96 * se, xmax = r + 1.96 * se, colour = k), linewidth = .45) + geom_point(aes(r, y, colour = k, shape = k), size = 1.15, stroke = .7) +
  scale_fill_identity() + ys + scale_x_continuous(limits = c(-1, 1), expand = c(0, 0), breaks = c(-.5, 0, .5)) +
  scale_colour_manual(values = rcol[lev], labels = rlab, name = NULL) + scale_shape_manual(values = setNames(c(16, 4, 4, 16), lev), labels = rlab, name = NULL) + labs(x = "Genetic correlation") + theme_void() +
  theme(axis.line.x = element_line(), axis.ticks.x = element_line(), axis.ticks.length.x = unit(2.75, "pt"), axis.text.x = element_text(size = 8, margin = margin(t = 2)), axis.title.x = element_text(size = 8),
    panel.border = element_rect(colour = "gray80", fill = NA, linewidth = .5), legend.position = "top", legend.text = element_text(size = 8))
lab <- function(v, h, x, t) ggplot(p) + rect + geom_text(aes(x = x, y = row, label = .data[[v]]), hjust = h, size = 3, family = "Helvetica") + scale_fill_identity() + ys +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + labs(title = t) + theme_void() + theme(plot.title = element_text(hjust = .5, size = 10, margin = margin(b = 4)))
A <- lab("first_label", 1, .97, "Trait X") + m + lab("second_label", 0, .03, "Trait Y") + plot_layout(widths = c(1, .95, 1.1)) & theme(plot.margin = margin(0, 0, 0, 0))
tr <- read_tab("data/traits.csv", "trait"); s <- d |> filter(q < .05) |> mutate(x1 = tr$domain[match(first, tr$trait)], x2 = tr$domain[match(second, tr$trait)]); stopifnot(!anyNA(s$x1), !anyNA(s$x2))
print(cbind(first = table(factor(s$x1, names(fillc))), second = table(factor(s$x2, names(fillc)))))
g <- s |> count(x1, x2, name = "value") |> make_long(x1, x2, value = value) |> mutate(node = factor(node, rev(names(fillc))), next_node = factor(next_node, rev(names(fillc))))
P <- ggplot(g, aes(x = x, next_x = next_x, node = node, next_node = next_node, value = value, fill = node, label = node)) + geom_sankey(flow.alpha = .6, node.color = "black") +
  geom_sankey_text(aes(x = stage(x, after_stat = x + .1 * case_when(x == 1 ~ -1, x == 2 ~ 1, .default = 0)), hjust = case_when(x == "x1" ~ 1, x == "x2" ~ 0, .default = .5)), colour = "black", size = 3, family = "Helvetica") +
  scale_x_discrete(labels = c(x1 = "Trait X", x2 = "Trait Y"), position = "top") + scale_fill_manual(values = fillc) + coord_cartesian(clip = "off") + theme_void() + theme(legend.position = "none", axis.text.x.top = element_text(size = 10))
tg <- theme(plot.tag = element_text(face = "bold", size = 12, family = "Helvetica"), plot.tag.position = c(0, 1))
save_fig((wrap_elements(full = A) + labs(tag = "a") + tg) + (wrap_elements(full = P) + labs(tag = "b") + tg) + plot_layout(widths = c(1.5, 1)), "Fig5", 9.4, 6.4)
