# Shared packages, colours and small functions. All scripts are run from the repository root.
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2); library(patchwork)})
if (!file.exists("data/hdl_estimates_22155_pairs.csv.gz")) stop("run the scripts from the repository root")
dir.create("results", showWarnings = FALSE); dir.create("figures", showWarnings = FALSE)

read_tab <- function(f, chr = c("trait1", "trait2"))   # trait codes are always read as text
  read.csv(f, colClasses = setNames(rep("character", length(chr)), chr))
save_tab <- function(x, f) write.csv(x, f, row.names = FALSE, na = "")
save_fig <- function(p, name, w, h) for (e in c("pdf", "png"))
  ggsave(sprintf("figures/%s.%s", name, e), p, width = w, height = h, dpi = 300, bg = "white", device = if (e == "pdf") cairo_pdf else "png")

rcol <- c(r11 = "#004D7F", r12 = "#CB181D", r21 = "#2171B5", r22 = "#67000C")   # the four genetic correlations
rlab <- c(expression(r[G]^11), expression(r[G]^21), expression(r[G]^12), expression(r[G]^22))
sexcol <- c(m = "#4C78A8", f = "#C0504D"); sexfill <- c(m = "#E8EFF8", f = "#FBEAE7")

theme_xrg <- function() theme_minimal() + theme(
  axis.text = element_text(size = 12, colour = "black"), axis.title = element_text(size = 12, colour = "black", family = "Helvetica"),
  legend.text = element_text(size = 12, colour = "black"), legend.title = element_text(size = 12, colour = "black"),
  axis.line.x = element_line(colour = "black", linewidth = .5), axis.ticks.x = element_line(colour = "black"))

# delete-one-trait jackknife confidence interval of a log odds ratio; fn maps a pair table to the log odds ratio
trait_jackknife <- function(z, fn) {
  tr <- unique(c(z$first, z$second)); o <- fn(z)
  th <- vapply(tr, function(t) fn(z[z$first != t & z$second != t, ]), 0); n <- length(th)
  s <- sqrt((n - 1) / n * sum((th - mean(th))^2))
  data.frame(or = exp(o), lo = exp(o - 1.96 * s), hi = exp(o + 1.96 * s), n_traits = n)
}
