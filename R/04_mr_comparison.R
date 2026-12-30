# Overlap of 2x2r with cross-sex two-sample Mendelian randomization (inverse-variance weighted) in the primary-analysis pairs.
# A direction is MR-significant if either cross-sex design has P < 0.05; pairs significant in both directions are excluded.
source("R/helpers.R")
key <- function(a, b) paste(pmin(a, b), pmax(a, b))
d <- read_tab("results/primary_pairs.csv", c("first", "second")) |> transmute(first, second, key = key(first, second), sig = q < .05)
w <- read_tab("data/mr_ivw_cross_sex.csv.gz", c("trait1", "trait2", "exposure", "outcome")) |> mutate(key = key(exposure, outcome)) |>
  filter(key %in% d$key) |> group_by(key, exposure) |> summarise(tested = any(!is.na(p_ivw)), mr = any(p_ivw < .05, na.rm = TRUE), .groups = "drop")
side <- function(s) setNames(w, c("key", s, paste0("tested_", s), paste0("mr_", s)))
# pairs of ILD_DIFF_DG (repeated summary statistics) were not analysed by MR and count as not testable
x <- d |> left_join(side("first"), by = c("key", "first")) |> left_join(side("second"), by = c("key", "second")) |>
  mutate(across(matches("^(tested|mr)_"), ~coalesce(.x, FALSE)))
long <- function(z) { k <- z[!(z$mr_first & z$mr_second), ]
  rbind(data.frame(mr = k$mr_first, sig = k$sig)[k$tested_first, ], data.frame(mr = k$mr_second, sig = FALSE)[k$tested_second, ]) }
log_or <- function(z) { u <- long(z); a <- table(factor(u$mr, c(FALSE, TRUE)), factor(u$sig, c(FALSE, TRUE))) + .5; log(a[2, 2] * a[1, 1] / (a[1, 2] * a[2, 1])) }
u <- long(x); tab <- table(MR = u$mr, `2x2r` = u$sig); r <- trait_jackknife(x, log_or)
testable <- x$tested_first | x$tested_second; both <- x$mr_first & x$mr_second
r <- cbind(data.frame(pairs = nrow(x), testable = sum(testable), excluded = sum(both), tests = nrow(u), pairs_compared = sum(testable & !both)), r)
print(tab); print(r); save_tab(r, "results/mr_comparison.csv"); save_tab(as.data.frame(tab), "results/mr_comparison_table.csv")
