# integrate_2x2r.R
# Integrate all 6 rG components for full 2x2r analysis
#
# Sources:
#   rG_11, rG_22      <- old batch (hdl_4rG_22155_df.rds, within-sample: N0 correct)
#   rG_12, rG_21      <- corrected (cross_rG_summary.rds,  cross-sample: N0=0)
#   rG^X, rG^Y        <- corrected (rG_sametrait_summary.rds, cross-sample: N0=0)
#
# Output: results_corrected/full_2x2r.rds  +  full_2x2r.csv

library(dplyr)

results_dir <- "/path/to/work/results/"

# ── Load data ──────────────────────────────────────────────────────────────────
old   <- readRDS("/path/to/work/results/within_sex_rG_summary.rds")
cross <- readRDS(file.path(results_dir, "cross_rG_summary.rds"))
same  <- readRDS(file.path(results_dir, "rG_sametrait_summary.rds"))

cat("Old batch:   ", nrow(old),   "pairs\n")
cat("Cross rG:    ", nrow(cross), "pairs\n")
cat("Same-trait:  ", nrow(same),  "traits\n")

# ── Merge cross_rG with old (rG_11 / rG_22) ───────────────────────────────────
# Ensure trait codes are character for safe join
old$trait1   <- as.character(old$trait1)
old$trait2   <- as.character(old$trait2)
cross$trait1 <- as.character(cross$trait1)
cross$trait2 <- as.character(cross$trait2)
same$trait   <- as.character(same$trait)

df <- cross %>%
    left_join(
        old %>% select(trait1, trait2, rG_11 = rg_11, rG_11_se = rg_11_se,
                                       rG_22 = rg_22, rG_22_se = rg_22_se),
        by = c("trait1", "trait2")
    )

# ── Add rG^X (same-trait for trait1) and rG^Y (same-trait for trait2) ─────────
df <- df %>%
    left_join(same %>% select(trait, rGX = rG, rGX_se = rG_se, P_rGX = P),
              by = c("trait1" = "trait")) %>%
    left_join(same %>% select(trait, rGY = rG, rGY_se = rG_se, P_rGY = P),
              by = c("trait2" = "trait"))

cat("Merged rows:", nrow(df), "\n")
cat("NA in rG_11:", sum(is.na(df$rG_11)), "\n")
cat("NA in rGX:  ", sum(is.na(df$rGX)),   "\n")

# ── Compute P values for rG_11 and rG_22 (from z = rG / se) ───────────────────
df$P_11 <- 2 * pnorm(-abs(df$rG_11 / df$rG_11_se))
df$P_22 <- 2 * pnorm(-abs(df$rG_22 / df$rG_22_se))

# Screening and the test of Delta are in R/01_broader_scan.R and R/02_primary_analysis.R

# ── Save ───────────────────────────────────────────────────────────────────────
saveRDS(df, file = file.path(results_dir, "full_2x2r.rds"))
write.csv(df, file = file.path(results_dir, "full_2x2r.csv"), row.names = FALSE)
cat("\nSaved full_2x2r.rds and full_2x2r.csv\n")
