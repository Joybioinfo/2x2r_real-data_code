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

results_dir <- "/Users/zhengyi/Project_research/methods_2x2r_code/results_corrected/"

# ── Load data ──────────────────────────────────────────────────────────────────
old   <- readRDS("/Users/zhengyi/Project_research/example_sumstats_2x2r/hdl_4rG_22155_df.rds")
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

# ── QC ─────────────────────────────────────────────────────────────────────────

# Step 1: all 4 cross-trait rG significant (|z| > 1.96)
qc1 <- abs(df$rG_11 / df$rG_11_se) > 1.96 &
       abs(df$rG_22 / df$rG_22_se) > 1.96 &
       abs(df$rG_12 / df$rG_12_se) > 1.96 &
       abs(df$rG_21 / df$rG_21_se) > 1.96
cat("Step 1 - 4 cross-trait rG significant:", sum(qc1, na.rm=TRUE), "\n")

# Step 2: rG_11 and rG_22 same sign
qc2 <- sign(df$rG_11) == sign(df$rG_22)
cat("Step 2 - rG_11 & rG_22 same sign:", sum(qc1 & qc2, na.rm=TRUE), "\n")

# Step 3: rG_12 and rG_21 inside range of rG_11/rG_22 ± 1.96 * SE
#         (Xr_G inside/close to r_G)
rg_lo <- pmin(df$rG_11, df$rG_22)
rg_hi <- pmax(df$rG_11, df$rG_22)
se_lo <- ifelse(df$rG_11 < df$rG_22, df$rG_11_se, df$rG_22_se)
se_hi <- ifelse(df$rG_11 < df$rG_22, df$rG_22_se, df$rG_11_se)

qc3 <- (df$rG_12 >= rg_lo - 1.96 * (se_lo + df$rG_12_se)) &
       (df$rG_12 <= rg_hi + 1.96 * (se_hi + df$rG_12_se)) &
       (df$rG_21 >= rg_lo - 1.96 * (se_lo + df$rG_21_se)) &
       (df$rG_21 <= rg_hi + 1.96 * (se_hi + df$rG_21_se))
cat("Step 3 - Xr_G inside/close to rG range:", sum(qc1 & qc2 & qc3, na.rm=TRUE), "\n")

# Step 4: rG^X > 0.8 AND rG^Y > 0.8 (same-trait cross-sample correlation high)
qc4 <- df$rGX > 0.8 & df$rGY > 0.8
cat("Step 4 - rG^X & rG^Y > 0.8:", sum(qc1 & qc2 & qc3 & qc4, na.rm=TRUE), "\n")

df$pass_qc <- qc1 & qc2 & qc3 & qc4 & complete.cases(df[, c("rG_11","rG_22","rG_12","rG_21","rGX","rGY")])
cat("Total pairs passing all QC:", sum(df$pass_qc), "\n")

# ── Asymmetry test: Delta = rG_12 - rG_21 ─────────────────────────────────────
df$delta    <- df$rG_12 - df$rG_21
df$delta_se <- sqrt(df$rG_12_se^2 + df$rG_21_se^2)
df$z_asym   <- df$delta / df$delta_se
df$P_asym   <- 2 * pnorm(-abs(df$z_asym))

# FDR correction within QC-passing pairs
df$FDR_asym <- NA_real_
df$FDR_asym[df$pass_qc] <- p.adjust(df$P_asym[df$pass_qc], method = "BH")

# ── Causal direction ───────────────────────────────────────────────────────────
# sign(Delta) == sign(rG_22 - rG_11) → X -> Y; opposite → Y -> X
df$direction <- ifelse(
    sign(df$delta) == sign(df$rG_22 - df$rG_11),
    "X->Y", "Y->X"
)

# ── Summary ────────────────────────────────────────────────────────────────────
qc_df <- df[df$pass_qc, ]
cat("\n=== Among QC-passing pairs (n =", nrow(qc_df), ") ===\n")
cat("Asymmetry P < 0.05:      ", sum(qc_df$P_asym   < 0.05,  na.rm=TRUE), "\n")
cat("Asymmetry FDR < 0.05:    ", sum(qc_df$FDR_asym < 0.05,  na.rm=TRUE), "\n")
cat("Asymmetry FDR < 0.10:    ", sum(qc_df$FDR_asym < 0.10,  na.rm=TRUE), "\n")
cat("\nDirection (all QC pairs):\n")
print(table(qc_df$direction))
cat("\nDirection (FDR < 0.05):\n")
print(table(qc_df$direction[qc_df$FDR_asym < 0.05]))

# ── Save ───────────────────────────────────────────────────────────────────────
saveRDS(df, file = file.path(results_dir, "full_2x2r.rds"))
write.csv(df, file = file.path(results_dir, "full_2x2r.csv"), row.names = FALSE)
cat("\nSaved full_2x2r.rds and full_2x2r.csv\n")
