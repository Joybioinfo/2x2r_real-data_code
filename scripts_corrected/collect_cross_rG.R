# Collect cross_rG results (rG^12 / rG^21) for all trait pairs
# Input:  ~/G3C/corrected_rG/results/cross_rG/{trait1}.{trait2}.cross_rG.rds
# Output: ~/G3C/corrected_rG/results/cross_rG_summary.rds
#         ~/G3C/corrected_rG/results/cross_rG_summary.csv

results_path <- "~/G3C/corrected_rG/results/cross_rG/"
files <- list.files(results_path, pattern = "\\.cross_rG\\.rds$", full.names = TRUE)
cat("Found", length(files), "result files\n")

rows <- vector("list", length(files))
for (i in seq_along(files)) {
    fname  <- sub("\\.cross_rG\\.rds$", "", basename(files[i]))
    # filename format: trait1.trait2  (split on first dot only)
    dot_pos <- regexpr("\\.", fname)
    trait1  <- substr(fname, 1, dot_pos - 1)
    trait2  <- substr(fname, dot_pos + 1, nchar(fname))

    res <- readRDS(files[i])
    r12 <- res$rG_12
    r21 <- res$rG_21

    rows[[i]] <- data.frame(
        trait1    = trait1,
        trait2    = trait2,
        rG_12     = r12$rg,
        rG_12_se  = r12$rg.se,
        P_12      = r12$P,
        rG_21     = r21$rg,
        rG_21_se  = r21$rg.se,
        P_21      = r21$P,
        stringsAsFactors = FALSE
    )
}

df <- do.call(rbind, rows)

out_rds <- "~/G3C/corrected_rG/results/cross_rG_summary.rds"
out_csv <- "~/G3C/corrected_rG/results/cross_rG_summary.csv"
saveRDS(df, file = out_rds)
write.csv(df, file = out_csv, row.names = FALSE)
cat("Saved", nrow(df), "trait pairs to:\n", out_rds, "\n", out_csv, "\n")
