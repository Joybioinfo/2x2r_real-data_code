# Collect rG_sametrait results (rG^X / rG^Y) for all 211 traits
# Input:  ~/G3C/corrected_rG/results/rG_sametrait/{trait}_rG_sametrait.rds
# Output: ~/G3C/corrected_rG/results/rG_sametrait_summary.rds
#         ~/G3C/corrected_rG/results/rG_sametrait_summary.csv

results_path <- "~/G3C/corrected_rG/results/rG_sametrait/"
files <- list.files(results_path, pattern = "_rG_sametrait\\.rds$", full.names = TRUE)
cat("Found", length(files), "result files\n")

rows <- vector("list", length(files))
for (i in seq_along(files)) {
    trait <- sub("_rG_sametrait\\.rds$", "", basename(files[i]))
    res   <- readRDS(files[i])
    rows[[i]] <- data.frame(
        trait  = trait,
        rG     = res$rg,
        rG_se  = res$rg.se,
        P      = res$P,
        h2_male   = res$estimates.df["Heritability_1", "Estimate"],
        h2_female = res$estimates.df["Heritability_2", "Estimate"],
        stringsAsFactors = FALSE
    )
}

df <- do.call(rbind, rows)
df <- df[order(df$P), ]

out_rds <- "~/G3C/corrected_rG/results/rG_sametrait_summary.rds"
out_csv <- "~/G3C/corrected_rG/results/rG_sametrait_summary.csv"
saveRDS(df, file = out_rds)
write.csv(df, file = out_csv, row.names = FALSE)
cat("Saved", nrow(df), "traits to:\n", out_rds, "\n", out_csv, "\n")
