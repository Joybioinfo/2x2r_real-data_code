# Within-sex rG (r11 = trait1.male x trait2.male, r22 = trait1.female x trait2.female) with jackknife pseudo-values,
# for the joint covariance of all four 2x2r correlations. Same inputs and LD reference as calc_cross_jk.R.
# N0: HDL.rg default (min(N1, N2)), as in the original within-sex batch (hdl_4rG_22155): the two GWAS share individuals.
library(HDL)
cat("R", R.version.string, "| HDL", as.character(packageVersion("HDL")), "\n")
trait1 <- Sys.getenv("trait1"); trait2 <- Sys.getenv("trait2")
gwas_path <- "/path/to/sumstats/"
LD.path <- "/path/to/hdl_reference/UKB_imputed_SVD_eigen99_extraction/"
results_path <- "/path/to/work/results/raw_jk_within/"
dir.create(results_path, recursive = TRUE, showWarnings = FALSE)
for (sx in c("male", "female")) {
    file <- paste0(results_path, paste(trait1, sx, trait2, sx, "rds", sep = "."))
    if (file.exists(file)) next
    cat("Running HDL (default N0, jackknife.df) for", trait1, trait2, sx, "\n")
    g1 <- readRDS(paste0(gwas_path, trait1, "_", sx, ".hdl.rds"))
    g2 <- readRDS(paste0(gwas_path, trait2, "_", sx, ".hdl.rds"))
    res <- HDL.rg(g1, g2, LD.path, jackknife.df = TRUE)
    saveRDS(list(rg = res$rg, rg.se = res$rg.se, estimates.df = res$estimates.df, eigen.use = res$eigen.use,
                 jackknife.df = res$jackknife.df), file = file)
}
cat("done", trait1, trait2, "\n")
