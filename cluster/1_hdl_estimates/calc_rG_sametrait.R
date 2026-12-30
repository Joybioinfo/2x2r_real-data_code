# Calculate rG^X or rG^Y for a single trait across two cohorts (male/female)
# with correct N0 = 0 (non-overlapping cohorts).
# Replaces calculate_rho.R; fixes the N0 misspecification bug.
#
# Env vars:  trait1  (trait code, e.g. "21001")

library(HDL)

trait1       <- Sys.getenv("trait1", unset = "21001")
gwas_path    <- "~/G3C/data/ukb_phenotype_sumstats/UKB_summary_stats_Neale_for_HDL/"
results_path <- "~/G3C/corrected_rG/results/rG_sametrait/"
LD.path      <- "~/backup/0_resource/HDL_LD_ref/UKB_imputed_SVD_eigen99_extraction/"

out_file <- paste0(results_path, trait1, "_rG_sametrait.rds")
if (file.exists(out_file)) {
    cat("Result already exists for trait:", trait1, "\n")
    q("no")
}

cat("Loading sumstats for trait:", trait1, "\n")
gwas_male   <- readRDS(paste0(gwas_path, trait1, "_male.hdl.rds"))
gwas_female <- readRDS(paste0(gwas_path, trait1, "_female.hdl.rds"))

cat("Running HDL.rg (N0 = 0) for rG_sametrait of", trait1, "\n")
res <- HDL.rg(gwas_male, gwas_female, LD.path, N0 = 0)

saveRDS(res, file = out_file)
cat("Saved:", out_file, "\n")
