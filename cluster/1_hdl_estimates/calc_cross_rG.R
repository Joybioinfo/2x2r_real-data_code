# Calculate rG^{12} and rG^{21} for a trait pair across two cohorts (male/female)
# with correct N0 = 0 (non-overlapping cohorts).
# Replaces the cross-sample part of calc_4rG.R; fixes the N0 misspecification bug.
#
# Env vars:  trait1, trait2  (trait codes, e.g. "21001", "6152_8")
# Saves a single .rds file per pair containing both rG^{12} and rG^{21}.

library(HDL)

trait1       <- Sys.getenv("trait1", unset = "21001")
trait2       <- Sys.getenv("trait2", unset = "6152_8")
gwas_path    <- "~/G3C/data/ukb_phenotype_sumstats/UKB_summary_stats_Neale_for_HDL/"
results_path <- "~/G3C/corrected_rG/results/cross_rG/"
LD.path      <- "~/backup/0_resource/HDL_LD_ref/UKB_imputed_SVD_eigen99_extraction/"

out_file <- paste0(results_path, trait1, ".", trait2, ".cross_rG.rds")
if (file.exists(out_file)) {
    cat("Result already exists:", out_file, "\n")
    q("no")
}

cat("Loading sumstats for:", trait1, "x", trait2, "\n")
gwas1_male   <- readRDS(paste0(gwas_path, trait1, "_male.hdl.rds"))
gwas1_female <- readRDS(paste0(gwas_path, trait1, "_female.hdl.rds"))
gwas2_male   <- readRDS(paste0(gwas_path, trait2, "_male.hdl.rds"))
gwas2_female <- readRDS(paste0(gwas_path, trait2, "_female.hdl.rds"))

# rG^{12}: trait1(male) x trait2(female), N0 = 0
cat("Running HDL.rg for rG^{12} (N0 = 0):", trait1, "male x", trait2, "female\n")
res_12 <- HDL.rg(gwas1_male, gwas2_female, LD.path, N0 = 0)

# rG^{21}: trait1(female) x trait2(male), N0 = 0
cat("Running HDL.rg for rG^{21} (N0 = 0):", trait1, "female x", trait2, "male\n")
res_21 <- HDL.rg(gwas1_female, gwas2_male, LD.path, N0 = 0)

saveRDS(list(rG_12 = res_12, rG_21 = res_21), file = out_file)
cat("Saved:", out_file, "\n")
