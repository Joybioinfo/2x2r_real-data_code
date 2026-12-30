library(HDL)
cat("R", R.version.string, "| HDL", as.character(packageVersion("HDL")), "\n")
if (!"jackknife.df" %in% names(formals(HDL.rg))) stop("this HDL version has no jackknife.df")
# get trait ids(codes)
trait1 <- Sys.getenv("trait1", unset = "2110")
trait2 <- Sys.getenv("trait2", unset = "845")
# set pathes (same inputs as 060523 4rG run)
gwas_path <- "/path/to/sumstats/"
LD.path <- "/path/to/hdl_reference/UKB_imputed_SVD_eigen99_extraction/"
results_path <- "/path/to/work/results/raw_jk/"
script_dir <- "/path/to/scripts/jackknife/"
dir.create(results_path, recursive = TRUE, showWarnings = FALSE)
source(paste0(script_dir, "xrg_cov_from_jackknife.R"))

# cross pairs only: rg_12 = trait1.male x trait2.female, rg_21 = trait1.female x trait2.male
# male and female samples do not overlap -> N0 = 0 (HDL.rg default N0 = min(N1, N2) is wrong here;)
cross <- list(c("male", "female"), c("female", "male"))
res <- list()
for (cc in cross) {
    file <- paste0(results_path, paste(trait1, cc[1], trait2, cc[2], "rds", sep = "."))
    if (file.exists(file)) {
        res[[length(res) + 1]] <- readRDS(file)
        next
    }
    cat("Running HDL (N0 = 0, jackknife.df) for", trait1, cc[1], trait2, cc[2], "\n")
    gwas1 <- readRDS(paste0(gwas_path, trait1, "_", cc[1], ".hdl.rds"))
    gwas2 <- readRDS(paste0(gwas_path, trait2, "_", cc[2], ".hdl.rds"))
    res.HDL <- HDL.rg(gwas1, gwas2, LD.path, N0 = 0, jackknife.df = TRUE)
    saveRDS(res.HDL, file = file)
    res[[length(res) + 1]] <- res.HDL
}

out <- cbind(trait1 = trait1, trait2 = trait2, N0 = 0, xrg_cov_from_jackknife(res[[1]], res[[2]]))
print(out)
cov_path <- "/path/to/work/results/xrg_cov/"
dir.create(cov_path, recursive = TRUE, showWarnings = FALSE)
saveRDS(out, file = paste0(cov_path, paste(trait1, trait2, "rds", sep = ".")))
