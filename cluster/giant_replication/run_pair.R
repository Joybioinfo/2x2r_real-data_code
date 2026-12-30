# One SGE task = one external trait pair (4 x HDL.rg with jackknife, same settings as the UKB main analysis:
# within-sex default N0, cross-sex N0 = 0, eigen99 panel) or one same-trait cross-sex rG.
.libPaths(c("/path/to/work/Rlib", .libPaths()))
suppressMessages(library(HDL))
X <- "/path/to/work"
source(file.path(X, "sim/scripts/xrg_cov_from_jackknife.R"))
panel <- Sys.getenv("PANEL", "UKB_imputed_SVD_eigen99_extraction")  # HapMap2 panel needed for GIANT/MAGIC (imputed panel gives h2 ~ 0)
LD.path <- file.path("/path/to/hdl_reference", panel)
RES <- Sys.getenv("RES_DIR", "res")
E <- file.path(X, "ext"); dir.create(file.path(E, RES), showWarnings = FALSE)
tr <- c(paste0("GIANT_", c("BMI","HEIGHT","WEIGHT","WC","HIP")), "MAGIC_FG", "MAGIC_FI", paste0("GLGC_", c("HDL","LDL","TC","TG","nonHDL")))
tr_ukb <- paste0("UKB_", c("BMI","HEIGHT","WEIGHT","WC","HIP"))  # Neale UKB, same panel, for the pair-level comparison
pairs <- rbind(t(combn(tr, 2)), t(combn(tr_ukb, 2))); tr <- c(tr, tr_ukb)
id <- as.integer(Sys.getenv("SGE_TASK_ID"))
idf <- Sys.getenv("IDS_FILE"); if (nzchar(idf)) id <- as.integer(strsplit(readLines(idf), ",")[[1]])[id]  # rerun subset
cat("pair/trait index:", id, "\n")
rd <- function(t, s) readRDS(file.path(E, "hdl", sprintf("%s_%s.hdl.rds", t, s)))
q <- function(...) suppressWarnings(HDL.rg(..., LD.path = LD.path, jackknife.df = TRUE))
t0 <- Sys.time()
if (id <= nrow(pairs)) {
  a <- pairs[id, 1]; b <- pairs[id, 2]
  gX1 <- rd(a, "male"); gX2 <- rd(a, "female"); gY1 <- rd(b, "male"); gY2 <- rd(b, "female")
  r11 <- q(gX1, gY1); r22 <- q(gX2, gY2)
  r12 <- q(gX1, gY2, N0 = 0); r21 <- q(gX2, gY1, N0 = 0)
  out <- cbind(data.frame(trait1 = a, trait2 = b, rG_11 = r11$rg, rG_11_se = r11$rg.se, rG_22 = r22$rg, rG_22_se = r22$rg.se),
               xrg_cov_from_jackknife(r12, r21))
  saveRDS(out, file.path(E, RES, sprintf("pair_%02d.rds", id)))
} else {
  a <- tr[id - nrow(pairs)]
  r <- q(rd(a, "male"), rd(a, "female"), N0 = 0)
  out <- data.frame(trait = a, rGX = r$rg, rGX_se = r$rg.se, h2_male = r$estimates.df["Heritability_1", "Estimate"],
                    h2_female = r$estimates.df["Heritability_2", "Estimate"])
  saveRDS(out, file.path(E, RES, sprintf("trait_%s.rds", a)))
}
print(out); cat(sprintf("done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
