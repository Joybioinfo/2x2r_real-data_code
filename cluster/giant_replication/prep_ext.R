# Convert GIANT 2013, MAGIC (Lagou 2021) and GLGC 2021 EUR sex-stratified sumstats to HDL input (SNP A1 A2 N Z),
# restricted to the UKB imputed eigen99 panel SNPs.
.libPaths(c("/path/to/work/Rlib", .libPaths()))
suppressMessages(library(data.table))
D <- "/path/to/work/data_open_sexstrat"
O <- "/path/to/work/ext/hdl"
dir.create(O, showWarnings = FALSE, recursive = TRUE)
load("/path/to/hdl_reference/UKB_imputed_SVD_eigen99_extraction/UKB_snp_list_imputed.vector_form.RData")
panel <- get(ls()[sapply(ls(), function(v) is.character(get(v)) && length(get(v)) > 1e5)][1])
cat("panel SNPs:", length(panel), "\n")
fin <- function(x, tag) {
  x <- x[SNP %in% panel & is.finite(Z) & is.finite(N) & N > 0 & nchar(A1) == 1 & nchar(A2) == 1]
  x[, `:=`(A1 = toupper(A1), A2 = toupper(A2))]
  x <- x[!duplicated(SNP) & !SNP %in% SNP[duplicated(SNP)]]
  x <- as.data.frame(x[, .(SNP, A1, A2, N, Z)])
  saveRDS(x, file.path(O, paste0(tag, ".hdl.rds")))
  cat(sprintf("%-22s %8d SNPs  median N %7.0f  mean chi2 %.3f\n", tag, nrow(x), median(x$N), mean(x$Z^2)))
}
P <- "GIANT_Randall2013PlosGenet_stage1_publicrelease_HapMapCeuFreq"
for (t in c("BMI","HEIGHT","WEIGHT","WC","HIP")) for (s in c("MEN","WOMEN")) {
  x <- fread(file.path(D, "giant2013", sprintf("%s_%s_%s_N.txt", P, t, s)))
  fin(x[, .(SNP = MarkerName, A1, A2, N, Z = BETA / SE.2gc)], sprintf("GIANT_%s_%s", t, ifelse(s == "MEN", "male", "female")))
}
for (t in c("FG","FI")) for (s in c("male","female")) {
  x <- fread(cmd = sprintf("zcat %s/magic/%s_%s_1000G_density_formatted_21-03-29.txt.gz", D, t, s))
  if (t == "FG" && s == "male") print(table(x$source, useNA = "ifany"))
  x <- x[is.na(r2.pred) | r2.pred >= 0.8]
  fin(x[, .(SNP = rsid, A1 = a1, A2 = a2, N = n, Z = z)], sprintf("MAGIC_%s_%s", t, s))
}
for (t in c("HDL","LDL","TC","logTG","nonHDL")) for (s in c("MALE","FEMALE")) {
  x <- fread(cmd = sprintf("zcat %s/glgc_eur/%s_INV_EUR_HRC_1KGP3_others_%s.meta.singlevar.results.gz", D, t, s),
             select = c("rsID","REF","ALT","N","EFFECT_SIZE","SE"))
  fin(x[, .(SNP = rsID, A1 = ALT, A2 = REF, N, Z = EFFECT_SIZE / SE)], sprintf("GLGC_%s_%s", sub("log","",t), tolower(s)))
}
