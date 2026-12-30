# Undo GIANT 2013 double-GC deflation: Z_new = Z / sqrt(LDSC intercept). Originals kept in hdl/raw_gc/.
E <- "/path/to/work/ext"
ic <- read.csv(file.path(E, "ldsc_intercepts.csv"))
dir.create(file.path(E, "hdl", "raw_gc"), showWarnings = FALSE)
for (f in ic$file[grepl("^GIANT_", ic$file)]) {
  src <- file.path(E, "hdl", paste0(f, ".hdl.rds")); raw <- file.path(E, "hdl", "raw_gc", paste0(f, ".hdl.rds"))
  if (!file.exists(raw)) file.copy(src, raw)
  d <- readRDS(raw); k <- ic$intercept[ic$file == f]
  d$Z <- d$Z / sqrt(k); saveRDS(d, src)
  cat(sprintf("%-20s intercept %.3f  mean chi2 %.3f -> %.3f\n", f, k, mean(readRDS(raw)$Z^2), mean(d$Z^2)))
}
