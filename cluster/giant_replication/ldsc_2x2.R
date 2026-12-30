# LDSC version of the 2x2r: rG within and across sex from bivariate LD score regression with free intercepts, Delta SE from a
# joint 200-block jackknife. Columns *_c0: cross-sex covariance intercept fixed at 0 (analogue of HDL N0 = 0).
# Weights as in LDSC (Bulik-Sullivan 2015). Tasks in ldsc_tasks.tsv, split over the array.
.libPaths(c("/path/to/work/Rlib", .libPaths()))
suppressMessages(library(data.table)); setDTthreads(1); t0 <- Sys.time()
Z0 <- "/path/to/project"; E <- file.path(Z0, "work/ext"); L <- file.path(Z0, "eur_w_ld_chr")
id <- as.integer(Sys.getenv("SGE_TASK_ID")); K <- as.integer(Sys.getenv("SGE_TASK_LAST"))
tk <- read.delim(file.path(E, "ldsc_tasks.tsv"), header = FALSE, colClasses = "character"); tk <- tk[seq_len(nrow(tk)) %% K == id - 1, ]
ld <- rbindlist(lapply(1:22, function(c) fread(cmd = sprintf("zcat %s/%d.l2.ldscore.gz", L, c))[, .(CHR, BP, SNP, L2)])); setorder(ld, CHR, BP)
M <- sum(sapply(1:22, function(c) scan(sprintf("%s/%d.l2.M_5_50", L, c), quiet = TRUE)))
dic <- NULL; cache <- list()
get1 <- function(t, s) { k <- paste(t, s); if (is.null(cache[[k]])) {
  f <- if (startsWith(t, "NEALE_")) file.path(Z0, "sumstats", sprintf("%s_%s.hdl.rds", sub("NEALE_", "", t), s)) else file.path(E, "hdl", sprintf("%s_%s.hdl.rds", t, s))
  x <- as.data.table(readRDS(f)); if (is.null(dic)) { e <- load(file.path(Z0, "hdl_reference/UKB_imputed_SVD_eigen99_extraction/snp.dictionary.imputed.rda"))
    dic <<- unique(as.data.table(get(e[1]))[, .(SNP = rsid, alt)], by = "SNP")[match(ld$SNP, SNP), alt] }
  i <- match(ld$SNP, x$SNP); cache[[k]] <<- list(z = x$Z[i] * ifelse(x$A1[i] == dic, 1, -1), n = as.numeric(x$N[i])) }
  cache[[k]] }
B <- 200
reg <- function(y, x, w, b, int) {           # weighted LS, full + delete-one-block estimates of slope (and intercept)
  if (int) { S <- rowsum(cbind(w, w*x, w*x*x, w*y, w*x*y), b); T <- colSums(S); D <- rbind(T, sweep(-S, 2, T, "+"))
    sl <- (D[,1]*D[,5] - D[,2]*D[,4]) / (D[,1]*D[,3] - D[,2]^2); cbind(sl, (D[,4] - sl*D[,2]) / D[,1])
  } else { S <- rowsum(cbind(w*x*x, w*x*y), b); T <- colSums(S); D <- rbind(T, sweep(-S, 2, T, "+")); cbind(D[,2]/D[,1], 0) } }
h2 <- function(g, l, b) { y <- g$z^2; x <- g$n*l/M; h <- max((mean(y) - 1) / mean(x), 0); a <- 1
  for (it in 1:3) { r <- reg(y, x, 1 / (l * 2 * (a + pmin(max(h, 0), 1)*x)^2), b, TRUE); h <- r[1,1]; a <- r[1,2] }; r }
gc <- function(g1, g2, r1, r2, l, b, int) { y <- g1$z*g2$z; s <- sqrt(g1$n*g2$n); x <- s*l/M; r <- mean(y)/mean(x); c <- 0
  v <- (r1[1,2] + max(r1[1,1],0)*g1$n*l/M) * (r2[1,2] + max(r2[1,1],0)*g2$n*l/M)
  for (it in 1:3) { o <- reg(y, x, 1 / (l * (v + (r*x + c)^2)), b, int); r <- o[1,1]; c <- o[1,2] }; o }
se <- function(v) { v <- v[-1]; n <- length(v); sqrt((n-1)/n * sum((v - mean(v))^2)) }
sub1 <- function(g, k) list(z = g$z[k], n = g$n[k])
one <- function(type, X, Y) { G <- list(Xm = get1(X,"male"), Xf = get1(X,"female"), Ym = get1(Y,"male"), Yf = get1(Y,"female"))
  k <- Reduce(`&`, lapply(G, function(g) is.finite(g$z) & is.finite(g$n) & g$z^2 < pmax(80, 0.001*g$n))); k <- which(k); G <- lapply(G, sub1, k)
  l <- pmax(ld$L2[k], 1); b <- ceiling(seq_along(k) / length(k) * B); H <- lapply(G, h2, l, b)
  rg <- function(a, c, int = TRUE) { o <- gc(G[[a]], G[[c]], H[[a]], H[[c]], l, b, int); list(r = suppressWarnings(o[,1] / sqrt(H[[a]][,1]*H[[c]][,1])), i = o[1,2]) }
  r11 <- rg("Xm","Ym"); r22 <- rg("Xf","Yf"); r12 <- rg("Xm","Yf"); r21 <- rg("Xf","Ym"); gx <- rg("Xm","Xf"); gy <- rg("Ym","Yf")
  c12 <- rg("Xm","Yf",FALSE); c21 <- rg("Xf","Ym",FALSE); d <- r12$r - r21$r; d0 <- c12$r - c21$r
  z <- function(a) H[[a]][1,1] / se(H[[a]][,1])
  data.frame(type, X, Y, nsnp = length(k), h2Xm = H$Xm[1,1], zXm = z("Xm"), h2Xf = H$Xf[1,1], zXf = z("Xf"), h2Ym = H$Ym[1,1], zYm = z("Ym"), h2Yf = H$Yf[1,1], zYf = z("Yf"),
    r11 = r11$r[1], r11_se = se(r11$r), r22 = r22$r[1], r22_se = se(r22$r), r12 = r12$r[1], r12_se = se(r12$r), r21 = r21$r[1], r21_se = se(r21$r),
    i12 = r12$i, i21 = r21$i, delta = d[1], delta_se = se(d), delta_c0 = d0[1], delta_c0_se = se(d0), rGX = gx$r[1], rGX_se = se(gx$r), iX = gx$i, rGY = gy$r[1], rGY_se = se(gy$r), iY = gy$i) }
R <- list(); for (j in seq_len(nrow(tk))) { R[[j]] <- tryCatch(one(tk[j,1], tk[j,2], tk[j,3]), error = function(e) { cat("FAIL", unlist(tk[j,]), conditionMessage(e), "\n"); NULL })
  if (length(cache) > 60) cache <- list() }
dir.create(file.path(E, "res_ldsc"), showWarnings = FALSE); saveRDS(do.call(rbind, R), file.path(E, "res_ldsc", sprintf("part_%02d.rds", id)))
cat(sprintf("%d tasks done in %.1f min\n", nrow(tk), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
