# SVD vs QR timing, guidedPLS 1.3.1, same machine / R / BLAS / threads /
# inputs / k for both solvers. Inputs are in memory; verbose=FALSE while
# timing; one warm-up per path; >= 3 measured repetitions per condition
# with the execution order alternated between repetitions.
#
# Launch with explicit thread pinning, e.g.
#   OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 R_LIBS=.../Rlib Rscript 08_timing.R <ds>
source("reviewer_response/v1.3.1_check/scripts/00_helpers.R")
suppressMessages(library(guidedPLS))
stopifnot(as.character(packageVersion("guidedPLS")) == "1.3.1")
ds <- commandArgs(trailingOnly=TRUE)[1]
stopifnot(ds %in% c("251208", "kidney"))
env_banner()

inp <- load_inputs(ds)
X1 <- inp$X1; X2 <- inp$X2; Y1 <- inp$Y1; Y2 <- inp$Y2
k_fit <- min(dim(X1), dim(X2), dim(Y1), dim(Y2))
rows <- list()
rec <- function(task, solver, cortest, repi, el)
    rows[[length(rows)+1]] <<- data.frame(dataset=ds, task=task,
        solver=solver, cortest=cortest, rep=repi, elapsed_sec=el)

one_fit <- function(s, ct) system.time(
    guidedPLS(X1, X2, Y1, Y2, cortest=ct, solver=s, verbose=FALSE)
)[["elapsed"]]

# warm-up (not recorded)
invisible(one_fit("svd", FALSE)); invisible(one_fit("qr", FALSE))
for (ct in c(TRUE, FALSE)) {
    for (repi in 1:3) {
        ord <- if (repi %% 2 == 1) c("qr", "svd") else c("svd", "qr")
        for (s in ord) rec("full_fit", s, ct, repi, one_fit(s, ct))
        cat(sprintf("full_fit cortest=%s rep %d done\n", ct, repi))
    }
}

# decomposition-only micro-benchmark on the SAME pre-processed YX1 / YX2:
# direct  = cross-product + full SVD   (what solver="svd" does)
# qr      = thin QR + small-core SVD + reconstruction  (solver="qr")
int <- guidedPLS:::.initguidedPLS(X1, X2, Y1, Y2, FALSE)
YX1 <- int$YX1; YX2 <- int$YX2
direct_path <- function() {
    res <- svd(guidedPLS:::.crossMatrix(YX1, YX2))
    list(d=res$d[seq_len(k_fit)], u=res$u[, seq_len(k_fit), drop=FALSE],
         v=res$v[, seq_len(k_fit), drop=FALSE])
}
qr_path <- function() guidedPLS:::.qrCrossSVD(YX1, YX2, k_fit)
# verify the micro-benchmark really is the package path
f_svd <- guidedPLS(X1, X2, Y1, Y2, solver="svd", verbose=FALSE)
f_qr  <- guidedPLS(X1, X2, Y1, Y2, solver="qr",  verbose=FALSE)
m_d <- direct_path(); m_q <- qr_path()
stopifnot(max(abs(m_d$d - f_svd$res$d[seq_len(k_fit)])) < 1e-12,
          max(abs(m_q$d - f_qr$res$d[seq_len(k_fit)])) < 1e-12,
          max(abs(abs(m_d$u) - abs(f_svd$loadingYX1))) < 1e-12,
          max(abs(abs(m_q$u) - abs(f_qr$loadingYX1))) < 1e-12)
cat("micro-benchmark paths verified against package output\n")
invisible(direct_path()); invisible(qr_path())      # warm-up
for (repi in 1:5) {
    ord <- if (repi %% 2 == 1) c("qr", "svd") else c("svd", "qr")
    for (s in ord) {
        el <- system.time(if (s == "svd") direct_path() else qr_path()
                          )[["elapsed"]]
        rec("decomposition_only", s, NA, repi, el)
    }
}
df <- do.call(rbind, rows)
write.csv(df, file.path(WORK, paste0(ds, "_timing_raw.csv")), row.names=FALSE)
agg <- aggregate(elapsed_sec ~ task + solver + cortest, df, median,
                 na.action=na.pass)
print(agg)
