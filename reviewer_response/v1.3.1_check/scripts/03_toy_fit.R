# Toy fits, run once per environment:
#   Rscript ... 03_toy_fit.R old   (guidedPLS 1.2.0, conda R 4.5.1)
#   Rscript ... 03_toy_fit.R new   (guidedPLS 1.3.1, container R-devel)
# Saves the guidedPLS result plus manually recomputed pipeline stages
# (library-independent R code), so the first diverging stage can be found.
source("reviewer_response/v1.3.1_check/scripts/00_helpers.R")
tag <- commandArgs(trailingOnly=TRUE)[1]
stopifnot(tag %in% c("old", "new"))
suppressMessages(library(guidedPLS))
ver <- as.character(packageVersion("guidedPLS"))
if (tag == "old") stopifnot(ver == "1.2.0") else stopifnot(ver == "1.3.1")
env_banner()

inp <- readRDS(file.path(WORK, "toy_inputs.rds"))
X1 <- inp$X1; X2 <- inp$X2; Y1 <- inp$Y1; Y2 <- inp$Y2

# --- manual stage recomputation (identical plain-R code in both runs) ---
rstd <- function(M) t(scale(t(M), center=TRUE, scale=TRUE))
Y1r <- rstd(Y1); Y2r <- rstd(Y2)
X1r <- rstd(X1); X2r <- rstd(X2)
YX1 <- scale(t(Y1r) %*% X1r, center=TRUE, scale=TRUE)
YX2 <- scale(t(Y2r) %*% X2r, center=TRUE, scale=TRUE)
M <- t(YX1) %*% YX2
sv <- svd(M)

# --- package fit: defaults as in src/guidedpls.R (k unset, cortest=TRUE) ---
log <- capture.output(fit <- guidedPLS(X1, X2, Y1, Y2, cortest=TRUE,
                                       verbose=TRUE))
out <- list(tag=tag, version=ver, log=log,
            YX1=YX1, YX2=YX2, d_manual=sv$d,
            d=fit$res$d, loadingYX1=fit$loadingYX1,
            loadingYX2=fit$loadingYX2,
            scoreX1=fit$scoreX1, scoreX2=fit$scoreX2)

if (ver == "1.3.1") {
    fit_svd <- guidedPLS(X1, X2, Y1, Y2, cortest=TRUE, solver="svd")
    fit_qr  <- guidedPLS(X1, X2, Y1, Y2, cortest=TRUE, solver="qr")
    out$svd <- list(d=fit_svd$res$d, u=fit_svd$loadingYX1,
                    v=fit_svd$loadingYX2, s1=fit_svd$scoreX1,
                    s2=fit_svd$scoreX2)
    out$qr  <- list(d=fit_qr$res$d, u=fit_qr$loadingYX1,
                    v=fit_qr$loadingYX2, s1=fit_qr$scoreX1,
                    s2=fit_qr$scoreX2)
    # aggrPCA on the union one-hot Y (expect: SRC_ONLY / TGT_ONLY excluded
    # with a warning); k default and k = 3
    for (pr in c("unit", "ls")) {
        w <- NULL
        a <- withCallingHandlers(
            aggrPCA(X1, X2, Y1, Y2, proj=pr),
            warning=function(ww) { w <<- conditionMessage(ww)
                                   invokeRestart("muffleWarning") })
        a3 <- aggrPCA(X1, X2, Y1, Y2, k=3, proj=pr)
        out[[paste0("aggr_", pr)]] <- list(
            warning=w, categories=a$categories, rank=a$rank, k=a$k, d=a$d,
            s1=a$scoreX1, s2=a$scoreX2, mu1=a$mu1, mu2=a$mu2,
            b1=a$b1, b2=a$b2, k3_s1=a3$scoreX1, k3_s2=a3$scoreX2, k3_d=a3$d)
        # flat export for the Python cross-check
        write.csv(a3$scoreX1, file.path(WORK,
            paste0("toy_aggr_", pr, "_k3_scoreX1.csv")), row.names=FALSE)
        write.csv(a3$scoreX2, file.path(WORK,
            paste0("toy_aggr_", pr, "_k3_scoreX2.csv")), row.names=FALSE)
        write.csv(a$categories, file.path(WORK,
            paste0("toy_aggr_", pr, "_categories.csv")), row.names=FALSE)
    }
}
saveRDS(out, file.path(WORK, paste0("toy_fit_", tag, ".rds")))
cat("saved toy_fit_", tag, ".rds (guidedPLS ", ver, ")\n", sep="")
