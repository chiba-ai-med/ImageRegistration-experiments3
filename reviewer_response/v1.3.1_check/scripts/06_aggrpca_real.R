# Official aggrPCA() (guidedPLS 1.3.1) on the real data (condition C).
# Exports scores and fit metadata for the Python-side comparison against
# the stored 06_aggpca.py results (A) and the shared-categories rerun (B).
# Run inside the v1.3.1 container:
#   ... Rscript 06_aggrpca_real.R <ds>
source("reviewer_response/v1.3.1_check/scripts/00_helpers.R")
suppressMessages(library(guidedPLS))
stopifnot(as.character(packageVersion("guidedPLS")) == "1.3.1")
ds <- commandArgs(trailingOnly=TRUE)[1]
stopifnot(ds %in% c("251208", "kidney"))
env_banner()

inp <- load_inputs(ds)
r <- if (ds == "251208") 18L else 3L
cat("k (components):", r, "\n")

write_bin <- function(m, path) {
    con <- file(path, "wb")
    writeBin(as.numeric(m), con, size=8)   # column-major
    close(con)
    writeLines(paste(nrow(m), ncol(m)), paste0(path, ".dim"))
}

for (pr in c("unit", "ls")) {
    w <- character(0)
    fit <- withCallingHandlers(
        aggrPCA(inp$X1, inp$X2, inp$Y1, inp$Y2, k=r, proj=pr, verbose=TRUE),
        warning=function(ww) { w <<- c(w, conditionMessage(ww))
                               invokeRestart("muffleWarning") })
    stopifnot(fit$k == r)                      # no silent change of k
    tag <- paste0(ds, "_aggr_", pr)
    write_bin(fit$scoreX1, file.path(WORK, paste0(tag, "_scoreX1.bin")))
    write_bin(fit$scoreX2, file.path(WORK, paste0(tag, "_scoreX2.bin")))
    write_bin(fit$P1, file.path(WORK, paste0(tag, "_P1.bin")))
    write_bin(fit$P2, file.path(WORK, paste0(tag, "_P2.bin")))
    write.csv(fit$categories, file.path(WORK, paste0(tag, "_categories.csv")),
              row.names=FALSE)
    meta <- data.frame(dataset=ds, proj=pr, k=fit$k, rank=fit$rank,
        b1=fit$b1, b2=fit$b2,
        n_categories_used=sum(fit$categories$used),
        n_excluded=sum(!fit$categories$used),
        warnings=paste(w, collapse=" | "))
    write.csv(meta, file.path(WORK, paste0(tag, "_meta.csv")), row.names=FALSE)
    writeLines(format(fit$d, digits=17), file.path(WORK, paste0(tag, "_d.txt")))
    write.csv(data.frame(feature=names(fit$mu1), mu1=fit$mu1),
              file.path(WORK, paste0(tag, "_mu1.csv")), row.names=FALSE)
    write.csv(data.frame(feature=names(fit$mu2), mu2=fit$mu2),
              file.path(WORK, paste0(tag, "_mu2.csv")), row.names=FALSE)
    cat(sprintf("[%s %s] k=%d rank=%d used=%d excluded=%d b1=%.6g b2=%.6g\n",
        ds, pr, fit$k, fit$rank, sum(fit$categories$used),
        sum(!fit$categories$used), fit$b1, fit$b2))
    if (length(w)) cat("WARNINGS:", paste(w, collapse=" | "), "\n")
}
