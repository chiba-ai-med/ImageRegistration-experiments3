# Fit the official guidedPLS::aggrPCA (v1.3.1) for the main comparison.
#
# Unlike reviewer_response/scripts/06_aggpca.py (the simulation-repo port,
# kept as the union-categories sensitivity analysis), the official function
# keeps only categories that are non-empty on BOTH sides (brain: 117 of 194
# used, 77 excluded with a warning; kidney: all 4 used). Components:
# brain k=18, kidney k=3 (= effective rank, see 11_guidedpls_effrank.R).
#
# Exports scores + fit metadata to reviewer_response/cache/aggpca_official/;
# reviewer_response/scripts/10_aggpca_official_warp.py applies the same raw-
# score 11-NN transfer used for the aggPCA family and writes the production
# outputs. The verification copy of guidedPLS 1.3.1 under
# reviewer_response/v1.3.1_check/Rlib is used read-only.
#
# Run: ~/anaconda3/envs/r-guidedpls/bin/Rscript \
#          reviewer_response/scripts/09_aggpca_official.R <251208|kidney>

args <- commandArgs(trailingOnly=TRUE)
ds <- args[1]
stopifnot(ds %in% c("251208", "kidney"))
stopifnot(file.exists("CLAUDE.md"))            # must run from the repo root

.libPaths(c("reviewer_response/v1.3.1_check/Rlib", .libPaths()))
suppressMessages(library(guidedPLS))
stopifnot(as.character(packageVersion("guidedPLS")) == "1.3.1")
pkg_path <- find.package("guidedPLS")
cat("guidedPLS", as.character(packageVersion("guidedPLS")),
    "from", pkg_path, "\n")
cat("R", R.version.string, "| BLAS:", extSoftVersion()["BLAS"], "\n")

CACHE <- file.path("reviewer_response", "cache", "aggpca_official")
dir.create(CACHE, showWarnings=FALSE, recursive=TRUE)

# Inputs: the verified RDS cache from the v1.3.1 check (bit-equal to the
# CSVs, see reviewer_response/v1.3.1_check/inputs_check.csv), else the CSVs.
rds <- file.path("reviewer_response", "v1.3.1_check", "work",
                 paste0(ds, "_inputs.rds"))
if (file.exists(rds)) {
    inp <- readRDS(rds)
    input_src <- rds
} else {
    base <- file.path("data", ds)
    inp <- list(
        X1=as.matrix(read.csv(file.path(base, "source", "all_exp.csv"))),
        X2=as.matrix(read.csv(file.path(base, "target", "all_exp.csv"))),
        Y1=as.matrix(read.csv(file.path(base, "source", "anatomy.csv"))),
        Y2=as.matrix(read.csv(file.path(base, "target", "anatomy.csv"))))
    input_src <- base
}
cat("inputs:", input_src, "| dims",
    paste(dim(inp$X1), collapse="x"), paste(dim(inp$X2), collapse="x"),
    paste(dim(inp$Y1), collapse="x"), paste(dim(inp$Y2), collapse="x"), "\n")

r <- if (ds == "251208") 18L else 3L
cat("k (components):", r, "\n")

write_bin <- function(m, path) {
    con <- file(path, "wb")
    writeBin(as.numeric(m), con, size=8)       # column-major float64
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
    tag <- paste0(ds, "_", pr)
    write_bin(fit$scoreX1, file.path(CACHE, paste0(tag, "_scoreX1.bin")))
    write_bin(fit$scoreX2, file.path(CACHE, paste0(tag, "_scoreX2.bin")))
    write.csv(fit$categories, file.path(CACHE, paste0(tag, "_categories.csv")),
              row.names=FALSE)
    writeLines(format(fit$d, digits=17), file.path(CACHE, paste0(tag, "_d.txt")))
    meta <- data.frame(dataset=ds, proj=pr, k=fit$k, rank=fit$rank,
        b1=fit$b1, b2=fit$b2,
        n_categories_used=sum(fit$categories$used),
        n_categories_excluded=sum(!fit$categories$used),
        warnings=paste(w, collapse=" | "),
        guidedPLS_version=as.character(packageVersion("guidedPLS")),
        guidedPLS_path=pkg_path,
        R_version=R.version.string,
        input_source=input_src,
        created=format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
    write.csv(meta, file.path(CACHE, paste0(tag, "_meta.csv")), row.names=FALSE)
    cat(sprintf("[%s %s] k=%d rank=%d used=%d excluded=%d  warnings: %s\n",
        ds, pr, fit$k, fit$rank, sum(fit$categories$used),
        sum(!fit$categories$used),
        if (length(w)) paste(w, collapse=" | ") else "(none)"))
}
cat("done\n")
