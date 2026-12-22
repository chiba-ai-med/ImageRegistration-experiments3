# Stagewise comparison of the toy fits: old (1.2.0) vs new (1.3.1),
# input stages first, then SVD stage, then scores; and new svd vs qr.
source("reviewer_response/v1.3.1_check/scripts/00_helpers.R")
old <- readRDS(file.path(WORK, "toy_fit_old.rds"))
new <- readRDS(file.path(WORK, "toy_fit_new.rds"))

rows <- list()
add <- function(...) rows[[length(rows) + 1]] <<- cmp_row("toy", ...)

# stage 1-2: manually recomputed inputs (must be identical: same data, same
# plain-R code; differences here would mean R/BLAS-level divergence)
add("old_vs_new", "YX1 (row-std, cross-product, col-std)", old$YX1, new$YX1)
add("old_vs_new", "YX2", old$YX2, new$YX2)
add("old_vs_new", "singular values (manual svd of M)", old$d_manual, new$d_manual)
# stage 3: package result, sign-aligned. Numerically-zero singular values
# (d <= tol_d) span rotation-ambiguous axes: those components are compared
# separately; the non-degenerate components must agree.
tol_d <- max(dim(old$YX1), dim(old$YX2)) * .Machine$double.eps * max(old$d)
nz <- which(old$d > tol_d)
zz <- setdiff(seq_along(old$d), nz)
cat(sprintf("non-degenerate components: %s | zero-sv axes: %s\n",
    paste(nz, collapse=","), paste(zz, collapse=",")))
s <- sign_align(old$loadingYX1, new$loadingYX1)
add("old_vs_new", "singular values (package)", old$d, new$d)
add("old_vs_new", "loadingYX1 nonzero-sv comps (sign-aligned)",
    old$loadingYX1[, nz], sweep(new$loadingYX1, 2, s, "*")[, nz])
add("old_vs_new", "loadingYX2 nonzero-sv comps (sign-aligned)",
    old$loadingYX2[, nz], sweep(new$loadingYX2, 2, s, "*")[, nz])
add("old_vs_new", "scoreX1 nonzero-sv comps (sign-aligned)",
    old$scoreX1[, nz], sweep(new$scoreX1, 2, s, "*")[, nz])
add("old_vs_new", "scoreX2 nonzero-sv comps (sign-aligned)",
    old$scoreX2[, nz], sweep(new$scoreX2, 2, s, "*")[, nz])
if (length(zz))
    add("old_vs_new", "scoreX2 ZERO-sv axes (rotation-ambiguous, reported apart)",
        old$scoreX2[, zz], sweep(new$scoreX2, 2, s, "*")[, zz])
# new: svd vs qr
sq <- sign_align(new$svd$u, new$qr$u)
add("new_svd_vs_qr", "singular values", new$svd$d, new$qr$d)
add("new_svd_vs_qr", "loadingYX1 nonzero-sv comps (sign-aligned)",
    new$svd$u[, nz], sweep(new$qr$u, 2, sq, "*")[, nz])
add("new_svd_vs_qr", "scoreX1 nonzero-sv comps (sign-aligned)",
    new$svd$s1[, nz], sweep(new$qr$s1, 2, sq, "*")[, nz])
add("new_svd_vs_qr", "scoreX2 nonzero-sv comps (sign-aligned)",
    new$svd$s2[, nz], sweep(new$qr$s2, 2, sq, "*")[, nz])
if (length(zz))
    add("new_svd_vs_qr", "scoreX2 ZERO-sv axes (rotation-ambiguous, reported apart)",
        new$svd$s2[, zz], sweep(new$qr$s2, 2, sq, "*")[, zz])
# default path = svd on the toy (K=6 < p1=25: auto -> qr! verify from log)
cat("--- new default fit solver log line:\n",
    grep("Solver", new$log, value=TRUE), "\n")
sd2 <- sign_align(new$loadingYX1, new$qr$u)
add("new_default_vs_qr", "scoreX2 (sign-aligned)", new$scoreX2,
    sweep(new$qr$s2, 2, sd2, "*"))

df <- do.call(rbind, rows)
write.csv(df, file.path(WORK, "toy_checks.csv"), row.names=FALSE)
print(df[, c("comparison", "stage", "max_abs_diff", "n_outside_tol", "verdict")],
      digits=3)
cat("\naggrPCA union-Y warning (unit):\n", new$aggr_unit$warning, "\n")
print(new$aggr_unit$categories)
cat("aggrPCA rank:", new$aggr_unit$rank, " k(default):", new$aggr_unit$k, "\n")
