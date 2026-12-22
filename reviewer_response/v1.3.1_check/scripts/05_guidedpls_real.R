# Real-data guided-PLS reproducibility: old R 1.2.0 results (stored RData /
# warped.txt / cc.csv, produced by the published container pipeline) vs
# guidedPLS 1.3.1 solver="svd", solver="qr" and the default (auto).
#
# Run inside the GHCR v1.3.1 container:
#   singularity exec --env R_LIBS_USER=... guidedpls_e6c1678.sif \
#     Rscript reviewer_response/v1.3.1_check/scripts/05_guidedpls_real.R <ds>
source("reviewer_response/v1.3.1_check/scripts/00_helpers.R")
suppressMessages({library(guidedPLS); library(RANN)})
stopifnot(as.character(packageVersion("guidedPLS")) == "1.3.1")
ds <- commandArgs(trailingOnly=TRUE)[1]
stopifnot(ds %in% c("251208", "kidney"))
env_banner()

inp <- load_inputs(ds)
X1 <- inp$X1; X2 <- inp$X2; Y1 <- inp$Y1; Y2 <- inp$Y2
mk <- get_markers(ds)
R_WARP <- 18  # kNNWarping r (effective: min(18, k) = 18 brain / 4 kidney)

# ---- old results --------------------------------------------------------
oldenv <- new.env()
load(file.path(ROOT, "output", ds, "guidedpls", "guidedpls.RData"),
     envir=oldenv)
old <- oldenv$out; old2 <- oldenv$out2
cc_stored <- read.table(file.path(ROOT, "output", ds, "guidedpls", "cc.csv"),
                        header=FALSE, row.names=1)
colnames(cc_stored) <- mk$target

k_fit <- min(dim(X1), dim(X2), dim(Y1), dim(Y2))  # .minDim = default k
cat("default k =", k_fit, "\n")

# old chain recomputed from the stored scores (same code path as
# src/Functions.R::kNNWarping, marker columns only)
old_chain <- knn_chain(old$scoreX1, old$scoreX2, X1, mk$source, R_WARP)
cc_old_re <- cc_markers(old_chain$warped, X2, mk$source, mk$target)

rows <- list(); add <- function(...) rows[[length(rows)+1]] <<- cmp_row(ds, ...)
# consistency of the old chain itself
add("old_chain_consistency", "warped markers: recomputed vs stored out2",
    old2$warped_exp[, mk$source], old_chain$warped)
add("old_chain_consistency", "CC: recomputed vs stored cc.csv",
    as.matrix(cc_stored), cc_old_re)

# ---- new fits -----------------------------------------------------------
lg <- capture.output(fit_auto <- guidedPLS(X1, X2, Y1, Y2, cortest=TRUE,
                                           verbose=TRUE))
auto_line <- grep("Solver", lg, value=TRUE)
auto_solver <- if (any(grepl("auto -> qr", lg))) "qr" else "svd"
cat("AUTO:", auto_line, "\n")
other <- if (auto_solver == "qr") "svd" else "qr"
fit_other <- guidedPLS(X1, X2, Y1, Y2, cortest=TRUE, solver=other)
fits <- list()
fits[[auto_solver]] <- fit_auto
fits[[other]] <- fit_other

# degenerate (numerically zero) singular values of the old fit
d_old <- old$res$d[seq_len(k_fit)]
tol_d <- max(nrow(Y1) + nrow(Y2), ncol(X1), ncol(X2)) *
         .Machine$double.eps * max(d_old)
nz <- which(d_old > tol_d); zz <- setdiff(seq_len(k_fit), nz)
cat(sprintf("k=%d, nonzero-sv comps=%d, zero-sv axes: %s\n", k_fit,
    length(nz), if (length(zz)) paste(zz, collapse=",") else "none"))

chains <- list(old=old_chain)
cc_tab <- list(old_stored=as.matrix(cc_stored), old_recomputed=cc_old_re)
for (nm in c("svd", "qr")) {
    f <- fits[[nm]]
    s <- sign_align(old$loadingYX1[, seq_len(k_fit)], f$loadingYX1)
    add(paste0("old_vs_new_", nm), "singular values (first k)",
        d_old, f$res$d[seq_len(k_fit)])
    add(paste0("old_vs_new_", nm), "loadingYX1 nonzero-sv comps (sign-aligned)",
        old$loadingYX1[, nz], sweep(f$loadingYX1, 2, s, "*")[, nz])
    add(paste0("old_vs_new_", nm), "loadingYX2 nonzero-sv comps (sign-aligned)",
        old$loadingYX2[, nz], sweep(f$loadingYX2, 2, s, "*")[, nz])
    add(paste0("old_vs_new_", nm), "scoreX1 nonzero-sv comps (sign-aligned)",
        old$scoreX1[, nz], sweep(f$scoreX1, 2, s, "*")[, nz])
    add(paste0("old_vs_new_", nm), "scoreX2 nonzero-sv comps (sign-aligned)",
        old$scoreX2[, nz], sweep(f$scoreX2, 2, s, "*")[, nz])
    if (length(zz))
        add(paste0("old_vs_new_", nm), "scoreX2 ZERO-sv axes (reported apart)",
            old$scoreX2[, zz], sweep(f$scoreX2, 2, s, "*")[, zz])
    ch <- knn_chain(f$scoreX1, f$scoreX2, X1, mk$source, R_WARP)
    chains[[nm]] <- ch
    add(paste0("old_vs_new_", nm), "warped markers",
        old_chain$warped, ch$warped)
    cc <- cc_markers(ch$warped, X2, mk$source, mk$target)
    cc_tab[[paste0("new_", nm)]] <- cc
    add(paste0("old_vs_new_", nm), "CC per pair", as.matrix(cc_stored), cc)
}
# svd vs qr (within v1.3.1)
sq <- sign_align(fits$svd$loadingYX1, fits$qr$loadingYX1)
add("new_svd_vs_qr", "singular values", fits$svd$res$d[seq_len(k_fit)],
    fits$qr$res$d[seq_len(k_fit)])
add("new_svd_vs_qr", "scoreX2 nonzero-sv comps (sign-aligned)",
    fits$svd$scoreX2[, nz], sweep(fits$qr$scoreX2, 2, sq, "*")[, nz])
add("new_svd_vs_qr", "warped markers", chains$svd$warped, chains$qr$warped)
add("new_svd_vs_qr", "CC per pair", cc_tab$new_svd, cc_tab$new_qr)
# default(auto) vs a separate run with the same solver given explicitly:
# must be identical (same code path, same deterministic LAPACK calls)
fit_expl <- guidedPLS(X1, X2, Y1, Y2, cortest=TRUE, solver=auto_solver)
add("auto_vs_explicit", paste0("scoreX2 (auto=", auto_solver, ")"),
    fit_auto$scoreX2, fit_expl$scoreX2)
rm(fit_expl)

# neighbour-set agreement
nb_rows <- list()
pairs <- list(c("old","svd"), c("old","qr"), c("svd","qr"))
for (p in pairs) {
    a <- chains[[p[1]]]$idx; b <- chains[[p[2]]]$idx
    same <- sapply(seq_len(nrow(a)), function(i)
        identical(sort(a[i,]), sort(b[i,])))
    nb_rows[[length(nb_rows)+1]] <- data.frame(dataset=ds,
        comparison=paste(p, collapse="_vs_"),
        n_spots=nrow(a), n_changed=sum(!same),
        frac_changed=mean(!same))
}

# kidney r=3 diagnostic: drop the numerically-zero 4th axis
if (ds == "kidney") {
    diag_cc <- list()
    for (nm in names(chains)) {
        sc1 <- if (nm == "old") old$scoreX1 else fits[[nm]]$scoreX1
        sc2 <- if (nm == "old") old$scoreX2 else fits[[nm]]$scoreX2
        ch3 <- knn_chain(sc1[, 1:3], sc2[, 1:3], X1, mk$source, 3)
        diag_cc[[nm]] <- list(
            cc=cc_markers(ch3$warped, X2, mk$source, mk$target),
            idx=ch3$idx)
    }
    same3 <- function(a, b) mean(sapply(seq_len(nrow(a)), function(i)
        !identical(sort(a[i,]), sort(b[i,]))))
    cat(sprintf("[r=3 diagnostic] CC old=%.10f svd=%.10f qr=%.10f | changed nb old-svd=%.4g old-qr=%.4g svd-qr=%.4g\n",
        diag_cc$old$cc, diag_cc$svd$cc, diag_cc$qr$cc,
        same3(diag_cc$old$idx, diag_cc$svd$idx),
        same3(diag_cc$old$idx, diag_cc$qr$idx),
        same3(diag_cc$svd$idx, diag_cc$qr$idx)))
    saveRDS(lapply(diag_cc, function(z) z$cc),
            file.path(WORK, "kidney_r3_diag.rds"))
}

checks <- do.call(rbind, rows)
write.csv(checks, file.path(WORK, paste0(ds, "_gpls_checks.csv")),
          row.names=FALSE)
write.csv(do.call(rbind, nb_rows),
          file.path(WORK, paste0(ds, "_gpls_neighbours.csv")), row.names=FALSE)
cc_long <- do.call(rbind, lapply(names(cc_tab), function(nm) {
    m <- cc_tab[[nm]]
    data.frame(dataset=ds, chain=nm,
        source_marker=rep(rownames(m), ncol(m)),
        target_marker=rep(colnames(m), each=nrow(m)),
        cc=as.numeric(m))
}))
write.csv(cc_long, file.path(WORK, paste0(ds, "_gpls_cc.csv")),
          row.names=FALSE)
saveRDS(list(d_old=d_old, d_svd=fits$svd$res$d[seq_len(k_fit)],
             d_qr=fits$qr$res$d[seq_len(k_fit)], nz=nz, zz=zz,
             auto_solver=auto_solver, auto_line=auto_line),
        file.path(WORK, paste0(ds, "_gpls_meta.rds")))
print(checks[, c("comparison","stage","max_abs_diff","n_outside_tol","verdict")],
      digits=4)
cat("mean CC: old_stored", mean(as.matrix(cc_stored)),
    "new_svd", mean(cc_tab$new_svd), "new_qr", mean(cc_tab$new_qr), "\n")
