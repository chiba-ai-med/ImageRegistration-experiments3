# Shared helpers for the v1.3.1 reproducibility check.
# Sourced by the other R scripts. No side effects besides work/ caching.

# All scripts are launched from the repository root; V131_ROOT overrides.
ROOT <- Sys.getenv("V131_ROOT", getwd())
stopifnot(file.exists(file.path(ROOT, "CLAUDE.md")))

CHECK_DIR <- file.path(ROOT, "reviewer_response", "v1.3.1_check")
WORK <- file.path(CHECK_DIR, "work")

# Load the four input matrices exactly as src/guidedpls.R does
# (as.matrix(read.csv(...))), with an .rds cache to avoid re-parsing the
# large CSVs in every script. The cache stores the read.csv result itself.
load_inputs <- function(ds) {
    f <- file.path(WORK, paste0(ds, "_inputs.rds"))
    if (file.exists(f)) return(readRDS(f))
    base <- file.path(ROOT, "data", ds)
    inp <- list(
        X1 = as.matrix(read.csv(file.path(base, "source", "all_exp.csv"), header=TRUE)),
        X2 = as.matrix(read.csv(file.path(base, "target", "all_exp.csv"), header=TRUE)),
        Y1 = as.matrix(read.csv(file.path(base, "source", "anatomy.csv"), header=TRUE)),
        Y2 = as.matrix(read.csv(file.path(base, "target", "anatomy.csv"), header=TRUE)))
    saveRDS(inp, f, compress=TRUE)   # disk on this machine is nearly full
    inp
}

get_markers <- function(ds) {
    if (ds == "251208") {
        list(source=c(
            "HexCer.36.1.O2.1","HexCer.36.2.O2","HexCer.38.2.O2",
            "HexCer.40.0.O2","HexCer.40.1.O2","HexCer.40.2.O2",
            "HexCer.41.1.O2","HexCer.42.1.O2","HexCer.42.2.O2",
            "HexCer.44.2.O2",
            "SM.31.1.O2","SM.34.1.O2","SM.35.1.O2","SM.36.1.O2","SM.36.2.O2",
            "SM.38.1.O2","SM.41.2.O2","SM.42.1.O2","SM.42.2.O2","SM.42.3.O2"),
            target=c("Mog","Sox10"))
    } else {
        list(source=c("FA.22.6"), target=c("Slc27a2"))
    }
}

# kNN warping chain exactly as src/Functions.R::kNNWarping, but returning
# the neighbour index matrix and only the marker columns of the warped
# expression (the full kidney warped matrix is ~600 MB and never needed).
knn_chain <- function(scoreX1, scoreX2, X1, markers, r, k=11) {
    s1 <- apply(scoreX1, 2, scale)
    s2 <- apply(scoreX2, 2, scale)
    r <- min(r, ncol(s1), ncol(s2))
    nn <- RANN::nn2(data=s1[, seq(r), drop=FALSE],
                    query=s2[, seq(r), drop=FALSE], k=k)
    idx <- nn$nn.idx[, 1:k, drop=FALSE]
    Xm <- X1[, markers, drop=FALSE]
    warped <- matrix(0, nrow(idx), length(markers),
                     dimnames=list(NULL, markers))
    for (j in seq_len(k)) warped <- warped + Xm[idx[, j], , drop=FALSE]
    list(idx=idx, warped=warped / k, r=r)
}

cc_markers <- function(warped, X2, src, tgt) {
    cc <- matrix(NA_real_, length(src), length(tgt), dimnames=list(src, tgt))
    for (s in src) for (t in tgt)
        cc[s, t] <- cor(warped[, s], X2[, t], method="pearson")
    cc
}

# Align the sign of each component of (u2, v2) to (u1, v1): a joint flip of
# (u_j, v_j) leaves the model invariant. Returns the sign vector.
sign_align <- function(u1, u2) {
    s <- sign(colSums(u1 * u2))
    s[s == 0] <- 1
    s
}

# Comparison row: max abs diff, max rel diff, count outside the tolerance
# abs(new-old) <= 1e-10 + 1e-8*abs(old); non-finite entries counted apart.
cmp_row <- function(dataset, comparison, stage, old, new) {
    old <- as.numeric(old); new <- as.numeric(new)
    fin <- is.finite(old) & is.finite(new)
    d <- abs(new[fin] - old[fin])
    tol <- 1e-10 + 1e-8 * abs(old[fin])
    rel <- d / pmax(abs(old[fin]), .Machine$double.eps)
    data.frame(dataset=dataset, comparison=comparison, stage=stage,
        n=length(old), n_nonfinite=sum(!fin),
        max_abs_diff=if (any(fin)) max(d) else NA_real_,
        max_rel_diff=if (any(fin)) max(rel) else NA_real_,
        n_outside_tol=sum(d > tol),
        verdict=if (!any(fin)) "未検証"
            else if (max(d) == 0) "完全一致"
            else if (all(d <= tol)) "許容誤差内" else "差あり",
        stringsAsFactors=FALSE)
}

env_banner <- function() {
    cat("guidedPLS:", as.character(packageVersion("guidedPLS")),
        "at", find.package("guidedPLS"), "\n")
    cat("R:", R.version.string, "| BLAS:", extSoftVersion()[["BLAS"]], "\n")
    cat("OPENBLAS_NUM_THREADS:", Sys.getenv("OPENBLAS_NUM_THREADS", "(unset)"),
        "| OMP_NUM_THREADS:", Sys.getenv("OMP_NUM_THREADS", "(unset)"),
        "| cores:", parallel::detectCores(), "\n")
}
