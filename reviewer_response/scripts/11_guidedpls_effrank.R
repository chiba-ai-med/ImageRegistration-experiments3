# Kidney guided-PLS with the effective-rank component rule (production).
#
# The stored kidney guided-PLS fit has d = (575.75, 400.58, 320.24, 5.1e-13):
# the 4th axis is numerically zero and rotation-ambiguous, and the column
# standardisation in kNNWarping inflates it to unit variance, so the old
# 4-component warping depends on solver round-off (v1.3.1 check:
# old/SVD/QR give CC 0.7796/0.7822/0.7749 at r=4 but all agree at
# CC 0.7788275995 with identical neighbours at r=3). kNNWarping in
# src/Functions.R now caps r at the effective rank (d_i/d_1 > 1e-8); this
# script re-derives the kidney production warping from the stored fit with
# that rule and writes it to reviewer_response/output/kidney/guidedpls_effrank/.
# The published output/kidney/guidedpls/ is left untouched (r=4 diagnostic).
# Brain is unaffected (effective rank 118 >= 18) and is not re-run.
#
# Run: ~/anaconda3/envs/r-guidedpls/bin/Rscript \
#          reviewer_response/scripts/11_guidedpls_effrank.R

stopifnot(file.exists("CLAUDE.md"))
suppressMessages(library(RANN))

# take only the needed functions from src/Functions.R (its library() lines
# pull Bioconductor annotation packages this step does not use)
for (e in parse("src/Functions.R")) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) &&
        is.name(e[[2]]) &&
        as.character(e[[2]]) %in% c("kNNWarping", "cor_combination",
                                    "get_markers")) {
        eval(e)
    }
}
stopifnot(exists("kNNWarping"), exists("cor_combination"),
          exists("get_markers"))
# the rank guard must be present in the sourced copy
stopifnot(any(grepl("1e-0?8", deparse(kNNWarping))))

ds <- "kidney"
markers <- get_markers(ds)

cat("loading stored fit output/kidney/guidedpls/guidedpls.RData ...\n")
rdata <- "output/kidney/guidedpls/guidedpls.RData"
load(rdata)                                    # out (fit), out2 (old warp)
dvec <- if (!is.null(out$d)) out$d else out$res$d
stopifnot(!is.null(dvec), !is.null(out$scoreX1), !is.null(out$scoreX2))
eff <- sum(dvec / dvec[1] > 1e-8)
cat("singular values:", format(dvec, digits=6), "\n")
cat("effective rank (d_i/d_1 > 1e-8):", eff, "\n")
stopifnot(eff == 3)

# inputs: verified RDS cache (bit-equal to the CSVs per
# reviewer_response/v1.3.1_check/inputs_check.csv), else the CSVs
rds <- "reviewer_response/v1.3.1_check/work/kidney_inputs.rds"
if (file.exists(rds)) {
    inp <- readRDS(rds)
    source_all_exp <- as.data.frame(inp$X1)
    target_all_exp <- as.data.frame(inp$X2)
    rm(inp)
} else {
    source_all_exp <- read.csv("data/kidney/source/all_exp.csv")
    target_all_exp <- read.csv("data/kidney/target/all_exp.csv")
}
source_anatomy <- read.csv("data/kidney/source/anatomy.csv")

# marker columns only: colMeans transfer is per-column, so restricting
# source_all_exp to the evaluated markers changes nothing downstream.
# A second column keeps apply() in kNNWarping on its matrix path.
pad <- setdiff(colnames(source_all_exp), markers$source)[1]
src_mk <- source_all_exp[, c(markers$source, pad), drop=FALSE]

cat("kNNWarping (r capped by effective rank), k=11 ...\n")
out2new <- kNNWarping(out, src_mk, source_anatomy, r=18, k=11)
warped <- as.data.frame(out2new$warped_exp)[, markers$source, drop=FALSE]

cc <- cor_combination(warped, target_all_exp,
                      markers$source, markers$target)
cat("CC:", format(cc, digits=12), "\n")

# cross-check against the v1.3.1 verification (r=3 diagnostic: old/SVD/QR
# all gave 0.7788275995 with identical neighbour sets)
ref <- 0.7788275995
stopifnot(abs(mean(cc) - ref) < 1e-9)

outdir <- "reviewer_response/output/kidney/guidedpls_effrank"
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
write.csv(warped, file.path(outdir, "warped_markers.txt"), row.names=FALSE)
outcc <- file.path(outdir, "cc.csv")
writeLines(paste0('"', markers$source, '" ',
                  vapply(seq_along(markers$source), function(i)
                      paste(format(cc[i], digits=17), collapse=" "),
                      character(1))), outcc)
meta <- data.frame(
    created=format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    script="reviewer_response/scripts/11_guidedpls_effrank.R",
    fit_source=rdata,
    rule="r = min(18, sum(d/d[1] > 1e-8)) in src/Functions.R::kNNWarping",
    r_requested=18L, r_used=eff, k_nn=11L,
    d=paste(format(dvec, digits=17), collapse=";"),
    mean_cc=mean(cc),
    old_r4_mean_cc=0.779575543221928,
    crosscheck_ref=ref,
    R_version=R.version.string,
    RANN_version=as.character(packageVersion("RANN")))
write.csv(meta, file.path(outdir, "meta.json.csv"), row.names=FALSE)
cat("wrote", outdir, "\n")
