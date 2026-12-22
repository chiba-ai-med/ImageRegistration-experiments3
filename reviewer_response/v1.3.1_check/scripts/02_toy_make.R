# Fixed-seed toy data for the stagewise old-vs-new comparison.
# 6 categories: 4 shared, 1 source-only (SRC_ONLY), 1 target-only (TGT_ONLY),
# plus an all-shared positive control (first 4 categories only).
source("reviewer_response/v1.3.1_check/scripts/00_helpers.R")
set.seed(20261222)

n1 <- 60; n2 <- 80; p1 <- 25; p2 <- 30
cats <- c("A", "B", "C", "D", "SRC_ONLY", "TGT_ONLY")
lab1 <- sample(c("A","B","C","D","SRC_ONLY"), n1, replace=TRUE)
lab2 <- sample(c("A","B","C","D","TGT_ONLY"), n2, replace=TRUE)
onehot <- function(lab, cats) {
    Y <- matrix(0, length(lab), length(cats), dimnames=list(NULL, cats))
    Y[cbind(seq_along(lab), match(lab, cats))] <- 1
    Y
}
Y1 <- onehot(lab1, cats); Y2 <- onehot(lab2, cats)
mu_cat <- matrix(rnorm(length(cats) * 5), length(cats), 5,
                 dimnames=list(cats, NULL))
X1 <- matrix(rnorm(n1 * p1), n1, p1); X2 <- matrix(rnorm(n2 * p2), n2, p2)
X1[, 1:5] <- X1[, 1:5] + 2 * mu_cat[lab1, ]
X2[, 1:5] <- X2[, 1:5] + 2 * mu_cat[lab2, ]
colnames(X1) <- paste0("f1_", seq_len(p1))
colnames(X2) <- paste0("f2_", seq_len(p2))

saveRDS(list(X1=X1, X2=X2, Y1=Y1, Y2=Y2, cats=cats),
        file.path(WORK, "toy_inputs.rds"))
# flat CSVs for the Python-side aggrPCA cross-check
write.csv(X1, file.path(WORK, "toy_X1.csv"), row.names=FALSE)
write.csv(X2, file.path(WORK, "toy_X2.csv"), row.names=FALSE)
write.csv(Y1, file.path(WORK, "toy_Y1.csv"), row.names=FALSE)
write.csv(Y2, file.path(WORK, "toy_Y2.csv"), row.names=FALSE)
cat("toy inputs written:", n1, "x", p1, "/", n2, "x", p2, "\n")
