## PACBIO_PCA.R
# Used in: downstream_analysis/wdl/PACBIO_PCA.wdl, Step V (PCA), task run_pca
# Top 50 PCs of the top 1M CpG matrix, computed from the sample x sample cross-product matrix
# PC scores = eigenvectors scaled by the square roots of the eigenvalues, which is equivalent to prcomp scores
# Input: matrix file (rows = CpGs, first column = start, other columns = samples)
# Output: pc_scores.csv, loadings.csv, variance_explained.csv (SD of each PC)

.libPaths(c("/tmp/rlibs", .libPaths()))
library(data.table)

args <- commandArgs(trailingOnly = TRUE)
matrix_file <- args[1]

# reading the matrix; CpG start positions become row names

dt <- fread(matrix_file)
ids <- make.unique(as.character(dt$start))
dt$start <- NULL

mat <- as.matrix(dt)
rownames(mat) <- ids
rm(dt); gc()

# uncentered matrix saved for later use

saveRDS(mat, "matrix_for_numsv.rds")

k <- 50
n <- ncol(mat)

# centering each CpG on its mean across samples

row_means <- rowMeans(mat)
mat_c <- mat - row_means
rm(mat); gc()

# eigen decomposition of the sample x sample cross-product matrix

S <- crossprod(mat_c)
eig <- eigen(S, symmetric = TRUE)

eigvals <- eig$values[1:k]
eigvals[eigvals < 0] <- 0
U <- eig$vectors[, 1:k]
d <- sqrt(eigvals)

# PC scores, loadings and PC standard deviations

scores <- U %*% diag(d)
loadings <- (mat_c %*% U) %*% diag(1 / d)
sdev <- d / sqrt(n - 1)

rownames(scores) <- colnames(mat_c)
rownames(loadings) <- rownames(mat_c)

write.csv(scores, "pc_scores.csv")
write.csv(loadings, "loadings.csv")
write.csv(sdev, "variance_explained.csv")
