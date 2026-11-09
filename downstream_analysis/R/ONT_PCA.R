# ONT_PCA.R
# ONT PCA Step IV: top 50 PCs of the top 1M CpG matrix with prcomp (CpGs centered, not scaled)
# Rscript ONT_PCA.R 1000000 1M_ONT_PCA
# Arguments: number of top-ranked CpGs to use, output folder
# Output: prcomp.rds, pc_scores.tsv, sdev_pct_var.tsv (% of total variance), loadings.tsv.gz

library(data.table)
a <- commandArgs(TRUE); n <- as.integer(a[1]); out <- a[2]
work <- file.path(Sys.getenv("HOME"), "ont_imp")
f <- file.path(work, "top1M_ranked.tsv")
samples <- readLines(file.path(work, "samples.txt")); ns <- length(samples)

# reading the first n ranked CpGs; each line fills one column, giving samples x CpGs

ids <- readLines(pipe(paste("head -n", n, f, "| cut -f2")))
x <- matrix(scan(pipe(paste("head -n", n, f, "| cut -f3-")), what = double(), n = n * ns, sep = "\t", quiet = TRUE), nrow = ns)

# stopping if the matrix is incomplete or values fall outside 0-100

rg <- range(x)
if (length(ids) != n || any(!nzchar(ids)) || ncol(x) != n || rg[1] < 0 || rg[2] > 100) { cat("READ FAIL\n"); quit(status = 1) }
dimnames(x) <- list(samples, ids)

# total variance across CpGs, used to check the PCA

tv <- sum(apply(x, 2, var))

p <- prcomp(x, center = TRUE, scale. = FALSE, rank. = 50); rm(x); gc()

# sum of all PC variances should equal the total variance

ok <- abs(sum(p$sdev^2) / tv - 1) < 1e-6; if (!ok) { cat("check FAIL\n"); quit(status = 1) }

dir.create(out, showWarnings = FALSE)
saveRDS(p, file.path(out, "prcomp.rds"))
fwrite(data.table(sample = rownames(p$x), p$x), file.path(out, "pc_scores.tsv"), sep = "\t")
fwrite(data.table(pc = seq_along(p$sdev), sdev = p$sdev, pct_var = 100 * p$sdev^2 / sum(p$sdev^2)), file.path(out, "sdev_pct_var.tsv"), sep = "\t")
fwrite(data.table(cpg = rownames(p$rotation), p$rotation), file.path(out, "loadings.tsv.gz"), sep = "\t")
