###############################################################################
# Lab Tutorial 2: The "Genomic Sub-typing" Data Architecture
# STA504B-8 High Dimensional Data Analysis
#
# Steps
#   1. Simulate a 100 x 10,000 gene-expression matrix (factor model / pathways)
#   2. Standard PCA with the dual-Gram trick (eigen of 100 x 100 matrix)
#   3. Scree plot + Score plot
#   4. 2D kernel density estimate of PC1 vs PC2
#   5. Standard PCA (5 PCs) vs Sparse PCA: reconstruction error + interpretability
#
# Packages: MASS (comes with R). elasticnet is optional - if it is installed
# the script also runs elasticnet::arrayspc (sparse PCA made for p >> n).
# If not, a built-in sparse PCA (same idea: soft/hard-thresholded loadings,
# Zou-Hastie-Tibshirani / Shen-Huang style) is used, so the script always runs.
###############################################################################

set.seed(504)
library(MASS)                 # for kde2d()
out_dir <- "plots"
dir.create(out_dir, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 1. SIMULATE DATA: n = 100 patients, p = 10,000 genes
# ---------------------------------------------------------------------------
# Idea (factor model):  X = F %*% L + E
#   F (n x 4)  = activity of 4 biological pathways in each patient
#   L (4 x p)  = which genes belong to which pathway (50 genes each)
#   E (n x p)  = pure noise (most of the 10,000 genes are noise)
# There are 3 true disease subtypes. Each subtype switches on one pathway.

n <- 100; p <- 10000
genes_per_pathway <- 50
n_pathways <- 4

subtype <- factor(rep(c("Subtype A", "Subtype B", "Subtype C"),
                      times = c(34, 33, 33)))

# Pathway activity per patient
F <- matrix(rnorm(n * n_pathways, sd = 0.5), n, n_pathways)
F[subtype == "Subtype A", 1] <- F[subtype == "Subtype A", 1] + 3   # pathway 1 ON
F[subtype == "Subtype B", 2] <- F[subtype == "Subtype B", 2] + 3   # pathway 2 ON
F[subtype == "Subtype C", 3] <- F[subtype == "Subtype C", 3] + 3   # pathway 3 ON
# pathway 4 = continuous biology (e.g. proliferation), not linked to subtype

# Gene loadings: genes 1-50 -> pathway 1, 51-100 -> pathway 2, ...
L <- matrix(0, n_pathways, p)
for (k in 1:n_pathways) {
  idx <- ((k - 1) * genes_per_pathway + 1):(k * genes_per_pathway)
  L[k, idx] <- runif(genes_per_pathway, 0.8, 1.2)   # highly correlated block
}
signal_genes <- 1:(n_pathways * genes_per_pathway)   # 200 true driver genes

E <- matrix(rnorm(n * p, sd = 1), n, p)              # noise for all genes
X <- F %*% L + E
colnames(X) <- paste0("Gene", 1:p)
rownames(X) <- paste0("Patient", 1:n)
cat("Data dimension:", dim(X), "(n x p)\n")

# ---------------------------------------------------------------------------
# 2. STANDARD PCA USING THE DUAL-GRAM TRICK
# ---------------------------------------------------------------------------
# Covariance S = X'X/(n-1) is 10,000 x 10,000 (~800 MB). Too big.
# Gram matrix G = X X' is only 100 x 100. Same non-zero eigenvalues!
#   If  G u = lambda u   then   v = X' u / sqrt(lambda)  is a PC loading.

Xc <- scale(X, center = TRUE, scale = FALSE)          # centre each gene
G  <- Xc %*% t(Xc)                                    # 100 x 100
eg <- eigen(G, symmetric = TRUE)

r      <- n - 1                                       # at most n-1 non-zero
lambda <- eg$values[1:r]
U      <- eg$vectors[, 1:r]

V      <- t(Xc) %*% U %*% diag(1 / sqrt(lambda))      # p x r loadings (unit length)
scores <- U %*% diag(sqrt(lambda))                    # n x r PC scores (= Xc %*% V)
pve    <- lambda / sum(lambda)                        # proportion of variance

cat("Smallest eigenvalue of G (should be ~0):", signif(eg$values[n], 3), "\n")
cat("Variance explained by PC1-PC5:", round(100 * pve[1:5], 1), "%\n")

# ---------------------------------------------------------------------------
# Bonus: distance concentration check (why raw-space clustering fails)
# ratio = (max distance - min distance) / min distance. Near 0 = all points
# look equally far apart, so clustering has nothing to work with.
# ---------------------------------------------------------------------------
contrast <- function(M) { d <- dist(M); (max(d) - min(d)) / min(d) }
cat("Distance contrast in raw 10,000-D space :", round(contrast(Xc), 3), "\n")
cat("Distance contrast in PC1-PC2 space      :", round(contrast(scores[, 1:2]), 3), "\n")

# ---------------------------------------------------------------------------
# 3. SCREE PLOT and SCORE PLOT
# ---------------------------------------------------------------------------
cols <- c("#1f77b4", "#d62728", "#2ca02c")[as.integer(subtype)]

png(file.path(out_dir, "scree_plot.png"), width = 1600, height = 1100, res = 200)
plot(1:20, 100 * pve[1:20], type = "b", pch = 19, col = "#1f77b4",
     xlab = "Principal component", ylab = "% variance explained",
     main = "Scree plot (first 20 PCs)")
abline(v = 2.5, lty = 2, col = "grey50")
text(2.6, max(100 * pve) * 0.9, "elbow after PC2: signal above, noise floor below", pos = 4, cex = 0.8)
invisible(dev.off())

png(file.path(out_dir, "score_plot.png"), width = 1600, height = 1300, res = 200)
plot(scores[, 1], scores[, 2], col = cols, pch = 19,
     xlab = sprintf("PC1 (%.1f%%)", 100 * pve[1]),
     ylab = sprintf("PC2 (%.1f%%)", 100 * pve[2]),
     main = "PCA score plot: patients in 2D")
legend("topright", legend = levels(subtype),
       col = c("#1f77b4", "#d62728", "#2ca02c"), pch = 19, bty = "n")
invisible(dev.off())

# ---------------------------------------------------------------------------
# 4. 2D KERNEL DENSITY ESTIMATE OF PC1, PC2
# ---------------------------------------------------------------------------
kd <- kde2d(scores[, 1], scores[, 2], n = 200)

png(file.path(out_dir, "kde_density_plot.png"), width = 1600, height = 1300, res = 200)
image(kd, col = hcl.colors(60, "YlOrRd", rev = TRUE),
      xlab = "PC1 score", ylab = "PC2 score",
      main = "2D kernel density of PC scores\n(each peak = a candidate patient subtype)")
contour(kd, add = TRUE, drawlabels = FALSE, col = "grey30")
points(scores[, 1], scores[, 2], pch = 20, cex = 0.6, col = cols)
invisible(dev.off())

# ---------------------------------------------------------------------------
# 5. STANDARD PCA vs SPARSE PCA
# ---------------------------------------------------------------------------
K <- 5                                    # number of components to compare
genes_per_comp <- 50                      # sparsity level: genes kept per PC

# Reconstruction error with any loading matrix W (p x K).
# Projects data onto span(W). Works even if sparse loadings are not orthogonal.
recon_error <- function(Xc, W) {
  Z    <- Xc %*% W
  Xhat <- Z %*% solve(crossprod(W), t(W))
  sum((Xc - Xhat)^2) / sum(Xc^2)          # relative error (0 = perfect)
}

# --- Built-in sparse PCA (works for p >> n, no p x p matrix) ---------------
# For each component: alternate u = Xv/|Xv|, z = X'u, keep only the
# 'm' largest |z| (L1/LASSO-type truncation), normalise -> v. Then deflate.
sparse_pca <- function(Xc, K, m, max_iter = 200, tol = 1e-8) {
  p <- ncol(Xc); W <- matrix(0, p, K); Xr <- Xc
  for (k in 1:K) {
    v <- svd(Xr, nu = 0, nv = 1)$v[, 1]            # warm start: ordinary PC
    for (it in 1:max_iter) {
      u <- Xr %*% v; u <- u / sqrt(sum(u^2))
      z <- drop(crossprod(Xr, u))
      z[rank(-abs(z)) > m] <- 0                    # zero all but top-m genes
      v_new <- z / sqrt(sum(z^2))
      if (sum((v_new - v)^2) < tol) { v <- v_new; break }
      v <- v_new
    }
    W[, k] <- v
    Xr <- Xr - (Xr %*% v) %*% t(v)                 # deflation
  }
  W
}

W_pca <- V[, 1:K]
W_spca <- NULL; spca_method <- "built-in sparse PCA (truncated power method)"

# Optional: elasticnet::arrayspc, the package's sparse PCA for microarrays
if (requireNamespace("elasticnet", quietly = TRUE)) {
  res <- tryCatch({
    # choose each L1 threshold so that about 'genes_per_comp' genes survive
    A    <- crossprod(Xc, Xc %*% W_pca)            # p x K, no p x p matrix
    para <- apply(abs(A), 2, function(a) 2 * sort(a, decreasing = TRUE)[genes_per_comp + 1])
    elasticnet::arrayspc(Xc, K = K, para = para, max.iter = 100)
  }, error = function(e) NULL)
  if (!is.null(res)) { W_spca <- res$loadings; spca_method <- "elasticnet::arrayspc" }
}
if (is.null(W_spca)) W_spca <- sparse_pca(Xc, K, genes_per_comp)
cat("Sparse PCA method used:", spca_method, "\n")

err_pca  <- recon_error(Xc, W_pca)
err_spca <- recon_error(Xc, W_spca)
nz_pca   <- colSums(abs(W_pca)  > 1e-10)
nz_spca  <- colSums(abs(W_spca) > 1e-10)

# How many selected genes are true pathway (driver) genes?
selected   <- which(rowSums(abs(W_spca) > 1e-10) > 0)
precision  <- mean(selected %in% signal_genes)

comparison <- data.frame(
  Model                  = c("Standard PCA (5 PCs)", "Sparse PCA (5 PCs)"),
  Relative_Recon_Error   = round(c(err_pca, err_spca), 4),
  Variance_Captured_pct  = round(100 * (1 - c(err_pca, err_spca)), 2),
  NonZero_Loadings_Total = c(sum(nz_pca), sum(nz_spca)),
  Genes_Used             = c(sum(rowSums(abs(W_pca) > 1e-10) > 0), length(selected))
)
print(comparison, row.names = FALSE)
cat("Non-zero loadings per PC (standard):", nz_pca, "\n")
cat("Non-zero loadings per PC (sparse)  :", nz_spca, "\n")
cat(sprintf("Of the %d genes Sparse PCA picked, %.0f%% are true pathway driver genes.\n",
            length(selected), 100 * precision))
write.csv(comparison, file.path(out_dir, "pca_vs_spca_comparison.csv"), row.names = FALSE)

# Loadings plot: standard PC1 vs sparse PC1
png(file.path(out_dir, "loadings_pca_vs_sparse.png"), width = 2000, height = 1100, res = 200)
par(mfrow = c(1, 2))
plot(W_pca[, 1], type = "h", col = "grey40", xlab = "Gene index", ylab = "Loading",
     main = sprintf("Standard PC1: %d non-zero genes", nz_pca[1]))
abline(v = max(signal_genes), lty = 2, col = "red")
plot(W_spca[, 1], type = "h", col = "#d62728", xlab = "Gene index", ylab = "Loading",
     main = sprintf("Sparse PC1: %d non-zero genes", nz_spca[1]))
abline(v = max(signal_genes), lty = 2, col = "red")
invisible(dev.off())

cat("\nAll plots saved in ./", out_dir, "\n", sep = "")
