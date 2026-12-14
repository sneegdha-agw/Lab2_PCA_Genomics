# Genomic Sub-typing with PCA and Sparse PCA

## Project Overview

This project studies a common problem in cancer genomics: finding
**patient subtypes** when there are far more genes than patients.

Imagine a research team that has measured the expression of **10,000
genes** in only **100 patients**. The clinical team wants to group the
patients into disease subtypes so each group can receive targeted
therapy. However, there are many more variables than observations
(`p ≫ n`). The data cannot be plotted, and distance-based clustering
fails because every patient looks almost equally far from every other
patient (the *curse of dimensionality*).

The project shows how dimension reduction solves this problem using:

-   **Principal Component Analysis (PCA)** — to find a low-dimensional
    view of the patients
-   **Sparse PCA** — to find the small set of genes that drive each
    component

The analysis is performed in R using simulated gene expression data.

## The Scenario

You are a Bioinformatics Architect working on a cancer research project.
You have gene expression data for p = 10,000 genes across n = 100
patients. The clinical team wants to cluster patients into distinct
disease subtypes for targeted therapy. Because p ≫ n, visualising the
data is impossible, and distance-based clustering algorithms fail due to
distance concentration. The clinical team needs a low-dimensional
representation that captures the biological signal while filtering out
the noise.

| Item | Value |
|---|---|
| Number of genes (`p`) | 10,000 |
| Number of patients (`n`) | 100 |
| True disease subtypes | 3 |
| True driver genes | 200 (4 pathways × 50 genes) |
| Main issue | Far more genes than patients |

The data is simulated with a **factor model**: each subtype switches on
one gene pathway, the genes in a pathway are highly correlated, and the
remaining 9,800 genes are pure noise. This gives a simple example of how
real gene pathways behave.

> **Note:** The dataset is simulated for this project. It is not real
> patient data.

## Repository Files

| File | Description |
|---|---|
| `Lab2_PCA_Genomics.R` | R script for the full analysis |
| `PartA_Theory.docx` | Part A: answers to the theoretical questions |
| `PartB_Results.docx` | Part B: results, plots and discussion |
| `plots/scree_plot.png` | Scree plot of the first 20 PCs |
| `plots/score_plot.png` | PC1 vs PC2 score plot |
| `plots/kde_density_plot.png` | 2D kernel density of the PC scores |
| `plots/loadings_pca_vs_sparse.png` | Gene loadings: standard vs sparse PC1 |
| `plots/pca_vs_spca_comparison.csv` | Reconstruction error comparison table |

## What the Project Does

### 1. Simulates Gene Expression Data

A factor model `X = F·L + E` is used to generate a **100 × 10,000**
matrix (100 patients as rows, 10,000 genes as columns).

-   `F` = how active each of the 4 pathways is in each patient
-   `L` = which genes belong to which pathway
-   `E` = random noise added to every gene

Subtype A has pathway 1 switched on, Subtype B has pathway 2, and
Subtype C has pathway 3. Pathway 4 varies between patients but is not
linked to any subtype.

### 2. Shows Why the Raw Data Cannot Be Clustered

In 10,000 dimensions, the noise from about 9,800 irrelevant genes is
added to every patient-to-patient distance. This makes all distances
nearly the same.

To measure this, the project calculates the **distance contrast**,
`(max distance − min distance) / min distance`. A value near zero means
all patients look equally far apart.

| Space | Distance contrast |
|---|---|
| Raw data (10,000 genes) | 0.09 |
| PC1–PC2 scores | 150 |

After PCA, the contrast increases more than **1,000-fold**, so clusters
become visible.

### 3. Performs PCA Using the Dual-Gram Trick

The usual covariance matrix would be **10,000 × 10,000** (about 800 MB of
memory). Instead, the project eigen-decomposes the much smaller
**100 × 100 Gram matrix** `XXᵀ`, which has the same non-zero
eigenvalues. The gene loadings are then recovered from the patient-space
eigenvectors.

Because the data is centred, the covariance matrix can have at most:

\[ n - 1 = 100 - 1 = 99 \]

non-zero eigenvalues.

| Measure | Result |
|---|---|
| Size of matrix decomposed | 100 × 100 (instead of 10,000 × 10,000) |
| Maximum non-zero eigenvalues | 99 |
| 100th eigenvalue | ≈ `3.6 × 10⁻¹²` (zero) |
| Zero eigenvalues of the full covariance | 9,901 |

### 4. Uses a Scree Plot to Choose the Number of Components

![Scree plot](plots/scree_plot.png)

| Component | PC1 | PC2 | PC3 | PC4 | PC5 |
|---|---|---|---|---|---|
| % variance explained | 2.9 | 2.5 | 1.2 | 1.2 | 1.2 |

-   PC1 and PC2 stand clearly above the rest.
-   From PC3 onward the values are almost flat. This flat "noise floor"
    is what pure noise looks like.
-   The percentages are small because about 98% of the total variance is
    noise. This is realistic for genomic data.

### 5. Visualises the Patient Subtypes

**Score plot**

![Score plot](plots/score_plot.png)

**2D kernel density estimate**

![KDE density plot](plots/kde_density_plot.png)

**What this tells us:**

-   In just two dimensions, the patients separate into three clear
    groups.
-   The density plot has **three distinct peaks**, one for each subtype.
-   The groups match the true simulated subtypes exactly, so a simple
    clustering method (such as k-means with k = 3) on the PC scores would
    recover them.

### 6. Compares Standard PCA with Sparse PCA

Standard PCA gives every gene a non-zero weight, so each component is a
mix of all 10,000 genes. Sparse PCA adds a LASSO / Elastic Net penalty
that forces most weights to exactly zero. Here each sparse component was
limited to 50 genes.

![Loadings comparison](plots/loadings_pca_vs_sparse.png)

| Model (5 components) | Reconstruction error | Variance captured | Non-zero loadings | Genes used |
|---|---|---|---|---|
| Standard PCA | 0.9115 | 8.85% | 50,000 | 10,000 |
| Sparse PCA | 0.9625 | 3.75% | 250 | 250 |

**What this tells us:**

-   Standard PCA has a lower reconstruction error. This is expected,
    because PCA is the best possible linear method under least-squares
    error.
-   But much of the extra variance standard PCA captures is noise spread
    across thousands of irrelevant genes.
-   Sparse PCA uses **250 genes instead of 10,000**, a 40-fold reduction.
-   **77%** of the genes chosen by Sparse PCA are true pathway driver
    genes. The first four sparse components recover the four simulated
    pathways; the fifth has no real pathway left and picks noise genes,
    which suggests 4 components would be enough.

## Main Conclusion

When there are far more genes than patients, the raw data cannot be
visualised or clustered reliably: noise from thousands of genes makes
every patient look the same distance apart. In this example, PCA reduced
10,000 genes to two components and revealed three clear patient subtypes.

However, standard PCA components use every gene, so they cannot be
turned into a clinical test. Sparse PCA gives up a little reconstruction
accuracy but produces a short list of genes for each component, and most
of those genes are the real biological drivers.

**Overall, the project shows that PCA rescues the analysis from the
curse of dimensionality, and Sparse PCA turns the result into actionable
clinical insight.**

## Tools and Packages

-   **R**
-   `MASS` -- 2D kernel density estimation (`kde2d`)
-   `elasticnet` -- Sparse PCA (`arrayspc`), optional; the script
    includes a built-in sparse PCA if this package is not installed

## How to Run

1.  Install R and RStudio.

2.  Install the required packages:

    ``` r
    install.packages("MASS")
    install.packages("elasticnet")
    ```

3.  Open `Lab2_PCA_Genomics.R` in RStudio.

4.  Run the script. It takes a few seconds and saves all plots and the
    comparison table into the `plots/` folder.

## Important Limitations

-   The gene expression data is simulated and does not represent real
    patients.
-   The experiment uses one particular factor structure (4 pathways of
    50 genes, 3 subtypes). Real pathways overlap and vary in size.
-   Results may change with a different random seed or different
    simulation settings.
-   The true subtypes are known here only because the data is simulated;
    in real data they would need to be validated clinically.
-   The number of genes per sparse component (50) was fixed for
    simplicity; in practice it should be tuned, for example by
    cross-validation.
-   The results are for educational and statistical analysis, not
    medical advice.

## Author

**Name:** Sneegdha Agarwal
**Course:** STA504B-8 High Dimensional Data Analysis — Lab Tutorial 2
