# 🧬 SingleCellClustering — Technical Architecture & scRNA-seq Guide

This guide details the single-cell RNA-seq normalizations, Randomized SVD dimensionality reduction, and cell clustering algorithms in **SingleCellClustering**.

---

## 1. Bioinformatics Pipeline & Data Flow

```mermaid
flowchart TD
    subgraph Single-Cell Ingestion
        A[scRNA-seq UMI Count Matrix] --> B[SwiftDataFrame Ingestion]
        B --> C[Library Size Normalization & log1p Transform]
    end

    subgraph Dimensionality Reduction
        C --> D[SwiftCluster: RandomizedSVD PCA]
        D --> E[Low-Dimensional Embedding PC1..PCk]
    end

    subgraph Phenotyping & Marker Discovery
        E --> F[K-Means Clustering & DBSCAN Density Filter]
        F --> G[Differential Marker Gene Association]
        G --> H[Cell Type Annotation Atlas]
    end
```

---

## 2. Mathematical Foundations

### 2.1 Library Size Normalization & Variance Stabilization
For a raw Unique Molecular Identifier (UMI) count matrix with entries $C_{ij}$ representing counts for gene $j$ in single cell $i$, expressions are normalized to target scale factor $S = 10^4$:

$$
X_{ij} = \ln\left(1 + S \cdot rac{C_{ij}}{\sum_{g=1}^{G} C_{ig}}ight)
$$

---

### 2.2 Halko (2011) Randomized SVD for Fast PCA
For large gene expression matrices $X \in \mathbb{R}^{M 	imes N}$ ($M$ cells, $N$ genes), standard exact SVD is computationally prohibitive $O(\min(M^2 N, MN^2))$. `SwiftCluster` implements the randomized range finder:

1. Generate a Gaussian random projection matrix $\Omega \in \mathbb{R}^{N 	imes \ell}$, where sketch dimension $\ell = k + p$ (target rank $k$, oversampling parameter $p$).
2. Form the sample subspace matrix $Y$:

$$
Y = X \Omega \in \mathbb{R}^{M 	imes \ell}
$$

3. Compute QR decomposition to construct an orthonormal basis $Q$:

$$
Y = QR \quad 	ext{where } Q^T Q = I
$$

4. Project the original data into the low-dimensional subspace $B$:

$$
B = Q^T X \in \mathbb{R}^{\ell 	imes N}
$$

5. Compute compact SVD on matrix $B$:

$$
B = 	ilde{U} \Sigma V^T
$$

6. Recover left singular vectors of $X$:

$$
U = Q 	ilde{U}
$$

This reduces computational complexity to $O(MN \log k)$, providing dramatic speedups on high-dimensional genomic datasets.
