# 🧬 SingleCellClustering — scRNA-seq Analysis & Clustering Guide

This guide details the mathematical transformations, matrix decompositions, and biological clustering techniques used in **SingleCellClustering**.

---

## 1. Single-Cell Data Preprocessing

Raw unique molecular identifier (UMI) counts $C_{ij}$ for gene $j$ in cell $i$ are library-size normalized and variance-stabilized via log1p transformation:

$$X_{ij} = \ln\left(1 + 10^4 \cdot \frac{C_{ij}}{\sum_{k} C_{ik}}\right)$$

---

## 2. Randomized SVD for Fast Dimensionality Reduction

To avoid expensive full SVD $O(\min(M^2 N, MN^2))$ on large single-cell matrices, `SwiftCluster` implements the Halko (2011) randomized range finder:

1. Draw Gaussian test matrix $\Omega \in \mathbb{R}^{N \times \ell}$ where $\ell = k + p$.
2. Form sample matrix $Y = X \Omega$.
3. Compute QR factorization $Y = QR$.
4. Project $B = Q^T X$ and perform compact SVD on $B = \tilde{U} \Sigma V^T$.
5. Reconstruct left singular vectors $U = Q \tilde{U}$.
