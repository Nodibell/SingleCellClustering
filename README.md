# 🧬 SingleCellClustering

A high-performance single-cell RNA-seq transcriptomics clustering and cell phenotype discovery pipeline built with **SwiftSci** on Apple Silicon.

## 🌟 Highlights
- **Genomic Matrix Ingestion**: Processing high-dimensional gene expression matrices via `SwiftDataFrame`.
- **Dimensionality Reduction**: Principal Component Analysis (PCA) accelerated with Apple Accelerate LAPACK & MLX GPU kernels (`SwiftCluster`).
- **Unsupervised Cell Clustering**: K-Means clustering and density-based DBSCAN for phenotype discovery and outlier/doublet filtering.
- **Marker Gene Association**: Automatic ranking and mapping of top differential marker genes to cell clusters.

## 🚀 Running the Project

```bash
swift run SingleCellClustering
```

### Running Tests
```bash
swift test
```
