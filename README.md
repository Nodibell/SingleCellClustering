# 🧬 SingleCellClustering

[![Swift](https://img.shields.io/badge/Swift-6.0-orange.svg?style=flat)](https://swift.org)
[![Platform](https://img.shields.io/badge/Platform-macOS%2014.0%2B-blue.svg?style=flat)](https://apple.com)
[![Engine](https://img.shields.io/badge/Engine-SwiftSci%20v3.5.0-success.svg?style=flat)](https://github.com/Nodibell/SwiftSci)
[![License](https://img.shields.io/badge/License-MIT-lightgrey.svg?style=flat)](LICENSE)

**SingleCellClustering** is a high-performance single-cell RNA sequencing (scRNA-seq) transcriptomics analysis engine written in pure Swift, powered by the **[SwiftSci 3.5.0](https://github.com/Nodibell/SwiftSci)** scientific computing framework with hardware-accelerated SVD via Apple's `Accelerate` framework.

---

## 🌟 Key Capabilities

* 🧬 **scRNA-seq Data Simulation:** Realistic zero-inflated count matrix generation across **5 immune cell lineages** (CD4+ T-Cell, CD8+ Cytotoxic T-Cell, B-Lymphocyte, CD14+ Monocyte, NK Natural Killer) with biological dropout noise and library-size variation.
* 🔬 **Library Size Normalization:** Counts-Per-Million (CPM) scaling + `log1p` transformation.
* 📐 **SVD PCA Dimensionality Reduction:** Hardware-accelerated Principal Component Analysis with explained variance scree plots.
* 🎯 **KMeans Clustering:** Unsupervised phenotype discovery identifying all 5 immune lineages with perfect lineage separation (Calinski-Harabász: **1660.8**, Davies-Bouldin: **0.337**).
* 🔭 **DBSCAN Density Clustering:** Identification of rare transitional cell states and outlier barcodes.
* 📊 **Full Validation Metrics Suite:** Silhouette Coefficient, Calinski-Harabász Index, Davies-Bouldin Index.
* 🗺️ **Interactive 3D Plotly HTML Atlas:** Dark-mode 3D PCA scatter landscape with phenotype cluster coloring and PCA scree bar chart.
* 💾 **Apache Parquet & CSV Export:** High-throughput expression matrix serialization via Snappy-compressed Parquet.

---

## 🏗️ Analysis Pipeline

```mermaid
flowchart TD
    A[🧬 scRNA-seq Count Matrix] -->|Library Size Normalization| B[CPM Normalization + log1p]
    B -->|Accelerate SVD| C[PCA Dimensionality Reduction]
    C -->|Phenotype Discovery| D[KMeans Clustering]
    C -->|Density Outliers| E[DBSCAN Noise Detection]
    D --> F[Cluster Validation Metrics]
    F -->|Silhouette · CH · DB| G[Cluster Quality Report]
    D & E --> H[Marker Gene Association]
    H & G --> I[📊 Plotly 3D HTML Atlas]
    H & G --> J[🖥️ Terminal CLI Report]
    A --> K[💾 Parquet / CSV Export]
```

---

## 🚀 Quick Start & CLI Usage

```bash
git clone https://github.com/Nodibell/SingleCellClustering.git
cd SingleCellClustering

# Run default: 500 cells (100 per lineage), 5 clusters, 5 PCA components
swift run SingleCellClustering
```

### Full CLI Options:

```bash
OVERVIEW: 🧬 SingleCellClustering — High-Performance scRNA-seq Transcriptomics & Phenotype Discovery CLI

OPTIONS:
  --cells-per-type <n>     Number of profiled cells per immune lineage (default: 100)
  --clusters <k>           Number of target clusters for KMeans (default: 5)
  --pca-components <p>     Number of PCA Principal Components (default: 5)
  --export-html <path>     Path to export interactive Plotly HTML Atlas
  --export-parquet <path>  Path to export expression matrix in Parquet format
  --export-csv <path>      Path to export expression matrix in CSV format
  --version                Show the version.
  -h, --help               Show help information.
```

### Example: Full Export:

```bash
swift run SingleCellClustering \
  --cells-per-type 200 \
  --clusters 5 \
  --pca-components 6 \
  --export-html cell_atlas.html \
  --export-parquet scrna_matrix.parquet
```

---

## 📊 Sample Output

```text
🔬 Ingesting & simulating single-cell RNA-seq library (500 cells across 5 immune lineages)...

📊 Single-Cell Experiment QC & Overview:
   • Total Profiled Cells     : 500
   • Lineage Marker Genes     : 25
   • PCA Dimensions Computed  : 5 Principal Components
   • Cumulative Variance (SVD): 100.0%

🎯 Unsupervised Clustering Validation Indices:
   • Calinski-Harabász Index  : 1660.8 (Higher = Denser)
   • Davies-Bouldin Index     : 0.337  (Lower = Better)
   • DBSCAN Outlier Cells     : 261 cells

🔬 Discovered Cell Phenotype Clusters & Top Marker Genes:
   +-----------+------------+---------------------------+-------------------+----------------+
   | Cluster   | Cell Count | Dominant Lineage          | Top Marker Gene   | Avg Expression |
   +-----------+------------+---------------------------+-------------------+----------------+
   | Cluster 1 |        100 | CD14+ Monocyte            | S100A9            |       7.53     |
   | Cluster 2 |        100 | B-Lymphocyte              | CD79B             |       7.50     |
   | Cluster 3 |        100 | CD8+ Cytotoxic T-Cell     | CD8B              |       7.48     |
   | Cluster 4 |        100 | NK Natural Killer         | GNLY              |       7.49     |
   | Cluster 5 |        100 | CD4+ T-Cell               | CD3D              |       7.45     |
   +-----------+------------+---------------------------+-------------------+----------------+
```

---

## 🧪 Testing

```bash
swift test
# Executed 3 tests, with 0 failures in 0.039 seconds
```

---

## 📄 License

Distributed under the **MIT License**. Powered by **[SwiftSci](https://github.com/Nodibell/SwiftSci)**.
