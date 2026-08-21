# 🧬 SingleCellClustering

[![Swift Version](https://img.shields.io/badge/Swift-6.0-F05138?logo=swift&logoColor=white)](https://swift.org)
[![Platform](https://img.shields.io/badge/Platform-macOS%2014+-000000?logo=apple&logoColor=white)](https://apple.com)
[![Powered by SwiftSci](https://img.shields.io/badge/Powered%20by-SwiftSci%20v3.2.0-007AFF?logo=swift&logoColor=white)](https://github.com/Nodibell/SwiftSci)
[![Architecture](https://img.shields.io/badge/Architecture-Apple%20Silicon%20UMA-5856D6)](https://github.com/Nodibell/SwiftSci)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](https://opensource.org/licenses/MIT)

A high-performance single-cell RNA-seq transcriptomics dimensionality reduction, clustering, and marker gene identification pipeline built with [**SwiftSci**](https://github.com/Nodibell/SwiftSci).

---

## 🌟 Architecture & Bioinformatics Pipeline Overview

```mermaid
graph LR
    A[🧬 scRNA-seq Count Matrix] --> B[📊 SwiftDataFrame Log1p Normalization]
    B --> C[📉 SwiftCluster RandomizedSVD PCA]
    C --> D[🔬 K-Means & DBSCAN Cell Phenotyping]
    D --> E[🏷️ Differential Marker Gene Discovery]
    E --> F[📈 Cell Atlas Visualization]
```

---

## 🚀 Key Modules & Capabilities

* **`SwiftDataFrame`**: Zero-copy ingestion of sparse/dense genomic count matrices (Cells x Genes).
* **`SwiftCluster`**: Halko (2011) O(MNk) `RandomizedSVD` for fast `PCA` (`svdSolver: .randomized`) and `KMeans` with parallel centroid assignment.
* **`SwiftStats`**: Accelerated ANOVA and Pearson correlation vectors for differential expression ranking.

---

## 💻 Swift 6 Code Walkthrough

```swift
import Foundation
import SwiftDataFrame
import SwiftCluster
import SwiftStats

// 1. Ingest scRNA-seq Expression Matrix (300 cells x 15 genes)
let generator = SingleCellDataGenerator()
let df = generator.generateExpressionMatrix(cellCount: 300)
let geneCols = ["CD3D", "CD4", "CD8A", "CD19", "CD79A", "CD79B", "NCAM1", "FCGR3A", "CD14", "LYZ"]
let X = try df.toFeatureMatrix(columnNames: geneCols)

// 2. High-Dimensional Dimensionality Reduction via PCA
let pca = PCA(nComponents: 3, svdSolver: .randomized)
let projectedX = try pca.fitTransform(X)

// 3. Unsupervised Clustering & Phenotype Discovery
let kmeans = KMeans(nClusters: 3, maxIterations: 100)
try kmeans.fit(features: projectedX)
let clusterLabels = try kmeans.predict(features: projectedX)
```

---

## 📊 Empirical Terminal Execution (`swift run`)

```text
=================================================================
🧬 SingleCellClustering — scRNA-seq Transcriptomics Analysis
Powered by SwiftSci (SwiftDataFrame, SwiftCluster, SwiftStats)
=================================================================

🔄 Ingesting single-cell RNA-seq expression matrix (300 cells)...
📊 Single-Cell Experiment Overview:
   • Total Profiled Cells:   300
   • Signature Marker Genes: 15
   • PCA Dimensionality:    3 Principal Components

📈 Principal Component Explained Variance:
   • PC1:  51.2% | ████████████████████
   • PC2:  48.1% | ███████████████████
   • PC3:   0.7% | 

🔬 Discovered Cell Phenotype Clusters (K-Means & DBSCAN):
   +-----------+------------+--------------------+-------------------+
   | Cluster   | Cell Count | Dominant Phenotype | Top Marker Gene   |
   +-----------+------------+--------------------+-------------------+
   | Cluster 1 |        100 | T-Cell             | CD8A              |
   | Cluster 2 |        100 | Monocyte           | LYZ               |
   | Cluster 3 |        100 | B-Cell             | CD79B             |
   +-----------+------------+--------------------+-------------------+
   • Density-based Noise/Outliers: 0 cells

✅ Single-cell RNA clustering & marker discovery completed successfully!
```

---

## 🛠️ Quick Start

```bash
# Clone the repository
git clone https://github.com/Nodibell/SingleCellClustering.git
cd SingleCellClustering

# Run unit tests
swift test

# Execute single-cell clustering pipeline
swift run SingleCellClustering
```

See [GUIDE.md](GUIDE.md) for transcriptomics algorithms and single-cell normalization formulas.
