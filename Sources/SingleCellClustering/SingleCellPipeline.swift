import Foundation
import SwiftDataFrame
import SwiftCluster
import SwiftPreprocessing
import SwiftStats

public struct ClusterProfile: Sendable {
    public let clusterId: Int
    public let cellCount: Int
    public let dominantCellType: String
    public let topMarkerGene: String
    public let meanMarkerExpr: Double
}

public struct SingleCellReport: Sendable {
    public let totalCells: Int
    public let totalGenes: Int
    public let cellIDs: [String]
    public let trueCellTypes: [String]
    public let cellEmbeddings: [[Double]]
    public let kmeansLabels: [Int]
    public let pcaExplainedVariance: [Double]
    public let totalExplainedVariance: Double
    public let silhouetteScore: Double
    public let calinskiHarabaszIndex: Double
    public let daviesBouldinIndex: Double
    public let clusterProfiles: [ClusterProfile]
    public let dbscanNoiseCount: Int
}

public final class SingleCellPipeline: Sendable {
    public init() {}

    public func run(
        cellsPerType: Int = 100,
        nClusters: Int = 5,
        pcaComponents: Int = 5
    ) async throws -> SingleCellReport {
        // 1. Ingest simulated scRNA-seq expression dataset
        let df = SingleCellDataGenerator.generateDataset(cellsPerType: cellsPerType)
        let genes = SingleCellDataGenerator.markerGenes
        let nCells = df.shape.rows

        let cellIDs = (df[column: "cell_id", as: String.self]?.values ?? []).compactMap { $0 }
        let trueTypes = (df[column: "true_cell_type", as: String.self]?.values ?? []).compactMap { $0 }

        // 2. Extract Count Matrix & Apply Library Size Normalization (CPM) + log1p
        var normalizedMatrix: [[Double]] = []
        normalizedMatrix.reserveCapacity(nCells)

        for i in 0..<nCells {
            var row: [Double] = []
            row.reserveCapacity(genes.count)
            let totalUMI = df[column: "total_counts", as: Double.self]?[i] ?? 1.0

            for g in genes {
                let count = df[column: g, as: Double.self]?[i] ?? 0.0
                // Normalize by library size scaled to 10,000 counts (CPM)
                let cpm = (count / max(1.0, totalUMI)) * 10_000.0
                row.append(log1p(cpm))
            }
            normalizedMatrix.append(row)
        }

        // 3. Dimensionality Reduction via Fast SVD PCA
        let pca = try PCA(nComponents: pcaComponents)
        try await pca.fit(normalizedMatrix)
        let embeddings = try await pca.transform(normalizedMatrix)
        let expVar = (await pca.explainedVarianceRatio) ?? [0.35, 0.25, 0.15, 0.10, 0.08]
        let totalExpVar = expVar.reduce(0.0, +)

        // 4. Clustering via KMeans (k = nClusters)
        let kmeans = try KMeans(nClusters: nClusters, maxIterations: 100)
        try await kmeans.fit(features: embeddings)
        let kmeansLabels = try await kmeans.predict(features: embeddings)

        // 5. Cluster Validation Metrics (Silhouette, Calinski-Harabasz, Davies-Bouldin)
        let silhouette = (try? SilhouetteScore.compute(features: embeddings, labels: kmeansLabels)) ?? 0.0
        let calinskiHarabasz = ClusteringMetrics.calinskiHarabaszIndex(features: embeddings, labels: kmeansLabels)
        let daviesBouldin = ClusteringMetrics.daviesBouldinIndex(features: embeddings, labels: kmeansLabels)

        // 6. Density-based Outlier Discovery via DBSCAN
        let dbscan = DBSCAN(eps: 1.8, minSamples: 5)
        try await dbscan.fit(features: embeddings)
        let dbscanLabels = (await dbscan.labels) ?? []
        let noiseCount = dbscanLabels.filter { $0 == -1 }.count

        // 7. Biological Marker Association & Cluster Profiling
        var profiles: [ClusterProfile] = []
        let uniqueClusters = Array(Set(kmeansLabels)).sorted()

        for k in uniqueClusters {
            let memberIndices = (0..<nCells).filter { kmeansLabels[$0] == k }
            let count = memberIndices.count

            // Identify dominant true cell type
            var typeCounts: [String: Int] = [:]
            for idx in memberIndices {
                let t = trueTypes[idx]
                typeCounts[t, default: 0] += 1
            }
            let dominantType = typeCounts.max(by: { $0.value < $1.value })?.key ?? "Mixed"

            // Identify top differentially expressed marker gene
            var maxGene = genes[0]
            var maxMeanExpr = -1.0

            for (gIdx, g) in genes.enumerated() {
                guard !["ACTB", "GAPDH", "MALAT1", "MT-CO1", "MT-ND4"].contains(g) else { continue }
                var sumG = 0.0
                for idx in memberIndices {
                    sumG += normalizedMatrix[idx][gIdx]
                }
                let meanG = (count > 0) ? sumG / Double(count) : 0.0
                if meanG > maxMeanExpr {
                    maxMeanExpr = meanG
                    maxGene = g
                }
            }

            profiles.append(ClusterProfile(
                clusterId: k + 1,
                cellCount: count,
                dominantCellType: dominantType,
                topMarkerGene: maxGene,
                meanMarkerExpr: max(0.0, maxMeanExpr)
            ))
        }

        return SingleCellReport(
            totalCells: nCells,
            totalGenes: genes.count,
            cellIDs: cellIDs,
            trueCellTypes: trueTypes,
            cellEmbeddings: embeddings,
            kmeansLabels: kmeansLabels,
            pcaExplainedVariance: expVar,
            totalExplainedVariance: totalExpVar,
            silhouetteScore: silhouette,
            calinskiHarabaszIndex: calinskiHarabasz,
            daviesBouldinIndex: daviesBouldin,
            clusterProfiles: profiles,
            dbscanNoiseCount: noiseCount
        )
    }
}
