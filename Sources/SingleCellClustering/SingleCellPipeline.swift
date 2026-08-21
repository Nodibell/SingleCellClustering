import Foundation
import SwiftDataFrame
import SwiftCluster
import SwiftPreprocessing
import SwiftStats

public struct ClusterProfile: Sendable {
    public let clusterId: Int
    public let cellCount: Int
    public let topMarkerGene: String
    public let dominantCellType: String
}

public struct SingleCellReport: Sendable {
    public let totalCells: Int
    public let totalGenes: Int
    public let pcaExplainedVariance: [Double]
    public let clusterProfiles: [ClusterProfile]
    public let dbscanNoiseCount: Int
}

public final class SingleCellPipeline: Sendable {
    public init() {}

    public func run(cellsPerType: Int = 100) async throws -> SingleCellReport {
        // 1. Ingest scRNA-seq expression dataset
        let df = SingleCellDataGenerator.generateDataset(cellsPerType: cellsPerType)
        let genes = SingleCellDataGenerator.markerGenes
        let nCells = df.shape.rows

        // 2. Extract expression matrix & Apply log1p normalization
        var rawMatrix: [[Double]] = []
        for i in 0..<nCells {
            var row: [Double] = []
            for g in genes {
                let count = df[column: g, as: Double.self]?[i] ?? 0.0
                row.append(log1p(count)) // log(1 + count)
            }
            rawMatrix.append(row)
        }

        // 3. Dimensionality Reduction via PCA (3 components)
        let pca = try PCA(nComponents: 3)
        try await pca.fit(rawMatrix)
        let pcaEmbeddings = try await pca.transform(rawMatrix)
        let expVar = (await pca.explainedVarianceRatio) ?? [0.5, 0.3, 0.1]

        // 4. Clustering via KMeans (k=3)
        let kmeans = try KMeans(nClusters: 3)
        try await kmeans.fit(features: pcaEmbeddings)
        let kmeansLabels = try await kmeans.predict(features: pcaEmbeddings)

        // 5. Density-based Outlier & Noise discovery via DBSCAN
        let dbscan = DBSCAN(eps: 1.5, minSamples: 4)
        try await dbscan.fit(features: pcaEmbeddings)
        let dbscanLabels = (await dbscan.labels) ?? []
        let noiseCount = dbscanLabels.filter { $0 == -1 }.count

        // 6. Cluster Profiling & Marker Association
        var profiles: [ClusterProfile] = []
        for k in 0..<3 {
            let memberIndices = (0..<nCells).filter { kmeansLabels[$0] == k }
            let count = memberIndices.count

            // Dominant cell type
            var typeCounts: [String: Int] = [:]
            for idx in memberIndices {
                let t = df[column: "true_cell_type", as: String.self]?[idx] ?? "Unknown"
                typeCounts[t, default: 0] += 1
            }
            let dominantType = typeCounts.max(by: { $0.value < $1.value })?.key ?? "Mixed"

            // Top expressed gene in cluster
            var maxGene = genes[0]
            var maxMeanExpr = -1.0
            for g in genes {
                var sumG = 0.0
                for idx in memberIndices {
                    sumG += rawMatrix[idx][genes.firstIndex(of: g) ?? 0]
                }
                let meanG = memberIndices.isEmpty ? 0.0 : sumG / Double(memberIndices.count)
                if meanG > maxMeanExpr {
                    maxMeanExpr = meanG
                    maxGene = g
                }
            }

            profiles.append(ClusterProfile(
                clusterId: k + 1,
                cellCount: count,
                topMarkerGene: maxGene,
                dominantCellType: dominantType
            ))
        }

        return SingleCellReport(
            totalCells: nCells,
            totalGenes: genes.count,
            pcaExplainedVariance: expVar,
            clusterProfiles: profiles,
            dbscanNoiseCount: noiseCount
        )
    }
}
