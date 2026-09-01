import XCTest
import SwiftDataFrame
import SwiftCluster
@testable import SingleCellClustering

final class SingleCellClusteringTests: XCTestCase {

    func testDatasetGeneration() {
        let df = SingleCellDataGenerator.generateDataset(cellsPerType: 50, seed: 123)
        XCTAssertEqual(df.shape.rows, 50 * 5)
        XCTAssertEqual(df.shape.columns, 4 + SingleCellDataGenerator.markerGenes.count)

        let cellIDs = (df[column: "cell_id", as: String.self]?.values ?? []).compactMap { $0 }
        XCTAssertEqual(cellIDs.count, 250)

        let totals = (df[column: "total_counts", as: Double.self]?.values ?? []).compactMap { $0 }
        for t in totals {
            XCTAssertGreaterThan(t, 0.0)
        }
    }

    func testPipelineExecution() async throws {
        let pipeline = SingleCellPipeline()
        let report = try await pipeline.run(cellsPerType: 40, nClusters: 5, pcaComponents: 4)

        XCTAssertEqual(report.totalCells, 200)
        XCTAssertEqual(report.pcaExplainedVariance.count, 4)
        XCTAssertEqual(report.cellEmbeddings.count, 200)
        XCTAssertEqual(report.kmeansLabels.count, 200)

        // Clustering metrics sanity checks
        XCTAssertGreaterThan(report.silhouetteScore, -1.0)
        XCTAssertLessThanOrEqual(report.silhouetteScore, 1.0)
        XCTAssertGreaterThan(report.calinskiHarabaszIndex, 0.0)
        XCTAssertGreaterThan(report.daviesBouldinIndex, 0.0)

        // Cluster profiles should cover all discovered clusters
        XCTAssertEqual(report.clusterProfiles.count, 5)
        for p in report.clusterProfiles {
            XCTAssertGreaterThan(p.cellCount, 0)
            XCTAssertFalse(p.topMarkerGene.isEmpty)
        }
    }

    func testPlotlyHTMLAtlasExport() async throws {
        let pipeline = SingleCellPipeline()
        let report = try await pipeline.run(cellsPerType: 20, nClusters: 3, pcaComponents: 3)

        let tempPath = NSTemporaryDirectory() + "test_atlas_\(UUID().uuidString).html"
        try SingleCellVisualizer.generateHTMLAtlas(report: report, outputPath: tempPath)

        XCTAssertTrue(FileManager.default.fileExists(atPath: tempPath))
        let content = try String(contentsOfFile: tempPath)
        XCTAssertTrue(content.contains("Plotly.newPlot"))
        XCTAssertTrue(content.contains("SingleCellClustering"))
        try? FileManager.default.removeItem(atPath: tempPath)
    }
}
