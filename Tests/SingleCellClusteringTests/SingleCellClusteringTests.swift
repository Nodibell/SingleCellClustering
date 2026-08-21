import XCTest
import SwiftDataFrame
import SwiftCluster
@testable import SingleCellClustering

final class SingleCellClusteringTests: XCTestCase {
    func testDatasetGeneration() throws {
        let df = SingleCellDataGenerator.generateDataset(cellsPerType: 20)
        XCTAssertEqual(df.shape.rows, 60)
        XCTAssertEqual(df.shape.columns, 2 + SingleCellDataGenerator.markerGenes.count)
    }

    func testPipelineExecution() async throws {
        let pipeline = SingleCellPipeline()
        let report = try await pipeline.run(cellsPerType: 50)

        XCTAssertEqual(report.totalCells, 150)
        XCTAssertEqual(report.clusterProfiles.count, 3)
        XCTAssertGreaterThan(report.pcaExplainedVariance.count, 0)
    }
}
