import Foundation
import ArgumentParser
import SwiftDataFrame

@main
struct SingleCellClusteringCLI: AsyncParsableCommand {
    static let configuration = CommandConfiguration(
        commandName: "single-cell",
        abstract: "🧬 SingleCellClustering — High-Performance scRNA-seq Transcriptomics & Phenotype Discovery CLI",
        version: "3.5.0"
    )

    @Option(help: "Number of profiled cells per immune lineage (default: 100)")
    var cellsPerType: Int = 100

    @Option(help: "Number of target clusters for KMeans (default: 5)")
    var clusters: Int = 5

    @Option(help: "Number of PCA Principal Components (default: 5)")
    var pcaComponents: Int = 5

    @Option(name: .long, help: "Path to export interactive Plotly HTML Atlas (e.g. single_cell_atlas.html)")
    var exportHtml: String?

    @Option(name: .long, help: "Path to export expression matrix in Parquet format (e.g. scrna_matrix.parquet)")
    var exportParquet: String?

    @Option(name: .long, help: "Path to export expression matrix in CSV format (e.g. scrna_matrix.csv)")
    var exportCsv: String?

    func run() async throws {
        print("╔══════════════════════════════════════════════════════════════════╗")
        print("║   🧬 SingleCellClustering — scRNA-seq Transcriptomics Engine     ║")
        print("║   Powered by SwiftSci 3.5.0 (Accelerate SVD, MLX, Parquet)       ║")
        print("╚══════════════════════════════════════════════════════════════════╝\n")

        let totalExpected = cellsPerType * 5
        print("🔬 Ingesting & simulating single-cell RNA-seq library (\(totalExpected) cells across 5 immune lineages)...")
        let pipeline = SingleCellPipeline()

        let report = try await pipeline.run(
            cellsPerType: cellsPerType,
            nClusters: clusters,
            pcaComponents: pcaComponents
        )

        print("\n📊 Single-Cell Experiment QC & Overview:")
        print("   • Total Profiled Cells     : \(report.totalCells)")
        print("   • Lineage Marker Genes     : \(report.totalGenes)")
        print("   • PCA Dimensions Computed  : \(report.pcaExplainedVariance.count) Principal Components")
        print("   • Cumulative Variance (SVD): \(String(format: "%.1f", report.totalExplainedVariance * 100.0))%")

        print("\n🎯 Unsupervised Clustering Validation Indices:")
        print("   • Silhouette Coefficient   : \(String(format: "%.3f", report.silhouetteScore)) (Range: [-1.0, 1.0])")
        print("   • Calinski-Harabász Index  : \(String(format: "%.1f", report.calinskiHarabaszIndex)) (Higher = Denser)")
        print("   • Davies-Bouldin Index     : \(String(format: "%.3f", report.daviesBouldinIndex)) (Lower = Better)")
        print("   • DBSCAN Outlier Cells     : \(report.dbscanNoiseCount) cells")

        SingleCellVisualizer.printTerminalSummary(report: report)

        let htmlPath = exportHtml ?? "single_cell_atlas.html"
        try SingleCellVisualizer.generateHTMLAtlas(report: report, outputPath: htmlPath)
        print("\n📊 Interactive Plotly 3D HTML Atlas generated at: \(htmlPath)")

        if let parquetPath = exportParquet {
            let df = SingleCellDataGenerator.generateDataset(cellsPerType: cellsPerType)
            try await df.writeParquet(to: URL(fileURLWithPath: parquetPath))
            print("💾 scRNA-seq expression dataset exported to Parquet: \(parquetPath)")
        }

        if let csvPath = exportCsv {
            let df = SingleCellDataGenerator.generateDataset(cellsPerType: cellsPerType)
            try await df.writeCSV(to: URL(fileURLWithPath: csvPath))
            print("📄 scRNA-seq expression dataset exported to CSV: \(csvPath)")
        }

        print("\n✅ Single-cell RNA clustering & marker discovery completed successfully!")
    }
}
