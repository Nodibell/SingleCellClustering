import Foundation

@main
struct SingleCellClusteringCLI {
    static func main() async {
        print("=================================================================")
        print("🧬 SingleCellClustering — scRNA-seq Transcriptomics Analysis")
        print("Powered by SwiftSci (SwiftDataFrame, SwiftCluster, SwiftStats)")
        print("=================================================================\n")

        print("🔄 Ingesting single-cell RNA-seq expression matrix (300 cells)...")
        let pipeline = SingleCellPipeline()

        do {
            let report = try await pipeline.run(cellsPerType: 100)

            print("📊 Single-Cell Experiment Overview:")
            print("   • Total Profiled Cells:   \(report.totalCells)")
            print("   • Signature Marker Genes: \(report.totalGenes)")
            print("   • PCA Dimensionality:    3 Principal Components")

            print("\n📈 Principal Component Explained Variance:")
            for (idx, v) in report.pcaExplainedVariance.prefix(3).enumerated() {
                let bar = String(repeating: "█", count: Int(v * 40))
                print(String(format: "   • PC%d: %5.1f%% | %@", idx + 1, v * 100.0, bar))
            }

            print("\n🔬 Discovered Cell Phenotype Clusters (K-Means & DBSCAN):")
            print("   +-----------+------------+--------------------+-------------------+")
            print("   | Cluster   | Cell Count | Dominant Phenotype | Top Marker Gene   |")
            print("   +-----------+------------+--------------------+-------------------+")
            for p in report.clusterProfiles {
                print(String(format: "   | Cluster %d | %10d | %-18s | %-17s |", p.clusterId, p.cellCount, (p.dominantCellType as NSString).utf8String ?? "", (p.topMarkerGene as NSString).utf8String ?? ""))
            }
            print("   +-----------+------------+--------------------+-------------------+")
            print("   • Density-based Noise/Outliers: \(report.dbscanNoiseCount) cells")

            print("\n✅ Single-cell RNA clustering & marker discovery completed successfully!")
        } catch {
            print("❌ Pipeline failed with error: \(error)")
            exit(1)
        }
    }
}
