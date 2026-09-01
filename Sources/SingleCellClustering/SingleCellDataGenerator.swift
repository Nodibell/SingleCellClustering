import Foundation
import SwiftDataFrame

public enum SingleCellDataGenerator {
    public static let cellTypes = [
        "CD4+ T-Cell",
        "CD8+ Cytotoxic T-Cell",
        "B-Lymphocyte",
        "CD14+ Monocyte",
        "NK Natural Killer"
    ]

    public static let markerGenes = [
        // CD4+ T-Cell markers
        "CD3D", "CD3E", "CD4", "IL7R",
        // CD8+ T-Cell markers
        "CD8A", "CD8B", "GZMB", "PRF1",
        // B-Cell markers
        "CD19", "MS4A1", "CD79A", "CD79B",
        // Monocyte markers
        "CD14", "LYZ", "S100A9", "VCAN",
        // NK Cell markers
        "GNLY", "NKG7", "NCAM1", "FCGR3A",
        // Housekeeping & Quality Control genes
        "ACTB", "GAPDH", "MALAT1", "MT-CO1", "MT-ND4"
    ]

    /// Generates synthetic single-cell RNA-seq count matrix with biological dropout noise
    public static func generateDataset(cellsPerType: Int = 100, seed: UInt64 = 42) -> DataFrame {
        var rng = SplitMix64(seed: seed)

        var cellIDs: [String] = []
        var trueCellTypes: [String] = []
        var totalUMICounts: [Double] = []
        var mitoPercentages: [Double] = []
        var geneColumns: [String: [Double]] = [:]
        for g in markerGenes { geneColumns[g] = [] }

        for typeIdx in 0..<cellTypes.count {
            let cellType = cellTypes[typeIdx]
            for i in 1...cellsPerType {
                let cellId = "\(cellType.replacingOccurrences(of: " ", with: "_"))_\(String(format: "%04d", i))"
                cellIDs.append(cellId)
                trueCellTypes.append(cellType)

                // Library size scaling factor per cell (sequencing depth variation)
                let libraryScale = 0.8 + (Double(rng.next() % 1000) / 1000.0) * 0.6
                var cellTotalUMI = 0.0
                var cellMitoUMI = 0.0

                for gene in markerGenes {
                    var lambda = 0.0

                    // Housekeeping genes
                    if ["ACTB", "GAPDH", "MALAT1"].contains(gene) {
                        lambda = 25.0 + Double(rng.next() % 20)
                    }
                    // Mitochondrial genes
                    else if ["MT-CO1", "MT-ND4"].contains(gene) {
                        lambda = 4.0 + Double(rng.next() % 6)
                    }
                    // Type-specific lineage markers
                    else if typeIdx == 0 && ["CD3D", "CD3E", "CD4", "IL7R"].contains(gene) {
                        lambda = 45.0 + Double(rng.next() % 50)
                    } else if typeIdx == 1 && ["CD8A", "CD8B", "GZMB", "PRF1"].contains(gene) {
                        lambda = 50.0 + Double(rng.next() % 55)
                    } else if typeIdx == 2 && ["CD19", "MS4A1", "CD79A", "CD79B"].contains(gene) {
                        lambda = 55.0 + Double(rng.next() % 60)
                    } else if typeIdx == 3 && ["CD14", "LYZ", "S100A9", "VCAN"].contains(gene) {
                        lambda = 60.0 + Double(rng.next() % 65)
                    } else if typeIdx == 4 && ["GNLY", "NKG7", "NCAM1", "FCGR3A"].contains(gene) {
                        lambda = 48.0 + Double(rng.next() % 52)
                    } else {
                        // Biological baseline dropout / background leakage
                        lambda = (rng.next() % 10 < 3) ? Double(rng.next() % 4) : 0.0
                    }

                    // Zero-inflated Poisson count
                    let count = round(lambda * libraryScale)
                    geneColumns[gene]?.append(count)
                    cellTotalUMI += count

                    if ["MT-CO1", "MT-ND4"].contains(gene) {
                        cellMitoUMI += count
                    }
                }

                totalUMICounts.append(cellTotalUMI)
                let mitoPct = (cellTotalUMI > 0) ? (cellMitoUMI / cellTotalUMI) * 100.0 : 0.0
                mitoPercentages.append(round(mitoPct * 100) / 100.0)
            }
        }

        var cols: [any AnyColumn] = [
            TypedColumn(name: "cell_id", values: cellIDs),
            TypedColumn(name: "true_cell_type", values: trueCellTypes),
            TypedColumn(name: "total_counts", values: totalUMICounts),
            TypedColumn(name: "pct_mitochondrial", values: mitoPercentages)
        ]

        for gene in markerGenes {
            cols.append(TypedColumn(name: gene, values: geneColumns[gene] ?? []))
        }

        return try! DataFrame(columns: cols)
    }
}

private struct SplitMix64 {
    private var state: UInt64
    init(seed: UInt64) { self.state = seed }
    mutating func next() -> UInt64 {
        state &+= 0x9e3779b97f4a7c15
        var z = state
        z = (z ^ (z >> 30)) &* 0xbf58476d1ce4e5b9
        z = (z ^ (z >> 27)) &* 0x94d049bb133111eb
        return z ^ (z >> 31)
    }
}
