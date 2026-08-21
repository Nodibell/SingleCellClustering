import Foundation
import SwiftDataFrame

public enum SingleCellDataGenerator {
    public static let markerGenes = [
        "CD3D", "CD3E", "CD4", "CD8A",        // T-cell markers
        "CD19", "MS4A1", "CD79A", "CD79B",     // B-cell markers
        "CD14", "FCGR3A", "LYZ", "S100A9",     // Monocyte markers
        "ACTB", "GAPDH", "MALAT1"              // Housekeeping genes
    ]

    public static func generateDataset(cellsPerType: Int = 100, seed: UInt64 = 42) -> DataFrame {
        var rng = SplitMix64(seed: seed)

        var cellIDs: [String] = []
        var trueCellTypes: [String] = []
        var geneColumns: [String: [Double]] = [:]
        for g in markerGenes { geneColumns[g] = [] }

        let cellTypes = ["T-Cell", "B-Cell", "Monocyte"]

        for typeIdx in 0..<cellTypes.count {
            let cellType = cellTypes[typeIdx]
            for i in 1...cellsPerType {
                let cellId = "\(cellType.prefix(1))_CELL_\(String(format: "%03d", i))"
                cellIDs.append(cellId)
                trueCellTypes.append(cellType)

                for gene in markerGenes {
                    var expr = 0.0
                    // Base housekeeping expression
                    if gene == "ACTB" || gene == "GAPDH" || gene == "MALAT1" {
                        expr = 15.0 + Double(rng.next() % 15)
                    } else if typeIdx == 0 && ["CD3D", "CD3E", "CD4", "CD8A"].contains(gene) {
                        expr = 30.0 + Double(rng.next() % 40) // High in T-Cells
                    } else if typeIdx == 1 && ["CD19", "MS4A1", "CD79A", "CD79B"].contains(gene) {
                        expr = 35.0 + Double(rng.next() % 45) // High in B-Cells
                    } else if typeIdx == 2 && ["CD14", "FCGR3A", "LYZ", "S100A9"].contains(gene) {
                        expr = 40.0 + Double(rng.next() % 50) // High in Monocytes
                    } else {
                        // Background dropouts
                        expr = (rng.next() % 10 < 3) ? Double(rng.next() % 5) : 0.0
                    }

                    geneColumns[gene]?.append(expr)
                }
            }
        }

        var cols: [any AnyColumn] = [
            TypedColumn(name: "cell_id", values: cellIDs),
            TypedColumn(name: "true_cell_type", values: trueCellTypes)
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
