// swift-tools-version: 6.0
import PackageDescription

let package = Package(
    name: "SingleCellClustering",
    platforms: [
        .macOS(.v14)
    ],
    dependencies: [
        .package(path: "../SwiftSci/SwiftSci")
    ],
    targets: [
        .executableTarget(
            name: "SingleCellClustering",
            dependencies: [
                .product(name: "SwiftDataFrame", package: "SwiftSci"),
                .product(name: "SwiftCluster", package: "SwiftSci"),
                .product(name: "SwiftPreprocessing", package: "SwiftSci"),
                .product(name: "SwiftStats", package: "SwiftSci")
            ]
        ),
        .testTarget(
            name: "SingleCellClusteringTests",
            dependencies: ["SingleCellClustering"]
        )
    ]
)
