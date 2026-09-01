// swift-tools-version: 6.0
import PackageDescription

let package = Package(
    name: "SingleCellClustering",
    platforms: [
        .macOS(.v14)
    ],
    dependencies: [
        .package(url: "https://github.com/apple/swift-argument-parser.git", from: "1.3.0"),
        .package(path: "../SwiftSci/SwiftSci")
    ],
    targets: [
        .executableTarget(
            name: "SingleCellClustering",
            dependencies: [
                .product(name: "ArgumentParser", package: "swift-argument-parser"),
                .product(name: "SwiftDataFrame", package: "SwiftSci"),
                .product(name: "SwiftCluster", package: "SwiftSci"),
                .product(name: "SwiftPreprocessing", package: "SwiftSci"),
                .product(name: "SwiftStats", package: "SwiftSci"),
                .product(name: "SwiftOptimize", package: "SwiftSci"),
                .product(name: "SwiftVisualization", package: "SwiftSci")
            ]
        ),
        .testTarget(
            name: "SingleCellClusteringTests",
            dependencies: ["SingleCellClustering"]
        )
    ]
)
