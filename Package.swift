// swift-tools-version: 6.0
import PackageDescription

let package = Package(
    name: "SingleCellClustering",
    platforms: [
        .macOS(.v14)
    ],
    dependencies: [
        .package(url: "https://github.com/google/flatbuffers.git", exact: "25.2.10"),
        .package(url: "https://github.com/Nodibell/SwiftSci.git", from: "3.2.0")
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
            dependencies: [
"SingleCellClustering"]
        )
    ]
)
