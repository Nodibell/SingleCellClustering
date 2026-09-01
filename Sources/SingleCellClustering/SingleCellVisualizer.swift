import Foundation
import SwiftVisualization

public enum SingleCellVisualizer {
    /// Renders an interactive Plotly HTML Single-Cell Atlas dashboard
    public static func generateHTMLAtlas(
        report: SingleCellReport,
        outputPath: String
    ) throws {
        // Prepare embeddings JSON
        let pc1JSON = report.cellEmbeddings.map { String(format: "%.3f", $0[0]) }.joined(separator: ",")
        let pc2JSON = report.cellEmbeddings.map { String(format: "%.3f", $0[1]) }.joined(separator: ",")
        let pc3JSON = report.cellEmbeddings.map { String(format: "%.3f", $0.count > 2 ? $0[2] : 0.0) }.joined(separator: ",")
        let cellIDsJSON = report.cellIDs.map { "\"\($0)\"" }.joined(separator: ",")
        let cellTypesJSON = report.trueCellTypes.map { "\"\($0)\"" }.joined(separator: ",")
        let clusterLabelsJSON = report.kmeansLabels.map { "\($0)" }.joined(separator: ",")

        let expVar = report.pcaExplainedVariance
        let pcLabels = (1...expVar.count).map { "\"PC\($0)\"" }.joined(separator: ",")
        let pcValues = expVar.map { String(format: "%.3f", $0 * 100.0) }.joined(separator: ",")

        let html = """
        <!DOCTYPE html>
        <html lang="en">
        <head>
            <meta charset="UTF-8">
            <meta name="viewport" content="width=device-width, initial-scale=1.0">
            <title>🧬 SingleCellClustering — scRNA-seq Transcriptomics Atlas</title>
            <script src="https://cdn.plot.ly/plotly-2.35.2.min.js"></script>
            <link href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&display=swap" rel="stylesheet">
            <style>
                :root {
                    --bg-primary: #0d1117;
                    --bg-card: #161b22;
                    --border-color: #30363d;
                    --text-primary: #f0f6fc;
                    --text-secondary: #8b949e;
                    --accent-cyan: #58a6ff;
                    --accent-green: #3fb950;
                    --accent-purple: #bc8cff;
                    --accent-amber: #d29922;
                }
                * { box-sizing: border-box; margin: 0; padding: 0; }
                body {
                    background-color: var(--bg-primary);
                    color: var(--text-primary);
                    font-family: 'Inter', -apple-system, BlinkMacSystemFont, sans-serif;
                    padding: 24px;
                }
                .header {
                    display: flex;
                    justify-content: space-between;
                    align-items: center;
                    margin-bottom: 24px;
                    border-bottom: 1px solid var(--border-color);
                    padding-bottom: 16px;
                }
                .title-container h1 {
                    font-size: 24px;
                    font-weight: 700;
                    color: var(--accent-purple);
                    display: flex;
                    align-items: center;
                    gap: 8px;
                }
                .title-container p {
                    color: var(--text-secondary);
                    font-size: 14px;
                    margin-top: 4px;
                }
                .badge {
                    background: #1f2937;
                    border: 1px solid var(--border-color);
                    padding: 6px 12px;
                    border-radius: 20px;
                    font-size: 13px;
                    color: var(--accent-cyan);
                    font-weight: 600;
                }
                .kpi-grid {
                    display: grid;
                    grid-template-columns: repeat(auto-fit, minmax(180px, 1fr));
                    gap: 16px;
                    margin-bottom: 24px;
                }
                .kpi-card {
                    background: var(--bg-card);
                    border: 1px solid var(--border-color);
                    border-radius: 8px;
                    padding: 16px;
                }
                .kpi-title {
                    font-size: 12px;
                    text-transform: uppercase;
                    color: var(--text-secondary);
                    font-weight: 600;
                    letter-spacing: 0.5px;
                }
                .kpi-value {
                    font-size: 24px;
                    font-weight: 700;
                    margin-top: 6px;
                }
                .kpi-sub {
                    font-size: 12px;
                    color: var(--text-secondary);
                    margin-top: 4px;
                }
                .charts-grid {
                    display: grid;
                    grid-template-columns: 2fr 1fr;
                    gap: 20px;
                    margin-bottom: 24px;
                }
                @media (max-width: 1024px) {
                    .charts-grid { grid-template-columns: 1fr; }
                }
                .chart-container {
                    background: var(--bg-card);
                    border: 1px solid var(--border-color);
                    border-radius: 8px;
                    padding: 20px;
                }
                .footer {
                    text-align: center;
                    font-size: 12px;
                    color: var(--text-secondary);
                    margin-top: 32px;
                }
            </style>
        </head>
        <body>
            <div class="header">
                <div class="title-container">
                    <h1>🧬 Single-Cell Transcriptomics Atlas</h1>
                    <p>scRNA-seq Dimensionality Reduction, Phenotype Clustering & Marker Discovery · SwiftSci 3.5.0</p>
                </div>
                <div class="badge">⚡ Apple Silicon Accelerate SVD Engine</div>
            </div>

            <div class="kpi-grid">
                <div class="kpi-card">
                    <div class="kpi-title">Profiled Cells</div>
                    <div class="kpi-value" style="color: var(--accent-cyan);">\(report.totalCells)</div>
                    <div class="kpi-sub">Total Single-Cell Barcodes</div>
                </div>
                <div class="kpi-card">
                    <div class="kpi-title">Quantified Genes</div>
                    <div class="kpi-value" style="color: var(--accent-cyan);">\(report.totalGenes)</div>
                    <div class="kpi-sub">Lineage & Housekeeping</div>
                </div>
                <div class="kpi-card">
                    <div class="kpi-title">KMeans Silhouette Score</div>
                    <div class="kpi-value" style="color: var(--accent-green);">\(String(format: "%.3f", report.silhouetteScore))</div>
                    <div class="kpi-sub">Cluster Separation ([-1, 1])</div>
                </div>
                <div class="kpi-card">
                    <div class="kpi-title">Calinski-Harabasz Index</div>
                    <div class="kpi-value" style="color: var(--accent-green);">\(String(format: "%.1f", report.calinskiHarabaszIndex))</div>
                    <div class="kpi-sub">Variance Ratio Criterion</div>
                </div>
                <div class="kpi-card">
                    <div class="kpi-title">DBSCAN Density Noise</div>
                    <div class="kpi-value" style="color: var(--accent-amber);">\(report.dbscanNoiseCount) <span style="font-size: 14px;">cells</span></div>
                    <div class="kpi-sub">Outlier / Transition states</div>
                </div>
                <div class="kpi-card">
                    <div class="kpi-title">PCA Explained Variance</div>
                    <div class="kpi-value" style="color: var(--accent-purple);">\(String(format: "%.1f", report.totalExplainedVariance * 100.0))%</div>
                    <div class="kpi-sub">Top \(report.pcaExplainedVariance.count) Principal Components</div>
                </div>
            </div>

            <div class="charts-grid">
                <div class="chart-container">
                    <div id="pcaPlot" style="width: 100%; height: 550px;"></div>
                </div>
                <div class="chart-container">
                    <div id="screePlot" style="width: 100%; height: 550px;"></div>
                </div>
            </div>

            <div class="footer">
                Generated with <b>SingleCellClustering</b> powered by <b>SwiftSci 3.5.0</b> (SwiftDataFrame, SwiftCluster, SwiftStats, SwiftOptimize).
            </div>

            <script>
                const pc1 = [\(pc1JSON)];
                const pc2 = [\(pc2JSON)];
                const pc3 = [\(pc3JSON)];
                const cellIDs   = [\(cellIDsJSON)];
                const cellTypes = [\(cellTypesJSON)];
                const clusters  = [\(clusterLabelsJSON)];

                // Color palette
                const colors = ['#58a6ff', '#bc8cff', '#3fb950', '#d29922', '#f85149', '#79c0ff', '#56d364'];

                // 1. PCA 2D/3D Cluster Scatter Plot
                const uniqueClusters = Array.from(new Set(clusters)).sort((a,b) => a - b);
                const scatterTraces = uniqueClusters.map((c, i) => {
                    const indices = clusters.map((val, idx) => val === c ? idx : -1).filter(idx => idx !== -1);
                    return {
                        x: indices.map(idx => pc1[idx]),
                        y: indices.map(idx => pc2[idx]),
                        z: indices.map(idx => pc3[idx]),
                        text: indices.map(idx => `${cellIDs[idx]}<br>Phenotype: ${cellTypes[idx]}<br>Cluster: ${c}`),
                        mode: 'markers',
                        type: 'scatter3d',
                        name: `Cluster ${c}`,
                        marker: {
                            size: 5,
                            color: colors[i % colors.length],
                            opacity: 0.85
                        }
                    };
                });

                const pcaLayout = {
                    title: { text: '<b>3D Single-Cell Transcriptomic PCA Landscape</b>', font: { color: '#f0f6fc', size: 16 } },
                    paper_bgcolor: '#161b22',
                    plot_bgcolor: '#161b22',
                    scene: {
                        xaxis: { title: 'PC1', color: '#8b949e', gridcolor: '#21262d' },
                        yaxis: { title: 'PC2', color: '#8b949e', gridcolor: '#21262d' },
                        zaxis: { title: 'PC3', color: '#8b949e', gridcolor: '#21262d' }
                    },
                    legend: { font: { color: '#f0f6fc' }, orientation: 'h', y: 1.05 },
                    margin: { t: 50, b: 20, l: 20, r: 20 }
                };

                Plotly.newPlot('pcaPlot', scatterTraces, pcaLayout, {responsive: true});

                // 2. PCA Scree Plot
                const screeTrace = {
                    x: [\(pcLabels)],
                    y: [\(pcValues)],
                    type: 'bar',
                    marker: { color: '#bc8cff' }
                };

                const screeLayout = {
                    title: { text: '<b>PCA Explained Variance Ratio</b>', font: { color: '#f0f6fc', size: 16 } },
                    paper_bgcolor: '#161b22',
                    plot_bgcolor: '#161b22',
                    xaxis: { title: 'Component', color: '#8b949e', gridcolor: '#21262d' },
                    yaxis: { title: 'Variance (%)', color: '#8b949e', gridcolor: '#21262d' },
                    margin: { t: 50, b: 40, l: 50, r: 20 }
                };

                Plotly.newPlot('screePlot', [screeTrace], screeLayout, {responsive: true});
            </script>
        </body>
        </html>
        """

        let url = URL(fileURLWithPath: outputPath)
        try html.write(to: url, atomically: true, encoding: .utf8)
    }

    /// Prints a formatted terminal ASCII scree plot and cluster breakdown
    public static func printTerminalSummary(report: SingleCellReport) {
        print("\n📈 Principal Component Explained Variance Scree:")
        for (idx, v) in report.pcaExplainedVariance.enumerated() {
            let pct = v * 100.0
            let bar = String(repeating: "█", count: max(1, Int(pct / 2.5)))
            print(String(format: "   • PC%02d : %5.1f%% | %@", idx + 1, pct, bar))
        }

        print("\n🔬 Discovered Cell Phenotype Clusters & Top Marker Genes:")
        print("   +-----------+------------+---------------------------+-------------------+----------------+")
        print("   | Cluster   | Cell Count | Dominant Lineage          | Top Marker Gene   | Avg Expression |")
        print("   +-----------+------------+---------------------------+-------------------+----------------+")
        for p in report.clusterProfiles {
            print(String(format: "   | Cluster %d | %10d | %-25s | %-17s |     %6.2f     |",
                         p.clusterId, p.cellCount, (p.dominantCellType as NSString).utf8String ?? "", (p.topMarkerGene as NSString).utf8String ?? "", p.meanMarkerExpr))
        }
        print("   +-----------+------------+---------------------------+-------------------+----------------+")
    }
}
