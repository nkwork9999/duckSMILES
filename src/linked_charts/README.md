The chart UI files (workbench.html, workbench.css, ranges.js, charts.js and workbench.js)
come from [Miniplot's Rust viewer at c99742e](https://github.com/nkwork9999/miniplot/tree/c99742e31ee9433d70616a227521eebb4e0dcab0/chart_viewer/src).
Keep these five files together when updating. The license is included here.
DuckSMILES supplies snapshot.js and report.sql.in. CMake embeds the assets at
build time. Opening a report loads Plotly 2.27.0 from its CDN.
