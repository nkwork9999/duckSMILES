# Linked chemistry charts

DuckSMILES 0.10.0 adds `chem_linked_charts_html(measurement_names, observations)`.
The SQL function returns an HTML report with a chart builder, range sliders and
a linked observation table. It embeds the exported data. A browser loads Plotly
2.27.0 from the Plotly CDN and computes each view from those rows.

## Make a report

Run this query in the DuckDB CLI with DuckSMILES loaded. The CLI commands save
the single returned value verbatim. Open `chemistry.html` in a browser.

```sql
LOAD ducksmiles;
.mode list
.headers off
.once chemistry.html
WITH molecules(id, label, smiles) AS (
    VALUES (1, 'Ethanol', 'CCO'), (2, 'Benzene', 'c1ccccc1'), (3, 'Acetone', 'CC(=O)C')
)
SELECT chem_linked_charts_html(['Molecular weight (g/mol)', 'Heavy atoms', 'Ring count'],
    list({id: id, label: label, series: 'Samples',
          vals: [s.weight, s.atom_count, s.ring_count]} ORDER BY id))
FROM (SELECT *, mol_descriptor_summary(smiles) AS s FROM molecules);
```

Provide a list of unique property names. Each observation has a unique
nonnegative BIGINT `id`, a text `label`, an optional group value in the
`series` field (use `NULL` for ungrouped rows), and `vals` in property order.
Nonfinite measurements become missing. IDs stay exact when they exceed
JavaScript's safe integer range. Every recipient of the report receives the
exported observations.

## Explore the data

- Choose one X property and several Y properties to fit a line for each pair.
  **Add all pairs** creates every pair of checked properties. Pages show 6, 12,
  or 24 charts. Append `#pairs` to the report URL to open all pairs directly.
- A range change filters all charts and recalculates each fit with complete
  finite pairs. The fit spans the observed X range. A constant X has no line.
  A constant Y has a horizontal line and an undefined R².
- Select an observation, box point, histogram bin, mean bar, or density cell
  to highlight its observations across chart pages. Selection keeps the fit
  based on all matching observations.
- For a chromatogram or spectrum, put time or wavelength first, detector
  channels next, and label each run with `series`. Append `#lines` to open the
  line plots. Each run is ordered by X and missing signal values break a line.

For live SQL, the [Miniplot Rust viewer](https://github.com/nkwork9999/miniplot#linked-chemistry-charts)
re-runs DuckDB queries on a local saved database. Create a committed
`miniplot_points` table with ID, label, optional series, and one numeric column
per measurement. Start the viewer with `--workbench`. Both versions use the
same chart UI. A saved HTML report reads its embedded observations when ranges change.
